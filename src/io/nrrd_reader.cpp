#include "vdc/nrrd_reader.h"

#include <teem/nrrd.h>

#include <array>
#include <cmath>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace vdc {
namespace {

struct NrrdDeleter {
    void operator()(Nrrd* nrrd) const noexcept
    {
        if (nrrd != nullptr) {
            nrrdNuke(nrrd);
        }
    }
};

struct NrrdIoStateDeleter {
    void operator()(NrrdIoState* state) const noexcept
    {
        if (state != nullptr) {
            nrrdIoStateNix(state);
        }
    }
};

using NrrdHandle = std::unique_ptr<Nrrd, NrrdDeleter>;
using NrrdIoStateHandle = std::unique_ptr<NrrdIoState, NrrdIoStateDeleter>;
using BiffMessage = std::unique_ptr<char, decltype(&std::free)>;

std::vector<std::string> path_context(
    const std::string& path,
    std::initializer_list<std::string> details)
{
    std::vector<std::string> context;
    context.reserve(1 + details.size());
    context.push_back("path=" + path);
    context.insert(context.end(), details.begin(), details.end());
    return context;
}

Error make_error(
    ErrorCode code,
    std::string message,
    const std::string& path,
    std::initializer_list<std::string> details = {})
{
    return Error{
        code,
        std::move(message),
        path_context(path, details),
    };
}

std::string take_teem_error()
{
    BiffMessage message(biffGetDone(NRRD), &std::free);
    if (message == nullptr) {
        return "Teem did not provide an error message";
    }

    std::string text(message.get());
    while (!text.empty() && (text.back() == '\n' || text.back() == '\r')) {
        text.pop_back();
    }
    return text;
}

Result<GridShape> read_shape(
    const Nrrd& nrrd,
    const std::string& path,
    bool require_data)
{
    if (nrrd.dim != 3) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "NRRD input must have exactly three dimensions",
            path,
            {"dimension=" + std::to_string(nrrd.dim)});
    }

    GridShape shape{{0, 0, 0}};
    std::size_t total = 1;
    for (std::size_t axis = 0; axis < shape.sample_counts.size(); ++axis) {
        const std::size_t count = nrrd.axis[axis].size;
        if (count == 0) {
            return make_error(
                ErrorCode::InvalidGrid,
                "NRRD axis size must be positive",
                path,
                {"axis=" + std::to_string(axis), "size=0"});
        }
        if (total > std::numeric_limits<std::size_t>::max() / count) {
            return make_error(
                ErrorCode::AllocationOverflow,
                "NRRD sample-count product overflows size_t",
                path,
                {"axis=" + std::to_string(axis), "size=" + std::to_string(count)});
        }
        shape.sample_counts[axis] = count;
        total *= count;
    }

    if (total > std::vector<float>{}.max_size()) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "NRRD sample count exceeds ScalarGrid storage capacity",
            path,
            {"sample_count=" + std::to_string(total)});
    }

    const std::size_t teem_element_count = nrrdElementNumber(&nrrd);
    if (teem_element_count != total) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "NRRD element count does not match its axis sizes",
            path,
            {
                "axis_product=" + std::to_string(total),
                "element_count=" + std::to_string(teem_element_count),
            });
    }
    if (require_data && nrrd.data == nullptr) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "NRRD contains no scalar data",
            path,
            {"element_count=" + std::to_string(total)});
    }

    return shape;
}

Result<void> validate_supported_type(const Nrrd& nrrd, const std::string& path)
{
    switch (nrrd.type) {
    case nrrdTypeFloat:
    case nrrdTypeUChar:
    case nrrdTypeUShort:
        break;
    default:
        return make_error(
            ErrorCode::UnsupportedNrrdType,
            "NRRD scalar type is not supported",
            path,
            {"nrrd_type=" + std::to_string(nrrd.type)});
    }

    const std::size_t element_count = nrrdElementNumber(&nrrd);
    const std::size_t element_size = nrrdTypeSize[nrrd.type];
    if (element_size == 0 ||
        element_count > std::numeric_limits<std::size_t>::max() / element_size) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "NRRD source storage size overflows size_t",
            path,
            {
                "element_count=" + std::to_string(element_count),
                "element_size=" + std::to_string(element_size),
            });
    }

    return {};
}

Result<double> read_axis_spacing(
    const Nrrd& nrrd,
    std::size_t axis,
    const std::string& path,
    bool& missing_spacing)
{
    if (nrrd.spaceDim != 0) {
        bool direction_absent = true;
        bool direction_has_missing_component = false;
        for (std::size_t component = 0; component < nrrd.spaceDim; ++component) {
            const double value = nrrd.axis[axis].spaceDirection[component];
            direction_absent = direction_absent && std::isnan(value);
            direction_has_missing_component =
                direction_has_missing_component || std::isnan(value);
        }

        if (!direction_absent) {
            if (direction_has_missing_component) {
                return make_error(
                    ErrorCode::InvalidGrid,
                    "NRRD space direction has missing components",
                    path,
                    {"axis=" + std::to_string(axis)});
            }

            for (std::size_t component = 0; component < nrrd.spaceDim; ++component) {
                const double value = nrrd.axis[axis].spaceDirection[component];
                if (!std::isfinite(value)) {
                    return make_error(
                        ErrorCode::InvalidGrid,
                        "NRRD space direction must be finite",
                        path,
                        {
                            "axis=" + std::to_string(axis),
                            "component=" + std::to_string(component),
                            "value=" + std::to_string(value),
                        });
                }
                if (component == axis) {
                    if (value <= 0.0) {
                        return make_error(
                            ErrorCode::InvalidGrid,
                            "NRRD space direction must preserve positive axis orientation",
                            path,
                            {
                                "axis=" + std::to_string(axis),
                                "component=" + std::to_string(component),
                                "value=" + std::to_string(value),
                            });
                    }
                } else if (value != 0.0) {
                    return make_error(
                        ErrorCode::InvalidGrid,
                        "NRRD space direction must be axis-aligned without rotation or shear",
                        path,
                        {
                            "axis=" + std::to_string(axis),
                            "component=" + std::to_string(component),
                            "value=" + std::to_string(value),
                        });
                }
            }

            return static_cast<double>(
                static_cast<float>(nrrd.axis[axis].spaceDirection[axis]));
        }
    }

    const double spacing = nrrd.axis[axis].spacing;
    if (std::isnan(spacing)) {
        missing_spacing = true;
        return 1.0;
    }
    if (!std::isfinite(spacing) || spacing <= 0.0) {
        return make_error(
            ErrorCode::InvalidGrid,
            "Explicit NRRD spacing must be finite and positive",
            path,
            {"axis=" + std::to_string(axis), "spacing=" + std::to_string(spacing)});
    }

    // Preserve the legacy reader's float rounding even though GridTransform
    // stores doubles. Widening spacing precision is an intentional future change.
    return static_cast<double>(static_cast<float>(spacing));
}

Result<GridTransform> read_transform(
    const Nrrd& nrrd,
    const std::string& path,
    std::array<bool, 3>& missing_spacing)
{
    GridTransform transform{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};

    if (nrrd.spaceDim != 0 && nrrd.spaceDim != 3) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "NRRD space dimension is not supported by ScalarGrid",
            path,
            {"space_dimension=" + std::to_string(nrrd.spaceDim)});
    }

    for (std::size_t axis = 0; axis < transform.spacing.size(); ++axis) {
        Result<double> spacing =
            read_axis_spacing(nrrd, axis, path, missing_spacing[axis]);
        if (!spacing) {
            return std::move(spacing).error();
        }
        transform.spacing[axis] = spacing.value();
    }

    if (nrrd.spaceDim == 0) {
        return transform;
    }

    bool origin_is_absent = true;
    for (std::size_t axis = 0; axis < transform.origin.size(); ++axis) {
        origin_is_absent = origin_is_absent && std::isnan(nrrd.spaceOrigin[axis]);
    }
    if (origin_is_absent) {
        return transform;
    }

    for (std::size_t axis = 0; axis < transform.origin.size(); ++axis) {
        const double origin = nrrd.spaceOrigin[axis];
        if (!std::isfinite(origin)) {
            return make_error(
                ErrorCode::InvalidGrid,
                "Explicit NRRD space origin must be finite",
                path,
                {"axis=" + std::to_string(axis), "origin=" + std::to_string(origin)});
        }
        transform.origin[axis] = origin;
    }

    return transform;
}

std::string non_finite_name(float value)
{
    if (std::isnan(value)) {
        return "NaN";
    }
    return std::signbit(value) ? "-Inf" : "+Inf";
}

template <typename Source>
Result<std::vector<float>> convert_values(
    const Nrrd& nrrd,
    const GridShape& shape,
    const std::string& path)
{
    const std::size_t nx = shape.sample_counts[0];
    const std::size_t ny = shape.sample_counts[1];
    const std::size_t count = nrrdElementNumber(&nrrd);
    const Source* source = static_cast<const Source*>(nrrd.data);

    std::vector<float> values(count);
    for (std::size_t index = 0; index < count; ++index) {
        const float value = static_cast<float>(source[index]);
        if (!std::isfinite(value)) {
            const std::size_t x = index % nx;
            const std::size_t y = (index / nx) % ny;
            const std::size_t z = index / (nx * ny);
            return make_error(
                ErrorCode::InvalidGrid,
                "NRRD contains a non-finite scalar value",
                path,
                {
                    "voxel=(" + std::to_string(x) + "," + std::to_string(y) + "," +
                        std::to_string(z) + ")",
                    "linear_index=" + std::to_string(index),
                    "value=" + non_finite_name(value),
                });
        }
        values[index] = value;
    }
    return values;
}

Result<std::vector<float>> read_values(
    const Nrrd& nrrd,
    const GridShape& shape,
    const std::string& path)
{
    switch (nrrd.type) {
    case nrrdTypeFloat:
        return convert_values<float>(nrrd, shape, path);
    case nrrdTypeUChar:
        return convert_values<unsigned char>(nrrd, shape, path);
    case nrrdTypeUShort:
        return convert_values<unsigned short>(nrrd, shape, path);
    default:
        return make_error(
            ErrorCode::UnsupportedNrrdType,
            "NRRD scalar type is not supported",
            path,
            {"nrrd_type=" + std::to_string(nrrd.type)});
    }
}

void report_missing_spacing(
    DiagnosticSink* diagnostics,
    const std::array<bool, 3>& missing_spacing,
    const std::string& path)
{
    if (diagnostics == nullptr) {
        return;
    }

    std::string axes;
    for (std::size_t axis = 0; axis < missing_spacing.size(); ++axis) {
        if (!missing_spacing[axis]) {
            continue;
        }
        if (!axes.empty()) {
            axes += ',';
        }
        axes += std::to_string(axis);
    }
    if (axes.empty()) {
        return;
    }

    diagnostics->report(Diagnostic{
        DiagnosticSeverity::Warning,
        "nrrd.missing_spacing",
        "NRRD spacing is absent; using unit spacing for the listed axes",
        {"path=" + path, "axes=" + axes},
    });
}

Result<ScalarGrid> read_nrrd_impl(
    DiagnosticSink* diagnostics,
    const std::string& path_string)
{
    NrrdHandle header(nrrdNew());
    NrrdIoStateHandle header_io(nrrdIoStateNew());
    if (header == nullptr || header_io == nullptr) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "Teem could not allocate NRRD header state",
            path_string);
    }
    header_io->skipData = AIR_TRUE;
    if (nrrdLoad(header.get(), path_string.c_str(), header_io.get()) != 0) {
        const std::string teem_error = take_teem_error();
        const bool input_open_failed =
            teem_error.find("nrrdLoad: fopen(") != std::string::npos;
        return make_error(
            input_open_failed ? ErrorCode::InputOpenFailed
                              : ErrorCode::InvalidNrrd,
            input_open_failed ? "Could not open NRRD input file"
                              : "Teem could not read the NRRD header",
            path_string,
            {"teem_error=" + teem_error});
    }

    Result<GridShape> header_shape = read_shape(*header, path_string, false);
    if (!header_shape) {
        return std::move(header_shape).error();
    }
    Result<void> header_type = validate_supported_type(*header, path_string);
    if (!header_type) {
        return std::move(header_type).error();
    }
    std::array<bool, 3> header_missing_spacing{{false, false, false}};
    Result<GridTransform> header_transform =
        read_transform(*header, path_string, header_missing_spacing);
    if (!header_transform) {
        return std::move(header_transform).error();
    }

    NrrdHandle nrrd(nrrdNew());
    if (nrrd == nullptr) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "Teem could not allocate an NRRD object",
            path_string);
    }
    if (nrrdLoad(nrrd.get(), path_string.c_str(), nullptr) != 0) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "Teem could not load the NRRD input",
            path_string,
            {"teem_error=" + take_teem_error()});
    }

    Result<GridShape> shape = read_shape(*nrrd, path_string, true);
    if (!shape) {
        return std::move(shape).error();
    }
    Result<void> type = validate_supported_type(*nrrd, path_string);
    if (!type) {
        return std::move(type).error();
    }

    std::array<bool, 3> missing_spacing{{false, false, false}};
    Result<GridTransform> transform =
        read_transform(*nrrd, path_string, missing_spacing);
    if (!transform) {
        return std::move(transform).error();
    }

    Result<std::vector<float>> values = read_values(*nrrd, shape.value(), path_string);
    if (!values) {
        return std::move(values).error();
    }

    ScalarGrid grid(
        shape.value(),
        transform.value(),
        std::move(values).value());
    report_missing_spacing(diagnostics, missing_spacing, path_string);
    return grid;
}

} // namespace

Result<ScalarGrid> read_nrrd(
    const std::filesystem::path& path,
    DiagnosticSink* diagnostics)
{
    std::string path_string;
    try {
        path_string = path.string();
        return read_nrrd_impl(diagnostics, path_string);
    } catch (const std::bad_alloc&) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "Memory allocation failed while reading NRRD input",
            path_string);
    } catch (const std::length_error& error) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "Requested NRRD allocation exceeds container limits",
            path_string,
            {"exception=" + std::string(error.what())});
    } catch (const std::overflow_error& error) {
        return make_error(
            ErrorCode::AllocationOverflow,
            "NRRD size calculation overflowed",
            path_string,
            {"exception=" + std::string(error.what())});
    } catch (const std::invalid_argument& error) {
        return make_error(
            ErrorCode::InvalidGrid,
            "NRRD metadata could not form a ScalarGrid",
            path_string,
            {"exception=" + std::string(error.what())});
    } catch (const std::exception& error) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "Unexpected failure while reading NRRD input",
            path_string,
            {"exception=" + std::string(error.what())});
    } catch (...) {
        return make_error(
            ErrorCode::InvalidNrrd,
            "Unknown failure while reading NRRD input",
            path_string);
    }
}

} // namespace vdc
