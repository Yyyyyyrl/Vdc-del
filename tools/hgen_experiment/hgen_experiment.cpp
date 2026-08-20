#include "hgen_field_source.h"

#include "vdc/extraction.h"
#include "vdc/mesh_io.h"
#include "vdc/pipeline_stats.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#ifndef VDC_HGEN_REVISION
#define VDC_HGEN_REVISION "unknown"
#endif

namespace {

struct Arguments {
    std::string field;
    std::size_t size = 17U;
    std::optional<double> isovalue;
    std::optional<int> separation_distance;
    std::optional<int> separation_splits;
    std::filesystem::path output_directory;
    bool help = false;
};

struct ExperimentField {
    vdc::hgen::FieldDefinition definition;
    double isovalue = 0.0;
};

struct FieldResidual {
    double maximum = 0.0;
    double mean = 0.0;
};

void print_usage(std::ostream &output) {
    output << "Usage: vdc-hgen-experiment --field "
              "sphere|cube|two-cubes|three-cubes-dir111|three-cubes-dir124 "
              "--output-dir DIR [--size N] [--isovalue V] "
              "[--sep-dist D --sep-split K]\n";
}

[[nodiscard]] bool parse_size(const std::string &token, std::size_t &value) {
    try {
        std::size_t consumed = 0;
        const unsigned long long parsed = std::stoull(token, &consumed);
        if (consumed != token.size() || parsed < 9ULL || parsed > 512ULL) {
            return false;
        }
        value = static_cast<std::size_t>(parsed);
        return true;
    } catch (...) {
        return false;
    }
}

[[nodiscard]] bool parse_double(const std::string &token, double &value) {
    try {
        std::size_t consumed = 0;
        value = std::stod(token, &consumed);
        return consumed == token.size() && std::isfinite(value) && value > 0.0;
    } catch (...) {
        return false;
    }
}

[[nodiscard]] bool parse_integer(const std::string &token, int minimum, int &value) {
    try {
        std::size_t consumed = 0;
        const int parsed = std::stoi(token, &consumed);
        if (consumed != token.size() || parsed < minimum) {
            return false;
        }
        value = parsed;
        return true;
    } catch (...) {
        return false;
    }
}

[[nodiscard]] std::optional<Arguments> parse_arguments(int argc, char **argv, std::string &error) {
    Arguments arguments;
    for (int index = 1; index < argc; ++index) {
        const std::string option(argv[index]);
        if (option == "-h" || option == "--help") {
            arguments.help = true;
            continue;
        }
        if (index + 1 >= argc) {
            error = "Missing value for " + option + ".";
            return std::nullopt;
        }
        const std::string value(argv[++index]);
        if (option == "--field") {
            arguments.field = value;
        } else if (option == "--output-dir") {
            arguments.output_directory = value;
        } else if (option == "--size") {
            if (!parse_size(value, arguments.size)) {
                error = "--size expects an integer from 9 through 512.";
                return std::nullopt;
            }
        } else if (option == "--isovalue") {
            double isovalue = 0.0;
            if (!parse_double(value, isovalue)) {
                error = "--isovalue expects a finite positive number.";
                return std::nullopt;
            }
            arguments.isovalue = isovalue;
        } else if (option == "--sep-dist") {
            int distance = 0;
            if (!parse_integer(value, 1, distance)) {
                error = "--sep-dist expects a positive integer.";
                return std::nullopt;
            }
            arguments.separation_distance = distance;
        } else if (option == "--sep-split") {
            int splits = 0;
            if (!parse_integer(value, 0, splits)) {
                error = "--sep-split expects a nonnegative integer.";
                return std::nullopt;
            }
            arguments.separation_splits = splits;
        } else {
            error = "Unknown option: " + option;
            return std::nullopt;
        }
    }

    if (!arguments.help) {
        if (arguments.field.empty()) {
            error = "--field is required.";
            return std::nullopt;
        }
        if (arguments.output_directory.empty()) {
            error = "--output-dir is required.";
            return std::nullopt;
        }
        if (arguments.separation_distance.has_value() != arguments.separation_splits.has_value()) {
            error = "--sep-dist and --sep-split must be provided together.";
            return std::nullopt;
        }
    }
    return arguments;
}

[[nodiscard]] std::optional<ExperimentField> make_field(const Arguments &arguments,
                                                        std::string &error) {
    const double center = static_cast<double>(arguments.size - 1U) / 2.0;
    ExperimentField field;
    if (arguments.field == "sphere") {
        field.definition.components.push_back({vdc::hgen::ComponentKind::Sphere,
                                               {center, center, center},
                                               std::nullopt,
                                               std::nullopt});
        field.isovalue = static_cast<double>(arguments.size - 1U) / 4.0;
    } else if (arguments.field == "cube") {
        field.definition.components.push_back(
            {vdc::hgen::ComponentKind::Cube, {center, center, center}, std::nullopt, std::nullopt});
        field.isovalue = static_cast<double>(arguments.size - 1U) / 4.0;
    } else if (arguments.field == "two-cubes") {
        const double radius = static_cast<double>(arguments.size - 1U) * 3.0 / 16.0;
        const double shift = radius * 2.0 / 3.0;
        field.definition.components.push_back({vdc::hgen::ComponentKind::Cube,
                                               {center - shift, center - shift, center},
                                               std::nullopt,
                                               std::nullopt});
        field.definition.components.push_back({vdc::hgen::ComponentKind::Cube,
                                               {center + shift, center + shift, center},
                                               std::nullopt,
                                               std::nullopt});
        field.isovalue = radius;
    } else if (arguments.field == "three-cubes-dir111" || arguments.field == "three-cubes-dir124") {
        const double scale = static_cast<double>(arguments.size) / 60.0;
        const vdc::Point3d direction = arguments.field == "three-cubes-dir111"
                                           ? vdc::Point3d{1.0, 1.0, 1.0}
                                           : vdc::Point3d{1.0, 2.0, 4.0};
        const std::vector<vdc::Point3d> centers =
            arguments.field == "three-cubes-dir111" ? std::vector<vdc::Point3d>{{20.0, 20.0, 20.0},
                                                                                {33.0, 30.0, 15.0},
                                                                                {28.0, 40.0, 20.0}}
                                                    : std::vector<vdc::Point3d>{{20.0, 20.0, 20.0},
                                                                                {33.0, 27.0, 20.0},
                                                                                {27.0, 35.0, 25.0}};
        for (vdc::Point3d component_center : centers) {
            component_center.x *= scale;
            component_center.y *= scale;
            component_center.z *= scale;
            field.definition.components.push_back(
                {vdc::hgen::ComponentKind::Cube, component_center, direction, std::nullopt});
        }
        field.isovalue = 6.0 * scale;
    } else {
        error = "Unsupported field: " + arguments.field;
        return std::nullopt;
    }
    if (arguments.isovalue) {
        field.isovalue = *arguments.isovalue;
    }
    const double maximum = static_cast<double>(arguments.size - 1U);
    for (const vdc::hgen::Component &component : field.definition.components) {
        if (component.direction || component.side_direction) {
            continue;
        }
        if (component.center.x - field.isovalue <= 0.0 ||
            component.center.y - field.isovalue <= 0.0 ||
            component.center.z - field.isovalue <= 0.0 ||
            component.center.x + field.isovalue >= maximum ||
            component.center.y + field.isovalue >= maximum ||
            component.center.z + field.isovalue >= maximum) {
            error = "The isovalue must keep every generated component inside the grid boundary.";
            return std::nullopt;
        }
    }
    return field;
}

[[nodiscard]] bool grid_boundary_crosses_isovalue(const vdc::ScalarGrid &grid, double isovalue) {
    const auto &size = grid.shape().sample_counts;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (std::size_t z = 0; z < size[2]; ++z) {
        for (std::size_t y = 0; y < size[1]; ++y) {
            for (std::size_t x = 0; x < size[0]; ++x) {
                if (x != 0U && y != 0U && z != 0U && x + 1U != size[0] && y + 1U != size[1] &&
                    z + 1U != size[2]) {
                    continue;
                }
                const double value = grid.value_unchecked(x, y, z);
                minimum = std::min(minimum, value);
                maximum = std::max(maximum, value);
            }
        }
    }
    return minimum < isovalue && maximum >= isovalue;
}

[[nodiscard]] vdc::Result<FieldResidual>
compute_field_residual(const vdc::hgen::FieldSource &source, const vdc::Mesh &mesh,
                       double isovalue) {
    FieldResidual result;
    double sum = 0.0;
    for (std::size_t index = 0; index < mesh.vertices.size(); ++index) {
        auto scalar = source.scalar_at(mesh.vertices[index]);
        if (!scalar) {
            vdc::Error error = std::move(scalar).error();
            error.context.push_back("mesh_vertex=" + std::to_string(index));
            return error;
        }
        const double residual = std::abs(scalar.value() - isovalue);
        result.maximum = std::max(result.maximum, residual);
        sum += residual;
    }
    if (!mesh.vertices.empty()) {
        result.mean = sum / static_cast<double>(mesh.vertices.size());
    }
    return result;
}

void print_error(const vdc::Error &error) {
    std::cerr << "Error: " << error.message << '\n';
    for (const std::string &context : error.context) {
        std::cerr << "  " << context << '\n';
    }
}

[[nodiscard]] std::string json_string(std::string_view value) {
    std::string result = "\"";
    for (const char character : value) {
        if (character == '\\' || character == '"') {
            result.push_back('\\');
        }
        result.push_back(character);
    }
    result.push_back('"');
    return result;
}

[[nodiscard]] vdc::Result<void> write_stats(const std::filesystem::path &path,
                                            const vdc::ExtractionResult &result,
                                            std::string_view field, double isovalue,
                                            const std::filesystem::path &mesh_path) {
    std::ofstream output(path);
    if (!output) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to open HGen experiment statistics output.",
                          {"path=" + path.string()}};
    }
    vdc::StatsJsonContext context;
    context.tool = "vdc-hgen-experiment";
    context.input_path = "hgen:" + std::string(field);
    context.output_path = mesh_path.string();
    context.isovalue = isovalue;
    vdc::render_pipeline_stats_json(output, result.stats, context);
    if (!output.flush()) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to flush HGen experiment statistics output.",
                          {"path=" + path.string()}};
    }
    return {};
}

[[nodiscard]] vdc::Result<void> write_config(const std::filesystem::path &path,
                                             const Arguments &arguments,
                                             const ExperimentField &field) {
    std::ofstream output(path);
    if (!output) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to open HGen experiment configuration output.",
                          {"path=" + path.string()}};
    }
    output << "{\n";
    output << "  \"field\": " << json_string(arguments.field) << ",\n";
    output << "  \"size\": " << arguments.size << ",\n";
    output << "  \"isovalue\": " << std::setprecision(17) << field.isovalue << ",\n";
    output << "  \"hgen_revision\": " << json_string(VDC_HGEN_REVISION) << ",\n";
    output << "  \"legacy_separation\": ";
    if (arguments.separation_distance) {
        output << "{\"distance\": " << *arguments.separation_distance
               << ", \"splits\": " << *arguments.separation_splits << "},\n";
    } else {
        output << "null,\n";
    }
    output << "  \"components\": [\n";
    for (std::size_t index = 0; index < field.definition.components.size(); ++index) {
        const vdc::hgen::Component &component = field.definition.components[index];
        output << "    {\"kind\": " << json_string(vdc::hgen::component_kind_name(component.kind))
               << ", \"center\": [" << component.center.x << ", " << component.center.y << ", "
               << component.center.z << "]";
        if (component.direction) {
            output << ", \"direction\": [" << component.direction->x << ", "
                   << component.direction->y << ", " << component.direction->z << "]";
        }
        if (component.side_direction) {
            output << ", \"side_direction\": [" << component.side_direction->x << ", "
                   << component.side_direction->y << ", " << component.side_direction->z << "]";
        }
        output << "}";
        output << (index + 1U == field.definition.components.size() ? "\n" : ",\n");
    }
    output << "  ]\n";
    output << "}\n";
    if (!output.flush()) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to flush HGen experiment configuration output.",
                          {"path=" + path.string()}};
    }
    return {};
}

[[nodiscard]] vdc::Result<void> write_field_metrics(const std::filesystem::path &path,
                                                    bool boundary_crosses,
                                                    const FieldResidual &centroid,
                                                    const FieldResidual &hermite) {
    std::ofstream output(path);
    if (!output) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to open HGen field-metrics output.",
                          {"path=" + path.string()}};
    }
    output << std::setprecision(17);
    output << "{\n";
    output << "  \"boundary_crosses_isovalue\": " << (boundary_crosses ? "true" : "false") << ",\n";
    output << "  \"centroid\": {\"max_abs_scalar_residual\": " << centroid.maximum
           << ", \"mean_abs_scalar_residual\": " << centroid.mean << "},\n";
    output << "  \"hermite\": {\"max_abs_scalar_residual\": " << hermite.maximum
           << ", \"mean_abs_scalar_residual\": " << hermite.mean << "}\n";
    output << "}\n";
    if (!output.flush()) {
        return vdc::Error{vdc::ErrorCode::OutputWriteFailed,
                          "Unable to flush HGen field-metrics output.",
                          {"path=" + path.string()}};
    }
    return {};
}

[[nodiscard]] vdc::Result<void> write_result(const std::filesystem::path &directory,
                                             std::string_view label, std::string_view field_name,
                                             double isovalue, const vdc::ExtractionResult &result) {
    const std::filesystem::path mesh_path = directory / (std::string(label) + ".off");
    auto mesh_write = vdc::write_off(mesh_path, result.mesh);
    if (!mesh_write) {
        return mesh_write.error();
    }
    const std::filesystem::path ply_path = directory / (std::string(label) + ".ply");
    auto ply_write = vdc::write_ply(ply_path, result.mesh);
    if (!ply_write) {
        return ply_write.error();
    }
    return write_stats(directory / (std::string(label) + ".stats.json"), result, field_name,
                       isovalue, mesh_path);
}

} // namespace

int main(int argc, char **argv) {
    std::string error;
    const std::optional<Arguments> arguments = parse_arguments(argc, argv, error);
    if (!arguments) {
        std::cerr << "Error: " << error << '\n';
        print_usage(std::cerr);
        return 2;
    }
    if (arguments->help) {
        print_usage(std::cout);
        return 0;
    }

    const std::optional<ExperimentField> experiment = make_field(*arguments, error);
    if (!experiment) {
        std::cerr << "Error: " << error << '\n';
        return 2;
    }

    auto source_result = vdc::hgen::FieldSource::create(experiment->definition);
    if (!source_result) {
        print_error(source_result.error());
        return 1;
    }
    std::unique_ptr<vdc::hgen::FieldSource> source = std::move(source_result).value();
    auto grid_result =
        source->make_scalar_grid({arguments->size, arguments->size, arguments->size});
    if (!grid_result) {
        print_error(grid_result.error());
        return 1;
    }
    vdc::ScalarGrid grid = std::move(grid_result).value();
    const bool boundary_crosses = grid_boundary_crosses_isovalue(grid, experiment->isovalue);

    vdc::ExtractionOptions centroid_options;
    centroid_options.isovalue = experiment->isovalue;
    if (arguments->separation_distance) {
        centroid_options.site_selection.legacy_separation_enabled = true;
        centroid_options.site_selection.legacy_separation_distance =
            *arguments->separation_distance;
        centroid_options.site_selection.legacy_separation_splits = *arguments->separation_splits;
    }
    auto centroid = vdc::extract_isosurface(grid, centroid_options);
    if (!centroid) {
        print_error(centroid.error());
        return 1;
    }

    vdc::ExtractionOptions hermite_options = centroid_options;
    hermite_options.site_selection.placement = vdc::SitePlacement::HermiteQef;
    auto hermite =
        vdc::extract_isosurface(vdc::ExtractionInput{grid, source.get()}, hermite_options);
    if (!hermite) {
        print_error(hermite.error());
        return 1;
    }
    auto centroid_residual =
        compute_field_residual(*source, centroid.value().mesh, experiment->isovalue);
    auto hermite_residual =
        compute_field_residual(*source, hermite.value().mesh, experiment->isovalue);
    if (!centroid_residual) {
        print_error(centroid_residual.error());
        return 1;
    }
    if (!hermite_residual) {
        print_error(hermite_residual.error());
        return 1;
    }
    std::error_code filesystem_error;
    std::filesystem::create_directories(arguments->output_directory, filesystem_error);
    if (filesystem_error) {
        std::cerr << "Error: Unable to create output directory: " << filesystem_error.message()
                  << '\n';
        return 1;
    }

    auto centroid_write = write_result(arguments->output_directory, "centroid", arguments->field,
                                       experiment->isovalue, centroid.value());
    if (!centroid_write) {
        print_error(centroid_write.error());
        return 1;
    }
    auto hermite_write = write_result(arguments->output_directory, "hermite", arguments->field,
                                      experiment->isovalue, hermite.value());
    if (!hermite_write) {
        print_error(hermite_write.error());
        return 1;
    }
    auto config_write =
        write_config(arguments->output_directory / "config.json", *arguments, *experiment);
    if (!config_write) {
        print_error(config_write.error());
        return 1;
    }
    auto metrics_write =
        write_field_metrics(arguments->output_directory / "field_metrics.json", boundary_crosses,
                            centroid_residual.value(), hermite_residual.value());
    if (!metrics_write) {
        print_error(metrics_write.error());
        return 1;
    }

    std::cout << arguments->field << " centroid: " << centroid.value().mesh.vertices.size()
              << " vertices, " << centroid.value().mesh.triangles.size() << " triangles\n";
    std::cout << arguments->field << " hermite: " << hermite.value().mesh.vertices.size()
              << " vertices, " << hermite.value().mesh.triangles.size() << " triangles, "
              << hermite.value().stats.hermite_qef_solved << "/"
              << hermite.value().stats.hermite_qef_attempted << " QEF solved\n";
    std::cout << "boundary crossing: " << (boundary_crosses ? "yes" : "no")
              << "; scalar residual max centroid/hermite: " << centroid_residual.value().maximum
              << "/" << hermite_residual.value().maximum << "\n";
    return 0;
}
