#include "vdc/nrrd_reader.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

class RecordingDiagnosticSink final : public vdc::DiagnosticSink {
public:
    void report(const vdc::Diagnostic& diagnostic) override
    {
        diagnostics.push_back(diagnostic);
    }

    std::vector<vdc::Diagnostic> diagnostics;
};

class ThrowingDiagnosticSink final : public vdc::DiagnosticSink {
public:
    void report(const vdc::Diagnostic&) override
    {
        throw std::runtime_error("diagnostic sink failure");
    }
};

std::filesystem::path fixture_path(const std::filesystem::path& relative)
{
    return std::filesystem::path(__FILE__).parent_path().parent_path() / "fixtures" / relative;
}

bool has_context(const vdc::Error& error, const std::string& expected)
{
    return std::find(error.context.begin(), error.context.end(), expected) != error.context.end();
}

bool is_invalid_metadata(vdc::ErrorCode code)
{
    // Some Teem releases reject invalid spacing/origin during nrrdLoad;
    // others expose the metadata to the reader's explicit validation.
    return code == vdc::ErrorCode::InvalidNrrd || code == vdc::ErrorCode::InvalidGrid;
}

} // namespace

TEST_CASE("NRRD reader loads tracked float, uchar, and ushort inputs", "[unit][nrrd-reader]")
{
    SECTION("gzip float")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("sphere_float_gzip.nrrd"));

        REQUIRE(result.has_value());
        const vdc::ScalarGrid& grid = result.value();
        REQUIRE(grid.shape().sample_counts == std::array<std::size_t, 3>{{6, 6, 6}});
        CHECK(grid.sample_count() == 216);
        CHECK(grid.value_unchecked(0, 0, 0) == Catch::Approx(4.3301272F));
        CHECK(grid.value_unchecked(2, 2, 2) == Catch::Approx(0.8660254F));
    }

    SECTION("uchar")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("plane_uchar.nrrd"));

        REQUIRE(result.has_value());
        const vdc::ScalarGrid& grid = result.value();
        CHECK(grid.value_unchecked(0, 0, 0) == 20.0F);
        CHECK(grid.value_unchecked(5, 0, 0) == 45.0F);
    }

    SECTION("ushort")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("sphere_ushort.nrrd"));

        REQUIRE(result.has_value());
        const vdc::ScalarGrid& grid = result.value();
        CHECK(grid.value_unchecked(0, 0, 0) == 4330.0F);
        CHECK(grid.value_unchecked(2, 2, 2) == 866.0F);
    }
}

TEST_CASE("NRRD reader preserves supported origin and legacy spacing precision",
          "[unit][nrrd-reader]")
{
    const vdc::Result<vdc::ScalarGrid> transformed =
        vdc::read_nrrd(fixture_path("nonuniform_origin_float.nrrd"));
    REQUIRE(transformed.has_value());
    CHECK(transformed.value().transform().origin ==
          std::array<double, 3>{{-3.0, 4.0, 10.0}});
    CHECK(transformed.value().transform().spacing ==
          std::array<double, 3>{{0.5, 1.25, 2.0}});

    const vdc::Result<vdc::ScalarGrid> rounded =
        vdc::read_nrrd(fixture_path("nrrd_reader/spacing_rounding_ascii.nrrd"));
    REQUIRE(rounded.has_value());
    CHECK(rounded.value().transform().spacing == std::array<double, 3>{
                                                         static_cast<double>(0.1F),
                                                         static_cast<double>(0.2F),
                                                         static_cast<double>(0.3F)});
}

TEST_CASE("NRRD reader accepts representable space directions",
          "[unit][nrrd-reader]")
{
    SECTION("axis-aligned directions")
    {
        const vdc::Result<vdc::ScalarGrid> result = vdc::read_nrrd(
            fixture_path("nrrd_reader/axis_aligned_directions_ascii.nrrd"));

        REQUIRE(result.has_value());
        CHECK(result.value().transform().origin ==
              std::array<double, 3>{{-3.0, 4.0, 10.0}});
        CHECK(result.value().transform().spacing == std::array<double, 3>{
                                                         static_cast<double>(0.1F),
                                                         1.25,
                                                         2.5});
    }

    SECTION("direction and scalar spacing metadata mixed by axis")
    {
        const vdc::Result<vdc::ScalarGrid> result = vdc::read_nrrd(
            fixture_path("nrrd_reader/mixed_directions_spacings_ascii.nrrd"));

        REQUIRE(result.has_value());
        CHECK(result.value().transform().origin ==
              std::array<double, 3>{{1.0, 2.0, 3.0}});
        CHECK(result.value().transform().spacing ==
              std::array<double, 3>{{0.5, 1.25, 2.0}});
    }
}

TEST_CASE("NRRD reader warns and uses unit spacing when metadata is absent",
          "[unit][nrrd-reader]")
{
    RecordingDiagnosticSink diagnostics;
    const vdc::Result<vdc::ScalarGrid> result = vdc::read_nrrd(
        fixture_path("nrrd_reader/missing_spacing_ascii.nrrd"),
        &diagnostics);

    REQUIRE(result.has_value());
    CHECK(result.value().transform().spacing == std::array<double, 3>{{1.0, 1.0, 1.0}});
    REQUIRE(diagnostics.diagnostics.size() == 1);
    CHECK(diagnostics.diagnostics.front().severity == vdc::DiagnosticSeverity::Warning);
    CHECK(diagnostics.diagnostics.front().code == "nrrd.missing_spacing");
    CHECK(std::find(
              diagnostics.diagnostics.front().context.begin(),
              diagnostics.diagnostics.front().context.end(),
              "axes=0,1,2") != diagnostics.diagnostics.front().context.end());
}

TEST_CASE("NRRD reader reports the first non-finite voxel", "[unit][nrrd-reader]")
{
    const vdc::Result<vdc::ScalarGrid> result =
        vdc::read_nrrd(fixture_path("nrrd_reader/nonfinite_ascii.nrrd"));

    REQUIRE_FALSE(result.has_value());
    CHECK(result.error().code == vdc::ErrorCode::InvalidGrid);
    CHECK(has_context(result.error(), "voxel=(1,0,1)"));
    CHECK(has_context(result.error(), "linear_index=5"));
    CHECK(has_context(result.error(), "value=NaN"));
}

TEST_CASE("NRRD reader rejects unsupported or invalid metadata", "[unit][nrrd-reader]")
{
    SECTION("dimension")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/invalid_dimension_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error().code == vdc::ErrorCode::InvalidNrrd);
    }

    SECTION("type")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/unsupported_double_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error().code == vdc::ErrorCode::UnsupportedNrrdType);
    }

    SECTION("spacing")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/invalid_spacing_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(is_invalid_metadata(result.error().code));
    }

    SECTION("origin")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/invalid_origin_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(is_invalid_metadata(result.error().code));
    }

    SECTION("rotated direction")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/rotated_direction_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(is_invalid_metadata(result.error().code));
    }

    SECTION("reflected direction")
    {
        const vdc::Result<vdc::ScalarGrid> result =
            vdc::read_nrrd(fixture_path("nrrd_reader/reflected_direction_ascii.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(is_invalid_metadata(result.error().code));
    }
}

TEST_CASE("NRRD reader rejects invalid headers before loading attached data",
          "[unit][nrrd-reader]")
{
    SECTION("unsupported type")
    {
        // The fixture intentionally has only a truncated data body. Receiving the
        // type-specific error proves validation completed during the skipData pass.
        const vdc::Result<vdc::ScalarGrid> result = vdc::read_nrrd(
            fixture_path("nrrd_reader/unsupported_double_header_only.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error().code == vdc::ErrorCode::UnsupportedNrrdType);
    }

    SECTION("dimension")
    {
        // As above, a full load would fail for the truncated body before the
        // reader could produce this dimension-specific error.
        const vdc::Result<vdc::ScalarGrid> result = vdc::read_nrrd(
            fixture_path("nrrd_reader/invalid_dimension_header_only.nrrd"));
        REQUIRE_FALSE(result.has_value());
        CHECK(result.error().code == vdc::ErrorCode::InvalidNrrd);
        CHECK(has_context(result.error(), "dimension=2"));
    }
}

TEST_CASE("NRRD reader contains I/O and callback failures", "[unit][nrrd-reader]")
{
    const vdc::Result<vdc::ScalarGrid> missing =
        vdc::read_nrrd(fixture_path("nrrd_reader/does_not_exist.nrrd"));
    REQUIRE_FALSE(missing.has_value());
    CHECK(missing.error().code == vdc::ErrorCode::InputOpenFailed);

    ThrowingDiagnosticSink diagnostics;
    vdc::Result<vdc::ScalarGrid> callback_result = vdc::Error{
        vdc::ErrorCode::InvalidNrrd,
        "uninitialized",
        {}};
    REQUIRE_NOTHROW(callback_result = vdc::read_nrrd(
                        fixture_path("nrrd_reader/missing_spacing_ascii.nrrd"),
                        &diagnostics));
    REQUIRE_FALSE(callback_result.has_value());
    CHECK(callback_result.error().code == vdc::ErrorCode::InvalidNrrd);
}
