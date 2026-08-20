#include "cli/command_line.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

using vdc::cli::CliConfig;
using vdc::cli::CommandLineAction;
using vdc::cli::MeshFormat;

using CheckConfig = std::function<void(const CliConfig &)>;

struct OptionCase {
    std::string spelling;
    std::vector<std::string> options;
    CheckConfig check;
};

[[nodiscard]] std::uint64_t fnv1a(const std::string &text) {
    std::uint64_t hash = 14695981039346656037ULL;
    for (const char character : text) {
        const auto byte = static_cast<unsigned char>(character);
        hash ^= byte;
        hash *= 1099511628211ULL;
    }
    return hash;
}

[[nodiscard]] vdc::cli::CommandLineResult parse_success(std::vector<std::string> options,
                                                        const std::string &isovalue = "0",
                                                        const std::string &input = "field.nrrd") {
    options.push_back(isovalue);
    options.push_back(input);
    auto parsed = vdc::cli::parse_command_line(options);
    const std::string parse_message = parsed ? "" : parsed.error().message;
    INFO(parse_message);
    REQUIRE(parsed);
    REQUIRE(parsed.value().action == CommandLineAction::Run);
    return std::move(parsed).value();
}

[[nodiscard]] std::string parse_error(const std::vector<std::string> &arguments) {
    auto parsed = vdc::cli::parse_command_line(arguments);
    REQUIRE_FALSE(parsed);
    REQUIRE(parsed.error().code == vdc::ErrorCode::InvalidArgument);
    return parsed.error().message;
}

} // namespace

TEST_CASE("the option registry preserves every legacy spelling", "[unit][cli]") {
    const std::set<std::string> legacy_spellings = {
        "-o",
        "-off",
        "-ply",
        "-sep_dist",
        "-sep_split",
        "-max_sep",
        "-site_subdiv",
        "-max_sep_region",
        "-supersample",
        "-multi_isov",
        "-single_isov",
        "-position_delv_on_grid_center",
        "-position_multi_isov_on_delv",
        "-multi_isov_trace",
        "-foldover",
        "-use_sep_dir",
        "-move_cap_strict",
        "-move_cap_relax",
        "-move_cap",
        "-no_move_cap",
        "-out_delv",
        "-dump_site_selection",
        "-dump_facet_example",
        "-dump_multicycle",
        "-dump_multicycle_vertex",
        "-dump_isovertex_map",
        "-refine_small_angles",
        "-min_angle",
        "-max_angle",
        "-refine_max_iterations",
        "-refine_max_inserted_per_iteration",
        "-no_dihedral_flip",
        "-dihedral_angle_threshold",
        "-terse",
        "-help",
        "-timing_stats",
        "-debug",
        "-no_modcyc",
        "-pair_decider",
    };

    std::set<std::string> registered;
    for (const auto &option : vdc::cli::option_registry()) {
        CHECK(registered.insert(option.canonical_spelling).second);
        CHECK_FALSE(option.help.empty());
        for (const std::string &alias : option.aliases) {
            CHECK(registered.insert(alias).second);
        }
    }

    for (const std::string &spelling : legacy_spellings) {
        CHECK(registered.count(spelling) == 1U);
    }
    CHECK(registered.count("-h") == 1U);
    CHECK(registered.count("--help") == 1U);
}

TEST_CASE("all legacy options are accepted by the table-driven parser", "[unit][cli]") {
    const std::vector<OptionCase> cases = {
        {"-o",
         {"-o", "custom.off"},
         [](const CliConfig &config) { CHECK(config.output_path == "custom.off"); }},
        {"-off",
         {"-off"},
         [](const CliConfig &config) {
             CHECK(config.output_format == MeshFormat::Off);
             CHECK(config.output_format_was_explicit);
         }},
        {"-ply",
         {"-ply"},
         [](const CliConfig &config) { CHECK(config.output_format == MeshFormat::Ply); }},
        {"-sep_dist",
         {"-sep_dist", "2"},
         [](const CliConfig &config) {
             CHECK(config.extraction.site_selection.legacy_separation_enabled);
             CHECK(config.extraction.site_selection.legacy_separation_distance == 2);
         }},
        {"-sep_split",
         {"-sep_split", "2"},
         [](const CliConfig &config) {
             CHECK(config.extraction.site_selection.legacy_separation_enabled);
             CHECK(config.extraction.site_selection.legacy_separation_splits == 2);
         }},
        {"-max_sep",
         {"-max_sep", "1.5"},
         [](const CliConfig &config) {
             CHECK(config.extraction.site_selection.maximal_separation_enabled);
             CHECK(config.extraction.site_selection.maximal_separation_distance == 1.5);
         }},
        {"-site_subdiv",
         {"-site_subdiv", "2"},
         [](const CliConfig &config) { CHECK(config.extraction.site_selection.subdivision == 2); }},
        {"-max_sep_region",
         {"-max_sep", "1", "-max_sep_region", "-3 -2 -1 4 5 6 0.5"},
         [](const CliConfig &config) {
             REQUIRE(config.extraction.site_selection.regions.size() == 1U);
             CHECK(config.extraction.site_selection.regions.front().minimum[0] == -3.0);
             CHECK(config.extraction.site_selection.regions.front().distance == 0.5);
         }},
        {"-supersample",
         {"-supersample", "3"},
         [](const CliConfig &config) {
             CHECK(config.supersampling_was_requested);
             CHECK(config.extraction.supersample_factor == 3);
         }},
        {"-multi_isov",
         {"-single_isov", "-multi_isov"},
         [](const CliConfig &config) {
             CHECK(config.extraction.site_selection.multiple_isovertices);
         }},
        {"-single_isov",
         {"-single_isov"},
         [](const CliConfig &config) {
             CHECK_FALSE(config.extraction.site_selection.multiple_isovertices);
         }},
        {"-position_delv_on_grid_center",
         {"-position_delv_on_grid_center"},
         [](const CliConfig &config) {
             CHECK(config.extraction.site_selection.placement ==
                   vdc::SitePlacement::GridCubeCenter);
         }},
        {"-position_multi_isov_on_delv",
         {"-position_multi_isov_on_delv"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.position_multiple_isovertices_on_site);
         }},
        {"-multi_isov_trace",
         {"-multi_isov_trace"},
         [](const CliConfig &config) { CHECK(config.multi_isovertex_trace); }},
        {"-foldover",
         {"-foldover"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.foldover_resolution_enabled);
         }},
        {"-use_sep_dir",
         {"-use_sep_dir"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.separation_direction_enabled);
         }},
        {"-move_cap_strict",
         {"-move_cap_relax", "-move_cap_strict"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.move_cap_enabled);
             CHECK(config.extraction.cycles.strict_move_cap);
         }},
        {"-move_cap_relax",
         {"-move_cap_relax"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.move_cap_enabled);
             CHECK_FALSE(config.extraction.cycles.strict_move_cap);
         }},
        {"-move_cap",
         {"-move_cap_relax", "-move_cap"},
         [](const CliConfig &config) {
             CHECK(config.extraction.cycles.move_cap_enabled);
             CHECK(config.extraction.cycles.strict_move_cap);
         }},
        {"-no_move_cap",
         {"-no_move_cap"},
         [](const CliConfig &config) { CHECK_FALSE(config.extraction.cycles.move_cap_enabled); }},
        {"-out_delv",
         {"-out_delv"},
         [](const CliConfig &config) {
             CHECK(config.write_delaunay);
             CHECK_FALSE(config.write_delaunay_with_bounds);
         }},
        {"-dump_site_selection",
         {"-dump_site_selection", "sites.json"},
         [](const CliConfig &config) { CHECK(config.dump_site_selection_json == "sites.json"); }},
        {"-dump_facet_example",
         {"-dump_facet_example", "facet.json"},
         [](const CliConfig &config) { CHECK(config.dump_facet_example_json == "facet.json"); }},
        {"-dump_multicycle",
         {"-dump_multicycle", "cycle.json"},
         [](const CliConfig &config) { CHECK(config.dump_multicycle_json == "cycle.json"); }},
        {"-dump_multicycle_vertex",
         {"-dump_multicycle_vertex", "7"},
         [](const CliConfig &config) { CHECK(config.dump_multicycle_vertex == 7); }},
        {"-dump_isovertex_map",
         {"-dump_isovertex_map", "map.txt"},
         [](const CliConfig &config) { CHECK(config.dump_isovertex_map == "map.txt"); }},
        {"-refine_small_angles",
         {"-refine_small_angles"},
         [](const CliConfig &config) { CHECK(config.extraction.refinement.enabled); }},
        {"-min_angle",
         {"-min_angle", "15"},
         [](const CliConfig &config) {
             CHECK(config.extraction.refinement.minimum_angle_enabled);
             CHECK(config.extraction.refinement.minimum_surface_angle_degrees == 15.0);
         }},
        {"-max_angle",
         {"-max_angle", "120"},
         [](const CliConfig &config) {
             CHECK(config.extraction.refinement.maximum_angle_enabled);
             CHECK(config.extraction.refinement.maximum_surface_angle_degrees == 120.0);
         }},
        {"-refine_max_iterations",
         {"-refine_max_iterations", "4"},
         [](const CliConfig &config) {
             CHECK(config.extraction.refinement.maximum_iterations == 4U);
         }},
        {"-refine_max_inserted_per_iteration",
         {"-refine_max_inserted_per_iteration", "9"},
         [](const CliConfig &config) {
             CHECK(config.extraction.refinement.maximum_insertions_per_iteration == 9U);
         }},
        {"-no_dihedral_flip",
         {"-no_dihedral_flip"},
         [](const CliConfig &config) {
             CHECK_FALSE(config.extraction.dihedral.flip_small_dihedral_cells);
         }},
        {"-dihedral_angle_threshold",
         {"-dihedral_angle_threshold", "12.5"},
         [](const CliConfig &config) {
             CHECK(config.extraction.dihedral.angle_threshold_degrees == 12.5);
         }},
        {"-terse", {"-terse"}, [](const CliConfig &config) { CHECK(config.terse); }},
        {"-timing_stats",
         {"-timing_stats"},
         [](const CliConfig &config) { CHECK(config.timing_statistics); }},
        {"-debug", {"-debug"}, [](const CliConfig &config) { CHECK(config.debug); }},
        {"-no_modcyc",
         {"-no_modcyc"},
         [](const CliConfig &config) { CHECK_FALSE(config.extraction.cycles.repair_enabled); }},
        {"-pair_decider",
         {"-pair_decider"},
         [](const CliConfig &config) { CHECK(config.extraction.cycles.pairing_decider_enabled); }},
    };

    for (const OptionCase &option_case : cases) {
        DYNAMIC_SECTION(option_case.spelling) {
            const auto result = parse_success(option_case.options);
            option_case.check(result.config);
        }
    }

    for (const std::string help_option : {"-help", "-h", "--help"}) {
        DYNAMIC_SECTION(help_option) {
            auto parsed = vdc::cli::parse_command_line({help_option});
            REQUIRE(parsed);
            CHECK(parsed.value().action == CommandLineAction::ShowHelp);
        }
    }
}

TEST_CASE("positional parsing preserves ordering and trailing-token behavior", "[unit][cli]") {
    SECTION("options before positionals are applied") {
        const auto result = parse_success({"-ply"});
        CHECK(result.config.output_format == MeshFormat::Ply);
    }

    SECTION("option-looking tokens after the input remain ignored") {
        auto parsed = vdc::cli::parse_command_line({"0", "field.nrrd", "-ply", "ignored"});
        REQUIRE(parsed);
        CHECK(parsed.value().config.output_format == MeshFormat::Off);
        CHECK_FALSE(parsed.value().config.output_format_was_explicit);
    }

    SECTION("legacy help remains recognized after positionals") {
        auto parsed = vdc::cli::parse_command_line({"0", "field.nrrd", "-help"});
        REQUIRE(parsed);
        CHECK(parsed.value().action == CommandLineAction::ShowHelp);
    }
}

TEST_CASE("zero and negative positional isovalues use float comparison semantics", "[unit][cli]") {
    const auto zero = parse_success({}, "0");
    CHECK(zero.config.extraction.isovalue == 0.0);

    const auto negative = parse_success({}, "-0.5");
    CHECK(negative.config.extraction.isovalue == -0.5);

    auto terminated = vdc::cli::parse_command_line({"--", "-0.25", "field.nrrd"});
    REQUIRE(terminated);
    CHECK(terminated.value().config.extraction.isovalue == -0.25);

    const auto rounded = parse_success({}, "0.10000000000000001");
    CHECK(rounded.config.extraction.isovalue ==
          static_cast<double>(static_cast<float>(0.10000000000000001)));
}

TEST_CASE("strict conversion rejects malformed and out-of-range values", "[unit][cli]") {
    const std::vector<std::vector<std::string>> failures = {
        {"12abc", "field.nrrd"},
        {"nan", "field.nrrd"},
        {"inf", "field.nrrd"},
        {"+-0.5", "field.nrrd"},
        {"++0.5", "field.nrrd"},
        {"--", "-0.5abc", "field.nrrd"},
        {"-sep_dist", "2abc", "0", "field.nrrd"},
        {"-sep_dist", "0", "0", "field.nrrd"},
        {"-sep_split", "-1", "0", "field.nrrd"},
        {"-sep_split", "+-1", "0", "field.nrrd"},
        {"-max_sep", "0", "0", "field.nrrd"},
        {"-site_subdiv", "-1", "0", "field.nrrd"},
        {"-supersample", "0", "0", "field.nrrd"},
        {"-dump_multicycle_vertex", "-1", "0", "field.nrrd"},
        {"-min_angle", "180", "0", "field.nrrd"},
        {"-max_angle", "0", "0", "field.nrrd"},
        {"-dihedral_angle_threshold", "181", "0", "field.nrrd"},
        {"-refine_max_iterations", "-1", "0", "field.nrrd"},
        {"-refine_max_inserted_per_iteration", "4x", "0", "field.nrrd"},
        {"-out_delv", "+-1 0 0", "1 1 1", "0", "field.nrrd"},
    };

    for (const auto &failure : failures) {
        DYNAMIC_SECTION(failure.front()) { CHECK_FALSE(parse_error(failure).empty()); }
    }
}

TEST_CASE("value-taking options report option-specific missing arguments", "[unit][cli]") {
    const std::vector<std::string> value_options = {
        "-o",
        "-sep_dist",
        "-sep_split",
        "-max_sep",
        "-site_subdiv",
        "-max_sep_region",
        "-supersample",
        "-dump_site_selection",
        "-dump_facet_example",
        "-dump_multicycle",
        "-dump_multicycle_vertex",
        "-dump_isovertex_map",
        "-min_angle",
        "-max_angle",
        "-refine_max_iterations",
        "-refine_max_inserted_per_iteration",
        "-dihedral_angle_threshold",
    };

    for (const std::string &option : value_options) {
        DYNAMIC_SECTION(option) {
            const std::string error = parse_error({option});
            CHECK(error.find(option) != std::string::npos);
        }
    }

    for (const std::string path_option : {
             "-o",
             "-dump_site_selection",
             "-dump_facet_example",
             "-dump_multicycle",
             "-dump_isovertex_map",
         }) {
        DYNAMIC_SECTION(path_option << " empty") {
            const std::string error = parse_error({path_option, "", "0", "field.nrrd"});
            CHECK(error.find(path_option) != std::string::npos);
            CHECK(error.find("non-empty") != std::string::npos);
        }
    }
}

TEST_CASE("Delaunay output bounds accept negatives and reject malformed boxes", "[unit][cli]") {
    SECTION("negative quoted coordinate triples") {
        const auto result = parse_success({"-out_delv", "-3 -2 -1", "0 1 2"});
        CHECK(result.config.write_delaunay);
        CHECK(result.config.write_delaunay_with_bounds);
        CHECK(result.config.delaunay_bounds.minimum[0] == -3.0);
        CHECK(result.config.delaunay_bounds.maximum[2] == 2.0);
    }

    SECTION("reversed bounds") {
        const std::string error = parse_error({"-out_delv", "0 0 0", "-1 1 1", "0", "field.nrrd"});
        CHECK(error.find("min <= max") != std::string::npos);
    }

    SECTION("malformed minimum triple") {
        const std::string error = parse_error({"-out_delv", "0 0", "1 1 1", "0", "field.nrrd"});
        CHECK(error.find("-out_delv") != std::string::npos);
        CHECK(error.find("exactly 3") != std::string::npos);
    }

    SECTION("missing maximum triple") {
        const std::string error = parse_error({"-out_delv", "0 0 0"});
        CHECK(error.find("both minimum and maximum") != std::string::npos);
    }

    SECTION("malformed maximum triple") {
        const std::string error =
            parse_error({"-out_delv", "0 0 0", "1 1 nope", "0", "field.nrrd"});
        CHECK(error.find("maximum bounds") != std::string::npos);
    }
}

TEST_CASE("documented option conflicts are rejected", "[unit][cli]") {
    CHECK(parse_error({"-max_sep", "1", "-sep_dist", "2", "0", "field.nrrd"})
              .find("cannot be combined") != std::string::npos);
    CHECK(parse_error({"-max_sep_region", "0 0 0 1 1 1 0.5", "0", "field.nrrd"})
              .find("requires -max_sep") != std::string::npos);
    CHECK(parse_error({"-pair_decider", "-no_modcyc", "0", "field.nrrd"})
              .find("cannot be combined") != std::string::npos);
    CHECK(parse_error({"-max_sep", "1", "-max_sep_region", "2 0 0 1 1 1 0.5", "0", "field.nrrd"})
              .find("min <= max") != std::string::npos);
}

TEST_CASE("default output filenames exactly preserve legacy construction", "[unit][cli]") {
    CHECK(parse_success({}, "0", "/tmp/field.nrrd").config.output_path == "field.off");

    const auto detailed = parse_success(
        {
            "-ply",
            "-single_isov",
            "-supersample",
            "2",
            "-sep_dist",
            "2",
            "-sep_split",
            "1",
            "-no_modcyc",
            "-min_angle",
            "20",
            "-max_angle",
            "120",
        },
        "0", "/tmp/field.nrrd");
    CHECK(detailed.config.output_path ==
          "field_single-isov_sup2_sep-isov-D2-S1_no-mod-cyc_refine-min20-max120.ply");

    const auto maximal =
        parse_success({"-max_sep", "1.5", "-site_subdiv", "2"}, "0", "/tmp/field.nrrd");
    CHECK(maximal.config.output_path == "field_max-sep1.5-sub2.off");
}

TEST_CASE("explicit format remains authoritative and extension mismatches warn", "[unit][cli]") {
    auto parsed = vdc::cli::parse_command_line({"-ply", "-o", "mesh.off", "0", "field.nrrd"});
    REQUIRE(parsed);
    CHECK(parsed.value().config.output_format == MeshFormat::Ply);
    REQUIRE(parsed.value().diagnostics.size() == 1U);
    CHECK(parsed.value().diagnostics.front().severity == vdc::DiagnosticSeverity::Warning);
    CHECK(parsed.value().diagnostics.front().code == "cli.output_extension_mismatch");

    auto matching = vdc::cli::parse_command_line({"-ply", "-o", "mesh.PLY", "0", "field.nrrd"});
    REQUIRE(matching);
    CHECK(matching.value().diagnostics.empty());
}

TEST_CASE("help text is deterministic and reports strict move-cap as the default", "[unit][cli]") {
    const std::string first = vdc::cli::help_text();
    CHECK(first == vdc::cli::help_text());
    // Hash updated for the additive -stats_json option (IC-012).
    CHECK(fnv1a(first) == 7492260642092754520ULL);
    CHECK(first.find("-stats_json") != std::string::npos);
    CHECK(first.find("-move_cap_strict, -move_cap") != std::string::npos);
    CHECK(first.find("Enable strict tetrahedron-preservation gating") != std::string::npos);
    CHECK(first.find("-move_cap_relax") != std::string::npos);
    CHECK(first.find("relaxed gating: allow any opposite face t' (default)") == std::string::npos);
    CHECK(first.find("-help, -h, --help") != std::string::npos);
    CHECK(first.find("Use -- to end option parsing") != std::string::npos);
}

TEST_CASE("CLI conversion returns only reusable extraction options", "[unit][cli]") {
    const auto result = parse_success(
        {"-ply", "-terse", "-timing_stats", "-debug", "-max_sep", "1.25", "-foldover"}, "-2.5");
    const vdc::ExtractionOptions options = vdc::cli::extraction_options(result.config);

    CHECK(options.isovalue == -2.5);
    CHECK(options.site_selection.maximal_separation_distance == 1.25);
    CHECK(options.cycles.foldover_resolution_enabled);
}
