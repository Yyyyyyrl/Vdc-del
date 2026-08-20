#include "cli/command_line.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <locale>
#include <sstream>
#include <string_view>
#include <utility>

namespace vdc::cli {
namespace {

struct ParseState {
    bool legacy_separation_requested = false;
};

using OptionHandler = std::function<Result<std::size_t>(
    const std::vector<std::string> &, std::size_t, CliConfig &, ParseState &, const OptionSpec &)>;

struct RegisteredOption {
    OptionSpec spec;
    OptionHandler handler;
};

[[nodiscard]] Error invalid_argument(std::string message) {
    return Error{ErrorCode::InvalidArgument, std::move(message), {}};
}

[[nodiscard]] std::string quote_token(const std::string &value) { return "'" + value + "'"; }

[[nodiscard]] bool has_ascii_space(const std::string &value) {
    return std::any_of(value.begin(), value.end(), [](const unsigned char character) {
        return character == ' ' || character == '\t' || character == '\n' || character == '\r' ||
               character == '\f' || character == '\v';
    });
}

[[nodiscard]] bool is_ascii_space(const char character) noexcept {
    return character == ' ' || character == '\t' || character == '\n' || character == '\r' ||
           character == '\f' || character == '\v';
}

[[nodiscard]] bool parse_finite_double(std::string_view token, double &value) noexcept {
    if (token.empty()) {
        return false;
    }

    bool negate_hex_value = false;
    if (token.front() == '+') {
        token.remove_prefix(1U);
        if (token.empty() || token.front() == '+' || token.front() == '-') {
            return false;
        }
    }

    std::chars_format format = std::chars_format::general;
    if (token.size() >= 2U && token[0] == '0' && (token[1] == 'x' || token[1] == 'X')) {
        token.remove_prefix(2U);
        format = std::chars_format::hex;
    } else if (token.size() >= 3U && token[0] == '-' && token[1] == '0' &&
               (token[2] == 'x' || token[2] == 'X')) {
        token.remove_prefix(3U);
        negate_hex_value = true;
        format = std::chars_format::hex;
    }
    if (token.empty()) {
        return false;
    }

    const char *const begin = token.data();
    const char *const end = begin + token.size();
    const std::from_chars_result parsed = std::from_chars(begin, end, value, format);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        return false;
    }
    if (negate_hex_value) {
        value = -value;
    }
    return std::isfinite(value);
}

[[nodiscard]] Result<double> parse_double(const std::string &token,
                                          const std::string &description) {
    if (token.empty() || has_ascii_space(token)) {
        return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                "; expected a finite number.");
    }

    double value = 0.0;
    if (!parse_finite_double(token, value)) {
        return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                "; expected a finite number.");
    }
    return value;
}

[[nodiscard]] Result<int> parse_integer(const std::string &token, const std::string &description) {
    if (token.empty() || has_ascii_space(token)) {
        return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                "; expected an integer.");
    }

    std::string_view view(token);
    if (view.front() == '+') {
        view.remove_prefix(1U);
        if (view.empty() || view.front() == '+' || view.front() == '-') {
            return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                    "; expected an integer.");
        }
    }

    int value = 0;
    const char *const begin = view.data();
    const char *const end = begin + view.size();
    const std::from_chars_result parsed = std::from_chars(begin, end, value, 10);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                "; expected an integer.");
    }
    return value;
}

template <std::size_t Count>
[[nodiscard]] Result<std::array<double, Count>> parse_number_list(const std::string &token,
                                                                  const std::string &description) {
    std::array<double, Count> values{};
    std::size_t position = 0;
    for (double &value : values) {
        while (position < token.size() && is_ascii_space(token[position])) {
            ++position;
        }
        const std::size_t start = position;
        while (position < token.size() && !is_ascii_space(token[position])) {
            ++position;
        }
        if (start == position ||
            !parse_finite_double(std::string_view(token).substr(start, position - start), value)) {
            return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                    "; expected exactly " + std::to_string(Count) +
                                    " finite numbers.");
        }
    }

    while (position < token.size() && is_ascii_space(token[position])) {
        ++position;
    }
    if (position != token.size()) {
        return invalid_argument("Invalid " + description + ": " + quote_token(token) +
                                "; expected exactly " + std::to_string(Count) + " finite numbers.");
    }
    return values;
}

[[nodiscard]] Result<std::string> required_value(const std::vector<std::string> &arguments,
                                                 const std::size_t option_index,
                                                 const OptionSpec &spec) {
    if (option_index + 1U >= arguments.size()) {
        return invalid_argument("Option " + spec.canonical_spelling + " requires an argument " +
                                spec.value_syntax + ".");
    }
    return arguments[option_index + 1U];
}

[[nodiscard]] OptionSpec make_spec(std::string spelling, std::vector<std::string> aliases,
                                   const std::size_t value_count, std::string value_syntax,
                                   std::string default_value, std::string validation,
                                   std::vector<std::string> conflicts, std::string help,
                                   const OptionCategory category) {
    return OptionSpec{
        std::move(spelling),     std::move(aliases),       value_count,
        std::move(value_syntax), std::move(default_value), std::move(validation),
        std::move(conflicts),    std::move(help),          category,
    };
}

[[nodiscard]] OptionHandler boolean_handler(std::function<void(CliConfig &, ParseState &)> apply) {
    return [apply = std::move(apply)](const std::vector<std::string> &, const std::size_t,
                                      CliConfig &config, ParseState &state,
                                      const OptionSpec &) -> Result<std::size_t> {
        apply(config, state);
        return std::size_t{0};
    };
}

[[nodiscard]] OptionHandler string_handler(std::string CliConfig::*member) {
    return [member](const std::vector<std::string> &arguments, const std::size_t option_index,
                    CliConfig &config, ParseState &,
                    const OptionSpec &spec) -> Result<std::size_t> {
        auto value = required_value(arguments, option_index, spec);
        if (!value) {
            return value.error();
        }
        if (value.value().empty()) {
            return invalid_argument("Option " + spec.canonical_spelling +
                                    " requires a non-empty argument " + spec.value_syntax + ".");
        }
        config.*member = std::move(value).value();
        return std::size_t{1};
    };
}

[[nodiscard]] const std::vector<RegisteredOption> &registered_options() {
    static const std::vector<RegisteredOption> options = {
        {make_spec("-o", {}, 1, "{output_filename}", "derived from the input filename",
                   "non-empty path", {}, "Specify the output filename.", OptionCategory::Output),
         string_handler(&CliConfig::output_path)},
        {make_spec("-off", {}, 0, "", "selected", "", {"-ply"},
                   "Write the surface mesh in OFF format; the last format option wins.",
                   OptionCategory::Output),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.output_format = MeshFormat::Off;
             config.output_format_was_explicit = true;
         })},
        {make_spec("-ply", {}, 0, "", "not selected", "", {"-off"},
                   "Write the surface mesh in PLY format; the last format option wins.",
                   OptionCategory::Output),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.output_format = MeshFormat::Ply;
             config.output_format_was_explicit = true;
         })},
        {make_spec("-out_delv", {}, 0, "[\"xmin ymin zmin\" \"xmax ymax zmax\"]", "disabled",
                   "optional bounds contain two triples with min <= max", {},
                   "Write the Delaunay triangulation, optionally cropped in physical/output space.",
                   OptionCategory::Output),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             config.write_delaunay = true;
             if (option_index + 1U >= arguments.size()) {
                 return std::size_t{0};
             }

             auto minimum = parse_number_list<3>(arguments[option_index + 1U],
                                                 spec.canonical_spelling + " minimum bounds");
             if (!minimum) {
                 if (has_ascii_space(arguments[option_index + 1U])) {
                     return minimum.error();
                 }
                 return std::size_t{0};
             }
             if (option_index + 2U >= arguments.size()) {
                 return invalid_argument("Option -out_delv bounding box requires both minimum and "
                                         "maximum coordinate triples.");
             }
             auto maximum = parse_number_list<3>(arguments[option_index + 2U],
                                                 spec.canonical_spelling + " maximum bounds");
             if (!maximum) {
                 return maximum.error();
             }
             for (std::size_t axis = 0; axis < 3U; ++axis) {
                 if (minimum.value()[axis] > maximum.value()[axis]) {
                     return invalid_argument(
                         "Option -out_delv bounding box must satisfy min <= max on every axis.");
                 }
             }
             config.write_delaunay_with_bounds = true;
             config.delaunay_bounds = BoundingBox{minimum.value(), maximum.value()};
             return std::size_t{2};
         }},

        {make_spec("-sep_dist", {}, 1, "{D}", "1", "integer > 0", {"-max_sep"},
                   "Set the legacy separation clearance in refined subcubes.",
                   OptionCategory::SiteSelection),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &state, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -sep_dist");
             if (!value || value.value() <= 0) {
                 return invalid_argument("Invalid value for -sep_dist: " +
                                         quote_token(token.value()) + "; expected an integer > 0.");
             }
             config.extraction.site_selection.legacy_separation_distance = value.value();
             state.legacy_separation_requested = true;
             return std::size_t{1};
         }},
        {make_spec("-sep_split", {}, 1, "{K}", "0", "integer >= 0", {"-max_sep"},
                   "Set the number of legacy refined-subgrid splits per cube axis.",
                   OptionCategory::SiteSelection),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &state, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -sep_split");
             if (!value || value.value() < 0) {
                 return invalid_argument(
                     "Invalid value for -sep_split: " + quote_token(token.value()) +
                     "; expected an integer >= 0.");
             }
             config.extraction.site_selection.legacy_separation_splits = value.value();
             state.legacy_separation_requested = true;
             return std::size_t{1};
         }},
        {make_spec("-max_sep", {}, 1, "{D}", "disabled", "finite number > 0",
                   {"-sep_dist", "-sep_split"},
                   "Select a maximal set of surface/grid-edge sites separated by D physical units.",
                   OptionCategory::SiteSelection),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_double(token.value(), "value for -max_sep");
             if (!value || !(value.value() > 0.0)) {
                 return invalid_argument(
                     "Invalid value for -max_sep: " + quote_token(token.value()) +
                     "; expected a finite number > 0.");
             }
             config.extraction.site_selection.maximal_separation_enabled = true;
             config.extraction.site_selection.maximal_separation_distance = value.value();
             return std::size_t{1};
         }},
        {make_spec(
             "-site_subdiv", {}, 1, "{n}", "0", "integer >= 0", {},
             "Virtually split each cube n times per axis for maximal-separation site selection.",
             OptionCategory::SiteSelection),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -site_subdiv");
             if (!value || value.value() < 0) {
                 return invalid_argument(
                     "Invalid value for -site_subdiv: " + quote_token(token.value()) +
                     "; expected an integer >= 0.");
             }
             config.extraction.site_selection.subdivision = value.value();
             return std::size_t{1};
         }},
        {make_spec("-max_sep_region", {}, 1, "\"x0 y0 z0 x1 y1 z1 D\"", "none",
                   "seven finite numbers, min <= max, D > 0", {},
                   "Override maximal separation inside a repeatable physical-coordinate box; last "
                   "match wins.",
                   OptionCategory::SiteSelection),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto values = parse_number_list<7>(token.value(), "value for -max_sep_region");
             if (!values) {
                 return values.error();
             }
             const auto &value = values.value();
             if (!(value[6] > 0.0) || value[0] > value[3] || value[1] > value[4] ||
                 value[2] > value[5]) {
                 return invalid_argument(
                     "Invalid value for -max_sep_region: box must satisfy min <= max and D > 0.");
             }
             config.extraction.site_selection.regions.push_back(SeparationRegion{
                 {value[0], value[1], value[2]},
                 {value[3], value[4], value[5]},
                 value[6],
             });
             return std::size_t{1};
         }},

        {make_spec("-supersample", {}, 1, "{factor}", "1 (disabled)", "integer >= 1", {},
                   "Supersample the input grid by the given factor.", OptionCategory::Extraction),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -supersample");
             if (!value || value.value() < 1) {
                 return invalid_argument(
                     "Invalid value for -supersample: " + quote_token(token.value()) +
                     "; expected an integer >= 1.");
             }
             config.supersampling_was_requested = true;
             config.extraction.supersample_factor = value.value();
             return std::size_t{1};
         }},
        {make_spec("-multi_isov", {}, 0, "", "selected", "", {"-single_isov"},
                   "Use multiple isovertices per Delaunay site; the last mode option wins.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.site_selection.multiple_isovertices = true;
         })},
        {make_spec("-single_isov", {}, 0, "", "not selected", "", {"-multi_isov"},
                   "Use one isovertex per Delaunay site; the last mode option wins.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.site_selection.multiple_isovertices = false;
         })},
        {make_spec("-position_delv_on_grid_center", {}, 0, "", "disabled", "", {},
                   "Place Delaunay sites at grid-cube centers instead of isosurface samples.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.site_selection.placement = SitePlacement::GridCubeCenter;
         })},
        {make_spec("-foldover", {}, 0, "", "disabled", "", {},
                   "Enable deterministic within-cycle fan-foldover resolution.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.foldover_resolution_enabled = true;
         })},
        {make_spec("-use_sep_dir", {}, 0, "", "disabled", "", {},
                   "Use separation-direction resolution instead of reflection candidates.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.separation_direction_enabled = true;
         })},
        {make_spec(
             "-move_cap_strict", {"-move_cap"}, 0, "", "selected", "",
             {"-move_cap_relax", "-no_move_cap"},
             "Enable strict tetrahedron-preservation gating for move-cap and orientation checks.",
             OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.move_cap_enabled = true;
             config.extraction.cycles.strict_move_cap = true;
         })},
        {make_spec("-move_cap_relax", {}, 0, "", "not selected", "",
                   {"-move_cap_strict", "-no_move_cap"}, "Enable relaxed move-cap gating.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.move_cap_enabled = true;
             config.extraction.cycles.strict_move_cap = false;
         })},
        {make_spec("-no_move_cap", {}, 0, "", "not selected", "",
                   {"-move_cap_strict", "-move_cap_relax"}, "Disable the deterministic move cap.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.move_cap_enabled = false;
         })},
        {make_spec("-no_modcyc", {}, 0, "", "not selected", "", {"-pair_decider"},
                   "Disable the modify-cycles repair pass.", OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.repair_enabled = false;
         })},
        {make_spec("-pair_decider", {}, 0, "", "disabled", "", {"-no_modcyc"},
                   "Choose ambiguous-edge pairings from the scalar at the dual-polygon centroid.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.pairing_decider_enabled = true;
         })},
        {make_spec("-no_dihedral_flip", {}, 0, "", "not selected", "", {},
                   "Disable cell-sign flips for small dihedral angles.",
                   OptionCategory::Extraction),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.dihedral.flip_small_dihedral_cells = false;
         })},
        {make_spec("-dihedral_angle_threshold", {}, 1, "{degrees}", "5",
                   "finite number in [0, 180]", {},
                   "Set the small-dihedral cell-sign-flip threshold in degrees.",
                   OptionCategory::Extraction),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_double(token.value(), "value for -dihedral_angle_threshold");
             if (!value || value.value() < 0.0 || value.value() > 180.0) {
                 return invalid_argument(
                     "Invalid value for -dihedral_angle_threshold: " + quote_token(token.value()) +
                     "; expected a finite number in [0, 180].");
             }
             config.extraction.dihedral.angle_threshold_degrees = value.value();
             return std::size_t{1};
         }},

        {make_spec("-refine_small_angles", {}, 0, "", "disabled", "", {},
                   "Enable facet-centric surface refinement for small angles.",
                   OptionCategory::Refinement),
         boolean_handler(
             [](CliConfig &config, ParseState &) { config.extraction.refinement.enabled = true; })},
        {make_spec("-min_angle", {}, 1, "{degrees}", "20", "finite number in (0, 180)", {},
                   "Enable refinement below this surface-triangle angle.",
                   OptionCategory::Refinement),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_double(token.value(), "value for -min_angle");
             if (!value || !(value.value() > 0.0) || !(value.value() < 180.0)) {
                 return invalid_argument(
                     "Invalid value for -min_angle: " + quote_token(token.value()) +
                     "; expected a finite number in (0, 180).");
             }
             auto &refinement = config.extraction.refinement;
             refinement.minimum_surface_angle_degrees = value.value();
             refinement.minimum_angle_enabled = true;
             refinement.enabled = true;
             return std::size_t{1};
         }},
        {make_spec("-max_angle", {}, 1, "{degrees}", "disabled", "finite number in (0, 180)", {},
                   "Enable refinement above this surface-triangle angle.",
                   OptionCategory::Refinement),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_double(token.value(), "value for -max_angle");
             if (!value || !(value.value() > 0.0) || !(value.value() < 180.0)) {
                 return invalid_argument(
                     "Invalid value for -max_angle: " + quote_token(token.value()) +
                     "; expected a finite number in (0, 180).");
             }
             auto &refinement = config.extraction.refinement;
             refinement.maximum_surface_angle_degrees = value.value();
             refinement.maximum_angle_enabled = true;
             refinement.enabled = true;
             return std::size_t{1};
         }},
        {make_spec("-refine_max_iterations", {}, 1, "{n}", "10", "integer >= 0", {},
                   "Set the maximum number of refinement passes.", OptionCategory::Refinement),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -refine_max_iterations");
             if (!value || value.value() < 0) {
                 return invalid_argument(
                     "Invalid value for -refine_max_iterations: " + quote_token(token.value()) +
                     "; expected an integer >= 0.");
             }
             config.extraction.refinement.maximum_iterations =
                 static_cast<std::size_t>(value.value());
             config.extraction.refinement.enabled = true;
             return std::size_t{1};
         }},
        {make_spec("-refine_max_inserted_per_iteration", {}, 1, "{n}", "500", "integer >= 0", {},
                   "Set the maximum sites inserted during one refinement pass.",
                   OptionCategory::Refinement),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value =
                 parse_integer(token.value(), "value for -refine_max_inserted_per_iteration");
             if (!value || value.value() < 0) {
                 return invalid_argument("Invalid value for -refine_max_inserted_per_iteration: " +
                                         quote_token(token.value()) +
                                         "; expected an integer >= 0.");
             }
             config.extraction.refinement.maximum_insertions_per_iteration =
                 static_cast<std::size_t>(value.value());
             config.extraction.refinement.enabled = true;
             return std::size_t{1};
         }},

        {make_spec("-terse", {}, 0, "", "disabled", "", {},
                   "Print only mesh counts and the output filename.", OptionCategory::Diagnostics),
         boolean_handler([](CliConfig &config, ParseState &) { config.terse = true; })},
        {make_spec("-timing_stats", {}, 0, "", "disabled", "", {},
                   "Print run-owned timing statistics after extraction.",
                   OptionCategory::Diagnostics),
         boolean_handler([](CliConfig &config, ParseState &) { config.timing_statistics = true; })},

        {make_spec("-debug", {}, 0, "", "disabled", "", {},
                   "Enable debug logging and trace events.", OptionCategory::Debugging),
         boolean_handler([](CliConfig &config, ParseState &) { config.debug = true; })},
        {make_spec("-position_multi_isov_on_delv", {}, 0, "", "disabled", "", {},
                   "Place all multi-cycle isovertices at their Delaunay site.",
                   OptionCategory::Debugging),
         boolean_handler([](CliConfig &config, ParseState &) {
             config.extraction.cycles.position_multiple_isovertices_on_site = true;
         })},
        {make_spec("-multi_isov_trace", {}, 0, "", "disabled", "", {},
                   "Dump multi-cycle isovertex resolution trace files.", OptionCategory::Debugging),
         boolean_handler(
             [](CliConfig &config, ParseState &) { config.multi_isovertex_trace = true; })},
        {make_spec("-dump_site_selection", {}, 1, "{json}", "disabled", "non-empty path", {},
                   "Dump active-cube site-selection data as JSON.", OptionCategory::Debugging),
         string_handler(&CliConfig::dump_site_selection_json)},
        {make_spec("-dump_facet_example", {}, 1, "{json}", "disabled", "non-empty path", {},
                   "Dump one isosurface-facet example as JSON.", OptionCategory::Debugging),
         string_handler(&CliConfig::dump_facet_example_json)},
        {make_spec("-dump_multicycle", {}, 1, "{json}", "disabled", "non-empty path", {},
                   "Dump one multi-cycle Delaunay-site example as JSON.",
                   OptionCategory::Debugging),
         string_handler(&CliConfig::dump_multicycle_json)},
        {make_spec("-dump_multicycle_vertex", {}, 1, "{index}", "automatic", "integer >= 0", {},
                   "Choose a Delaunay vertex index for -dump_multicycle.",
                   OptionCategory::Debugging),
         [](const std::vector<std::string> &arguments, const std::size_t option_index,
            CliConfig &config, ParseState &, const OptionSpec &spec) -> Result<std::size_t> {
             auto token = required_value(arguments, option_index, spec);
             if (!token) {
                 return token.error();
             }
             auto value = parse_integer(token.value(), "value for -dump_multicycle_vertex");
             if (!value || value.value() < 0) {
                 return invalid_argument(
                     "Invalid value for -dump_multicycle_vertex: " + quote_token(token.value()) +
                     "; expected an integer >= 0.");
             }
             config.dump_multicycle_vertex = value.value();
             return std::size_t{1};
         }},
        {make_spec("-dump_isovertex_map", {}, 1, "{txt}", "disabled", "non-empty path", {},
                   "Dump the isovertex-to-site/cycle/position map as text.",
                   OptionCategory::Debugging),
         string_handler(&CliConfig::dump_isovertex_map)},

        {make_spec("-stats_json", {}, 1, "{json}", "disabled", "non-empty path", {},
                   "Write pipeline counters and phase timings as JSON to {json}.",
                   OptionCategory::Diagnostics),
         string_handler(&CliConfig::stats_json_path)},

        {make_spec("-help", {"-h", "--help"}, 0, "", "", "", {},
                   "Print this help message and exit successfully.", OptionCategory::General),
         boolean_handler([](CliConfig &, ParseState &) {})},
    };
    return options;
}

[[nodiscard]] const RegisteredOption *find_option(const std::string_view spelling) {
    const auto &options = registered_options();
    const auto found =
        std::find_if(options.begin(), options.end(), [spelling](const RegisteredOption &option) {
            if (option.spec.canonical_spelling == spelling) {
                return true;
            }
            return std::find(option.spec.aliases.begin(), option.spec.aliases.end(), spelling) !=
                   option.spec.aliases.end();
        });
    return found == options.end() ? nullptr : &*found;
}

[[nodiscard]] bool is_help_spelling(const std::string_view spelling) {
    return spelling == "-help" || spelling == "-h" || spelling == "--help";
}

[[nodiscard]] Result<void> validate_config(const CliConfig &config, const ParseState &state) {
    const auto &selection = config.extraction.site_selection;
    if (selection.maximal_separation_enabled && state.legacy_separation_requested) {
        return invalid_argument("Options -max_sep and -sep_dist/-sep_split cannot be combined.");
    }
    if (!selection.maximal_separation_enabled && !selection.regions.empty()) {
        return invalid_argument("Option -max_sep_region requires -max_sep.");
    }
    if (config.extraction.cycles.pairing_decider_enabled &&
        !config.extraction.cycles.repair_enabled) {
        return invalid_argument("Options -pair_decider and -no_modcyc cannot be combined.");
    }
    return Result<void>{};
}

[[nodiscard]] std::string lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](const unsigned char character) {
        if (character >= 'A' && character <= 'Z') {
            return static_cast<char>(character - 'A' + 'a');
        }
        return static_cast<char>(character);
    });
    return value;
}

[[nodiscard]] Diagnostic extension_warning(const CliConfig &config) {
    const std::string extension =
        lowercase(std::filesystem::path(config.output_path).extension().string());
    const std::string selected = std::string(".") + format_name(config.output_format);
    return Diagnostic{
        DiagnosticSeverity::Warning,
        "cli.output_extension_mismatch",
        "Output filename extension '" + extension + "' does not match selected " +
            std::string(format_name(config.output_format)) + " format; writing " +
            std::string(format_name(config.output_format)) + " data.",
        {"output_path=" + config.output_path, "selected_extension=" + selected},
    };
}

[[nodiscard]] const char *category_heading(const OptionCategory category) noexcept {
    switch (category) {
    case OptionCategory::Output:
        return "OUTPUT OPTIONS";
    case OptionCategory::SiteSelection:
        return "SITE-SELECTION OPTIONS";
    case OptionCategory::Extraction:
        return "EXTRACTION OPTIONS";
    case OptionCategory::Refinement:
        return "REFINEMENT OPTIONS";
    case OptionCategory::Diagnostics:
        return "REPORTING OPTIONS";
    case OptionCategory::Debugging:
        return "DEBUGGING OPTIONS";
    case OptionCategory::General:
        return "GENERAL OPTIONS";
    }
    return "OPTIONS";
}

} // namespace

const std::vector<OptionSpec> &option_registry() {
    static const std::vector<OptionSpec> specifications = [] {
        std::vector<OptionSpec> result;
        result.reserve(registered_options().size());
        for (const RegisteredOption &option : registered_options()) {
            result.push_back(option.spec);
        }
        return result;
    }();
    return specifications;
}

Result<CommandLineResult> parse_command_line(const std::vector<std::string> &arguments) {
    for (const std::string &argument : arguments) {
        if (argument == "--") {
            break;
        }
        if (is_help_spelling(argument)) {
            CommandLineResult result;
            result.action = CommandLineAction::ShowHelp;
            return result;
        }
    }
    CliConfig config;
    ParseState state;
    std::size_t index = 0;
    while (index < arguments.size()) {
        const std::string &argument = arguments[index];
        if (argument == "--") {
            ++index;
            break;
        }
        if (argument.empty() || argument.front() != '-') {
            break;
        }
        if (parse_double(argument, "isovalue")) {
            break;
        }

        const RegisteredOption *option = find_option(argument);
        if (option == nullptr) {
            return invalid_argument("Unknown option: " + argument);
        }
        auto consumed = option->handler(arguments, index, config, state, option->spec);
        if (!consumed) {
            return consumed.error();
        }
        index += consumed.value() + 1U;
    }

    if (index + 2U > arguments.size()) {
        return invalid_argument("Missing required arguments: <isovalue> <input.nhdr|input.nrrd>.");
    }

    auto parsed_isovalue = parse_double(arguments[index], "isovalue");
    if (!parsed_isovalue) {
        return parsed_isovalue.error();
    }
    if (parsed_isovalue.value() > static_cast<double>(std::numeric_limits<float>::max()) ||
        parsed_isovalue.value() < -static_cast<double>(std::numeric_limits<float>::max())) {
        return invalid_argument("Invalid isovalue: " + quote_token(arguments[index]) +
                                "; value is outside the finite float range.");
    }
    // Preserve the historical float classification semantics even though the
    // reusable extraction options use a double-valued public field.
    config.extraction.isovalue = static_cast<double>(static_cast<float>(parsed_isovalue.value()));
    config.input_path = arguments[index + 1U];

    config.extraction.site_selection.legacy_separation_enabled =
        state.legacy_separation_requested ||
        config.extraction.site_selection.legacy_separation_distance > 1 ||
        config.extraction.site_selection.legacy_separation_splits > 0;

    auto validation = validate_config(config, state);
    if (!validation) {
        return validation.error();
    }

    if (config.output_path.empty()) {
        config.output_path = make_default_output_path(config);
    }

    CommandLineResult result;
    result.config = std::move(config);
    const std::string extension =
        lowercase(std::filesystem::path(result.config.output_path).extension().string());
    const std::string selected_extension =
        std::string(".") + format_name(result.config.output_format);
    if (!extension.empty() && extension != selected_extension) {
        result.diagnostics.push_back(extension_warning(result.config));
    }
    return result;
}

Result<CommandLineResult> parse_command_line(const int argc, const char *const argv[]) {
    std::vector<std::string> arguments;
    if (argc > 1) {
        arguments.reserve(static_cast<std::size_t>(argc - 1));
    }
    for (int index = 1; index < argc; ++index) {
        arguments.emplace_back(argv[index] == nullptr ? "" : argv[index]);
    }
    return parse_command_line(arguments);
}

std::string make_default_output_path(const CliConfig &config) {
    const std::filesystem::path input_path(config.input_path);
    std::string base_name = input_path.stem().string();
    if (base_name.empty()) {
        base_name = input_path.filename().string();
    }
    if (base_name.empty()) {
        base_name = "vdc_output";
    }

    const auto &extraction = config.extraction;
    const auto &selection = extraction.site_selection;
    std::string output = base_name;
    if (!selection.multiple_isovertices) {
        output += "_single-isov";
    }
    if (config.supersampling_was_requested) {
        output += "_sup" + std::to_string(extraction.supersample_factor);
    }
    if (selection.legacy_separation_enabled) {
        output += "_sep-isov-D" + std::to_string(selection.legacy_separation_distance) + "-S" +
                  std::to_string(selection.legacy_separation_splits);
    }
    if (selection.maximal_separation_enabled) {
        std::ostringstream label;
        label.imbue(std::locale::classic());
        label << "_max-sep" << selection.maximal_separation_distance;
        if (selection.subdivision > 0) {
            label << "-sub" << selection.subdivision;
        }
        output += label.str();
    }
    if (!extraction.cycles.repair_enabled) {
        output += "_no-mod-cyc";
    }
    if (extraction.refinement.enabled) {
        output += "_refine";
        if (extraction.refinement.minimum_angle_enabled) {
            output += "-min" + std::to_string(static_cast<int>(
                                   extraction.refinement.minimum_surface_angle_degrees));
        }
        if (extraction.refinement.maximum_angle_enabled) {
            output += "-max" + std::to_string(static_cast<int>(
                                   extraction.refinement.maximum_surface_angle_degrees));
        }
    }
    output += ".";
    output += format_name(config.output_format);
    return output;
}

ExtractionOptions extraction_options(const CliConfig &config) { return config.extraction; }

std::string usage_text() {
    return "Usage: vdc-del [OPTIONS] <isovalue> <(nhdr/nrrd) raw data file path>\n\n"
           "Options must precede the positional arguments. Use -- to end option parsing.\n"
           "Use -help, -h, or --help for detailed option descriptions.\n";
}

std::string help_text() {
    std::ostringstream output;
    output << usage_text();

    constexpr std::array<OptionCategory, 7> categories = {
        OptionCategory::Output,     OptionCategory::SiteSelection, OptionCategory::Extraction,
        OptionCategory::Refinement, OptionCategory::Diagnostics,   OptionCategory::Debugging,
        OptionCategory::General,
    };

    for (const OptionCategory category : categories) {
        output << '\n' << category_heading(category) << ":\n";
        for (const OptionSpec &option : option_registry()) {
            if (option.category != category) {
                continue;
            }
            output << "  " << option.canonical_spelling;
            for (const std::string &alias : option.aliases) {
                output << ", " << alias;
            }
            if (!option.value_syntax.empty()) {
                output << ' ' << option.value_syntax;
            }
            output << '\n' << "      " << option.help;
            if (!option.default_value.empty()) {
                output << " Default: " << option.default_value << '.';
            }
            if (!option.validation.empty()) {
                output << " Valid value: " << option.validation << '.';
            }
            if (!option.conflicts.empty()) {
                output << " Conflicts: ";
                for (std::size_t index = 0; index < option.conflicts.size(); ++index) {
                    if (index != 0U) {
                        output << ", ";
                    }
                    output << option.conflicts[index];
                }
                output << '.';
            }
            output << '\n';
        }
    }
    return output.str();
}

const char *format_name(const MeshFormat format) noexcept {
    switch (format) {
    case MeshFormat::Off:
        return "off";
    case MeshFormat::Ply:
        return "ply";
    }
    return "off";
}

} // namespace vdc::cli
