#ifndef VDC_CLI_COMMAND_LINE_H
#define VDC_CLI_COMMAND_LINE_H

#include "vdc/diagnostics.h"
#include "vdc/extraction_options.h"
#include "vdc/result.h"

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace vdc::cli {

enum class CommandLineAction {
    Run,
    ShowHelp,
};

enum class MeshFormat {
    Off,
    Ply,
};

enum class OptionCategory {
    Output,
    SiteSelection,
    Extraction,
    Refinement,
    Diagnostics,
    Debugging,
    General,
};

struct BoundingBox {
    std::array<double, 3> minimum{};
    std::array<double, 3> maximum{};
};

// Application-facing command-line configuration. It intentionally contains
// paths and presentation switches that do not belong in ExtractionOptions.
// Algorithm settings stay grouped in extraction so they cannot accidentally
// become part of a reusable extraction API's CLI contract.
struct CliConfig {
    std::string input_path;
    MeshFormat output_format = MeshFormat::Off;
    bool output_format_was_explicit = false;
    std::string output_path;

    ExtractionOptions extraction;
    bool supersampling_was_requested = false;

    bool multi_isovertex_trace = false;

    bool write_delaunay = false;
    bool write_delaunay_with_bounds = false;
    BoundingBox delaunay_bounds;

    bool terse = false;
    bool timing_statistics = false;
    bool debug = false;

    std::string dump_site_selection_json;
    std::string dump_facet_example_json;
    std::string dump_multicycle_json;
    int dump_multicycle_vertex = -1;
    std::string dump_isovertex_map;

    std::string stats_json_path;
};

struct OptionSpec {
    std::string canonical_spelling;
    std::vector<std::string> aliases;
    std::size_t value_count = 0;
    std::string value_syntax;
    std::string default_value;
    std::string validation;
    std::vector<std::string> conflicts;
    std::string help;
    OptionCategory category = OptionCategory::General;
};

struct CommandLineResult {
    CommandLineAction action = CommandLineAction::Run;
    CliConfig config;
    std::vector<Diagnostic> diagnostics;
};

[[nodiscard]] const std::vector<OptionSpec> &option_registry();

[[nodiscard]] Result<CommandLineResult>
parse_command_line(const std::vector<std::string> &arguments);

[[nodiscard]] Result<CommandLineResult> parse_command_line(int argc, const char *const argv[]);

[[nodiscard]] std::string make_default_output_path(const CliConfig &config);

[[nodiscard]] ExtractionOptions extraction_options(const CliConfig &config);

[[nodiscard]] std::string usage_text();
[[nodiscard]] std::string help_text();
[[nodiscard]] const char *format_name(MeshFormat format) noexcept;

} // namespace vdc::cli

#endif // VDC_CLI_COMMAND_LINE_H
