#include "cgal_mesher.h"

#include "vdc/diagnostics.h"
#include "vdc/error.h"
#include "vdc/mesh_io.h"
#include "vdc/nrrd_reader.h"

#include <charconv>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace vdc::experimental {
namespace {

struct CommandLine {
    CgalMeshingOptions meshing;
    std::filesystem::path input_path;
    std::filesystem::path output_path{"cgal_output.off"};
    bool show_help = false;
};

void print_help(std::ostream &output) {
    output << "CGAL Mesh_3 comparison tool for VDC-del\n\n"
           << "Usage: vdc-cgal-mesher [OPTIONS] <isovalue> <input.nrrd>\n\n"
           << "Options:\n"
           << "  -o <path>                 Output OFF file (default: cgal_output.off)\n"
           << "  --facet-angle <degrees>   Minimum facet angle in (0, 30] (default: 20)\n"
           << "  --facet-size <value>      Maximum surface Delaunay-ball radius (default: 0.6)\n"
           << "  --facet-distance <value>  Maximum surface approximation error (default: 0.6)\n"
           << "  -h, -help, --help         Show this help text\n\n"
           << "Legacy aliases -facet_angle, -facet_size, -facet_distance, and\n"
           << "-surface_only are accepted. The tool always generates only the surface.\n";
}

[[nodiscard]] Error invalid_argument_error(std::string message) {
    return Error{ErrorCode::InvalidArgument, std::move(message), {}};
}

[[nodiscard]] bool parse_finite_double(std::string_view token, double &value) noexcept {
    if (token.empty()) {
        return false;
    }
    if (token.front() == '+') {
        token.remove_prefix(1);
        if (token.empty() || token.front() == '+' || token.front() == '-') {
            return false;
        }
    }
    const char *const begin = token.data();
    const char *const end = begin + token.size();
    const std::from_chars_result parsed =
        std::from_chars(begin, end, value, std::chars_format::general);
    return parsed.ec == std::errc{} && parsed.ptr == end && std::isfinite(value);
}

[[nodiscard]] Result<double> required_number(const std::vector<std::string> &arguments,
                                             std::size_t &index, const std::string &option) {
    if (index + 1 >= arguments.size()) {
        return invalid_argument_error("Option " + option + " requires a finite numeric value");
    }
    ++index;
    double value = 0.0;
    if (!parse_finite_double(arguments[index], value)) {
        return invalid_argument_error("Invalid numeric value for " + option + ": '" +
                                      arguments[index] + "'");
    }
    return value;
}

[[nodiscard]] Result<CommandLine> parse_command_line(const std::vector<std::string> &arguments) {
    CommandLine command;
    std::vector<std::string> positional;
    bool options_ended = false;

    for (std::size_t index = 0; index < arguments.size(); ++index) {
        const std::string &argument = arguments[index];
        if (!options_ended && argument == "--") {
            options_ended = true;
        } else if (!options_ended &&
                   (argument == "-h" || argument == "-help" || argument == "--help")) {
            command.show_help = true;
        } else if (!options_ended && argument == "-o") {
            if (index + 1 >= arguments.size() || arguments[index + 1].empty()) {
                return invalid_argument_error("Option -o requires a non-empty output path");
            }
            command.output_path = arguments[++index];
        } else if (!options_ended && (argument == "--facet-angle" || argument == "-facet_angle")) {
            Result<double> value = required_number(arguments, index, argument);
            if (!value) {
                return value.error();
            }
            command.meshing.facet_angle_degrees = value.value();
        } else if (!options_ended && (argument == "--facet-size" || argument == "-facet_size")) {
            Result<double> value = required_number(arguments, index, argument);
            if (!value) {
                return value.error();
            }
            command.meshing.facet_size = value.value();
        } else if (!options_ended &&
                   (argument == "--facet-distance" || argument == "-facet_distance")) {
            Result<double> value = required_number(arguments, index, argument);
            if (!value) {
                return value.error();
            }
            command.meshing.facet_distance = value.value();
        } else if (!options_ended &&
                   (argument == "-surface_only" || argument == "--surface-only")) {
            // Surface-only generation is the sole supported mode. The legacy
            // switch remains accepted so the prototype's useful invocation
            // form continues to work.
        } else if (!options_ended && !argument.empty() && argument.front() == '-') {
            double negative_number = 0.0;
            if (positional.empty() && parse_finite_double(argument, negative_number)) {
                positional.push_back(argument);
            } else {
                return invalid_argument_error("Unknown option: '" + argument + "'");
            }
        } else {
            positional.push_back(argument);
        }
    }

    if (command.show_help) {
        return command;
    }
    if (positional.size() != 2) {
        return invalid_argument_error(
            "Expected exactly two positional arguments: <isovalue> <input.nrrd>");
    }
    if (!parse_finite_double(positional[0], command.meshing.isovalue)) {
        return invalid_argument_error("Invalid isovalue: '" + positional[0] + "'");
    }
    command.input_path = positional[1];
    return command;
}

void render_error(std::ostream &output, const Error &error) {
    output << "Error: " << error.message << '\n';
    for (const std::string &item : error.context) {
        output << "  " << item << '\n';
    }
}

int run(const std::vector<std::string> &arguments) {
    Result<CommandLine> parsed = parse_command_line(arguments);
    if (!parsed) {
        render_error(std::cerr, parsed.error());
        std::cerr << '\n';
        print_help(std::cerr);
        return 1;
    }
    if (parsed.value().show_help) {
        print_help(std::cout);
        return 0;
    }

    DiagnosticCollector diagnostics;
    Result<ScalarGrid> loaded = read_nrrd(parsed.value().input_path, &diagnostics);
    render_diagnostics(std::cerr, diagnostics.diagnostics());
    if (!loaded) {
        render_error(std::cerr, loaded.error());
        return 1;
    }

    Result<Mesh> generated = generate_cgal_surface_mesh(loaded.value(), parsed.value().meshing);
    if (!generated) {
        render_error(std::cerr, generated.error());
        return 1;
    }

    Result<void> written = write_off(parsed.value().output_path, generated.value());
    if (!written) {
        render_error(std::cerr, written.error());
        return 1;
    }

    std::cout << "Generated " << generated.value().vertices.size() << " vertices and "
              << generated.value().triangles.size() << " triangles in "
              << parsed.value().output_path.string() << '\n';
    return 0;
}

} // namespace
} // namespace vdc::experimental

int main(int argc, char *argv[]) {
    std::vector<std::string> arguments;
    arguments.reserve(argc > 1 ? static_cast<std::size_t>(argc - 1) : 0);
    for (int index = 1; index < argc; ++index) {
        arguments.emplace_back(argv[index]);
    }
    return vdc::experimental::run(arguments);
}
