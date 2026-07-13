#include "core/vdc_commandline.h"
#include "core/vdc_debug.h"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <sstream>

//! Prints a brief usage message (options listed compactly).
void usage_message()
{
    std::cout << "Usage: vdc-del [OPTIONS] <isovalue> <(nhdr/nrrd) raw data file path>\n\n";
    std::cout << "OPTIONS:\n";
    std::cout << "  [-o {output_filename}] [-off] [-ply] [-sep_dist {D}] [-sep_split {K}]\n";
    std::cout << "  [-supersample {factor}] [-multi_isov] [-single_isov]\n";
    std::cout << "  [-position_delv_on_grid_center] [-foldover] [-use_sep_dir]\n";
    std::cout << "  [-move_cap_strict] [-move_cap_relax] [-no_move_cap]\n";
    std::cout << "  [-out_delv [\"xmin ymin zmin\" \"xmax ymax zmax\"]]\n";
    std::cout << "  [-refine_small_angles] [-min_angle {deg}] [-max_angle {deg}]\n";
    std::cout << "  [-refine_max_iterations {n}] [-refine_max_inserted_per_iteration {n}]\n";
    std::cout << "  [-no_dihedral_flip] [-dihedral_angle_threshold {deg}]\n";
    std::cout << "  [-terse] [-timing_stats] [-no_modcyc] [-help]\n\n";
    std::cout << "Use -help for detailed option descriptions.\n";
}

//! Prints the detailed help message for the program.
void print_help()
{
    std::cout << "Usage: vdc-del [OPTIONS] <isovalue> <(nhdr/nrrd) raw data file path>\n\n";
    std::cout << "OPTIONS:\n";
    std::cout << "  -o {output_filename}        : Specify output filename (default: derived from input filename).\n";
    std::cout << "  -off                        : Generate output in .off format (default).\n";
    std::cout << "  -ply                        : Generate output in .ply format.\n";
    std::cout << "  -sep_dist {D}               : Separation distance in refined subcubes (default: 1 = off).\n";
    std::cout << "  -sep_split {K}              : Number of cube splits per axis. (default: K=0, no splits)\n";
    std::cout << "                               K=1 means grid cube is split into 8 subcubes, splitting once in each direction.\n";
    std::cout << "  -max_sep {D}                : Select Delaunay sites as a maximal set of isosurface/grid-edge\n";
    std::cout << "                               intersection points with pairwise Euclidean distance >= D, measured\n";
    std::cout << "                               in physical units (= grid units on unit-spacing volumes).\n";
    std::cout << "                               Grid-boundary points are selected first. Replaces -sep_dist/-sep_split.\n";
    std::cout << "  -site_subdiv {n}            : With -max_sep, virtually split each cube n times per axis before\n";
    std::cout << "                               computing edge intersections (default: 0 = grid edges only).\n";
    std::cout << "  -max_sep_region \"x0 y0 z0 x1 y1 z1 D\": With -max_sep, use separation D inside the axis-aligned\n";
    std::cout << "                               box [x0,x1]x[y0,y1]x[z0,z1] (physical coords). Repeatable; the\n";
    std::cout << "                               last matching region wins (multi-resolution generation).\n";
    std::cout << "  -supersample {factor}       : Supersample the input data by the given factor.\n";
    std::cout << "  -multi_isov                 : Use multi iso-vertices mode (default).\n";
    std::cout << "  -single_isov                : Use single iso-vertices mode.\n";
    std::cout << "  -position_delv_on_grid_center: Position Delaunay vertices on cube centers.\n";
    std::cout << "  -foldover                   : Enable deterministic within-cycle fan foldover resolution (integrated into Stage 2 stabilization).\n";
    std::cout << "  -use_sep_dir                : Use separation-direction-based resolution (min-sphere of facet normals) instead of reflection candidates.\n";
    std::cout << "  -move_cap_strict            : Enable strict tet-preservation gating for move-cap and orientation checks.\n";
    std::cout << "  -move_cap_relax             : Enable relaxed gating: allow any opposite face t' (default).\n";
    std::cout << "  -no_move_cap                : Disable move-cap (restores the pre-cap multi-cycle projection radius).\n";
    std::cout << "  -out_delv [\"xmin ymin zmin\" \"xmax ymax zmax\"] : Output Delaunay triangulation to delv_<mesh>.off.\n";
    std::cout << "                               Optional: specify a physical-space/output-space bounding box to crop the output.\n";
    std::cout << "  -refine_small_angles        : Insert Delaunay sites at circumsphere centers to improve small angles near the isosurface.\n";
    std::cout << "                               Default trigger: min_angle=20 deg, max_angle=off.\n";
    std::cout << "  -min_angle {deg}            : Trigger refinement if any isosurface-facet triangle angle (per-site iso-sample) is below this threshold.\n";
    std::cout << "                               Default: 20 (also used when -refine_small_angles is set without -min_angle/-max_angle).\n";
    std::cout << "  -max_angle {deg}            : Trigger refinement if any isosurface-facet triangle angle (per-site iso-sample) is above this threshold.\n";
    std::cout << "                               Default: off.\n";
    std::cout << "  -refine_max_iterations {n}  : Maximum number of refinement iterations (default: 10).\n";
    std::cout << "  -refine_max_inserted_per_iteration {n}: Maximum sites inserted in one refinement iteration (default: 500).\n";
    std::cout << "  -no_dihedral_flip           : Do not flip cell sign when a cell has 3/4 isosurface facets\n";
    std::cout << "                               and any dihedral angle between those facets is below the threshold.\n";
    std::cout << "  -dihedral_angle_threshold {deg}     : Dihedral angle threshold in degrees (default: 5).\n";
    std::cout << "  -terse                      : Print only the number of vertices/triangles and the output file.\n";
    std::cout << "  -timing_stats               : Print timing statistics after the run.\n";
    std::cout << "  -no_modcyc                  : Disable modify-cycles pass (enabled by default).\n";
    std::cout << "  -pair_decider               : Decide the initial facet pairing at each ambiguous Delaunay edge\n";
    std::cout << "                               from the scalar (trilinear) at the dual Voronoi polygon centroid,\n";
    std::cout << "                               instead of the fixed separate-negatives convention. The\n";
    std::cout << "                               modify-cycles pass still repairs any remaining non-manifold edges.\n";
    std::cout << "  -help                       : Print this help message.\n\n";
    std::cout << "DEBUGGING OPTIONS:\n";
    std::cout << "  -debug                      : Enable debug logging ([DEBUG]/[ISO]/[ISO-MATCH]/[CYC-MOD]).\n";
    std::cout << "  -position_multi_isov_on_delv: For multi-cycle vertices, place all iso-vertices at the Delaunay vertex (disables repositioning).\n";
    std::cout << "  -multi_isov_trace           : Dump multi-cycle isovertex resolution trace as OFF/TXT under simple_multi_failures_trace/ (subdirs: local/, final/).\n";
    std::cout << "  -dump_site_selection {json} : Dump active cube sites (pre/post separation) to a JSON file.\n";
    std::cout << "  -dump_facet_example {json}  : Dump one isosurface facet + Voronoi edge crossing example to a JSON file.\n";
    std::cout << "  -dump_multicycle {json}     : Dump one multi-cycle vertex example (cycles, Voronoi edges, centroids) to a JSON file.\n";
    std::cout << "  -dump_multicycle_vertex {i} : Choose a specific Delaunay vertex index for -dump_multicycle.\n";
    std::cout << "  -dump_isovertex_map {txt}   : Dump isovertex->(delv,cycle,position) map as a text file.\n";
}

//! Parses command-line arguments and configures program settings.
void parse_arguments(int argc, char *argv[], VdcParam &vp)
{
    // Handle -help specially: allow it even with insufficient args
    for (int j = 1; j < argc; ++j) {
        if (std::string(argv[j]) == "-help") {
            print_help();
            exit(EXIT_SUCCESS);
        }
    }

    // Print usage and exit if there are insufficient arguments.
    if (argc < 3)
    {
        usage_message();
        exit(EXIT_FAILURE);
    }

    // Parse optional arguments (those starting with '-').
    int i = 1;
    bool sep_requested = false;

    while (i < argc && argv[i][0] == '-')
    {
        std::string arg = argv[i];

        if (arg == "-o" && i + 1 < argc)
        {
            vp.output_filename = argv[++i]; // Set custom output filename.
        }
        else if (arg == "-off")
        {
            vp.output_format = "off"; // Set output format to .off.
        }
        else if (arg == "-ply")
        {
            vp.output_format = "ply"; // Set output format to .ply.
        }
        else if (arg == "-sep_dist" && i + 1 < argc)
        {
            vp.sep_dist = std::atoi(argv[++i]); // Separation distance in refined subcubes.
            sep_requested = true;
        }
        else if (arg == "-sep_split" && i + 1 < argc)
        {
            vp.sep_split = std::atoi(argv[++i]); // Number of splits (K).
            sep_requested = true;
        }
        else if (arg == "-max_sep" && i + 1 < argc)
        {
            vp.max_sep_mode = true;                 // Enable maximal-separation site selection.
            vp.max_sep_dist = std::atof(argv[++i]); // Euclidean separation distance in grid units.
        }
        else if (arg == "-site_subdiv" && i + 1 < argc)
        {
            vp.site_subdiv = std::atoi(argv[++i]);  // Virtual splits per cube axis (site selection).
        }
        else if (arg == "-max_sep_region" && i + 1 < argc)
        {
            // Multi-resolution region: "x0 y0 z0 x1 y1 z1 sep" (physical coordinates).
            std::istringstream region_in(argv[++i]);
            std::array<double, 7> region{};
            bool ok = true;
            for (double &value : region)
            {
                if (!(region_in >> value)) { ok = false; break; }
            }
            if (!ok)
            {
                std::cerr << "Error: -max_sep_region expects 7 numbers: \"x0 y0 z0 x1 y1 z1 sep\".\n";
                exit(EXIT_FAILURE);
            }
            vp.max_sep_regions.push_back(region);
        }
        else if (arg == "-supersample" && i + 1 < argc)
        {
            vp.supersample = true;                     // Enable supersampling.
            vp.supersample_r = std::atoi(argv[++i]);   // Set supersampling factor.
        }
        else if (arg == "-multi_isov")
        {
            vp.multi_isov = true; // Enable multi-isovertex mode.
        }
        else if (arg == "-single_isov")
        {
            vp.multi_isov = false; // Enable single-isovertex mode.
        }
        else if (arg == "-position_delv_on_grid_center")
        {
            vp.position_delv_on_isov = false; // Place Delaunay vertices at cube center locations.
        }
        else if (arg == "-position_multi_isov_on_delv")
        {
            vp.position_multi_isov_on_delv = true;
        }
        else if (arg == "-multi_isov_trace")
        {
            vp.multi_isov_trace = true;
        }
        else if (arg == "-foldover")
        {
            vp.foldover = true;
        }
        else if (arg == "-use_sep_dir")
        {
            vp.use_sep_dir = true;
        }
        else if (arg == "-move_cap_strict")
        {
            vp.move_cap = true;
            vp.move_cap_strict = true;
        }
        else if (arg == "-move_cap_relax")
        {
            vp.move_cap = true;
            vp.move_cap_strict = false;
        }
        else if (arg == "-move_cap")
        {
            // Backwards-compatible alias for strict move-cap.
            vp.move_cap = true;
            vp.move_cap_strict = true;
        }
        else if (arg == "-no_move_cap")
        {
            vp.move_cap = false;
        }
        else if (arg == "-out_delv")
        {
            vp.out_delv = true;
            // Check if next two arguments look like bounding box coordinates (quoted strings with 3 numbers each)
            // Format: -out_delv "xmin ymin zmin" "xmax ymax zmax" in physical/output coordinates.
            if (i + 2 < argc && argv[i + 1][0] != '-' && argv[i + 2][0] != '-') {
                // Try to parse the bounding box
                double min_coords[3], max_coords[3];
                int min_parsed = std::sscanf(argv[i + 1], "%lf %lf %lf", &min_coords[0], &min_coords[1], &min_coords[2]);
                int max_parsed = std::sscanf(argv[i + 2], "%lf %lf %lf", &max_coords[0], &max_coords[1], &max_coords[2]);
                if (min_parsed == 3 && max_parsed == 3) {
                    vp.out_delv_has_bbox = true;
                    for (int k = 0; k < 3; ++k) {
                        vp.out_delv_bbox_min[k] = min_coords[k];
                        vp.out_delv_bbox_max[k] = max_coords[k];
                    }
                    i += 2; // Consume the two arguments
                }
            }
        }
        else if (arg == "-dump_site_selection" && i + 1 < argc)
        {
            vp.dump_site_selection_json = argv[++i];
        }
        else if (arg == "-dump_facet_example" && i + 1 < argc)
        {
            vp.dump_facet_example_json = argv[++i];
        }
        else if (arg == "-dump_multicycle" && i + 1 < argc)
        {
            vp.dump_multicycle_json = argv[++i];
        }
        else if (arg == "-dump_multicycle_vertex" && i + 1 < argc)
        {
            vp.dump_multicycle_vertex = std::atoi(argv[++i]);
        }
        else if (arg == "-dump_isovertex_map" && i + 1 < argc)
        {
            vp.dump_isovertex_map = argv[++i];
        }
        else if (arg == "-refine_small_angles")
        {
            vp.refine_small_angles = true;
        }
        else if (arg == "-min_angle" && i + 1 < argc)
        {
            vp.refine_min_surface_angle_deg = std::atof(argv[++i]);
            vp.refine_min_angle_enabled = true;
            vp.refine_small_angles = true;
        }
        else if (arg == "-max_angle" && i + 1 < argc)
        {
            vp.refine_max_surface_angle_deg = std::atof(argv[++i]);
            vp.refine_max_angle_enabled = true;
            vp.refine_small_angles = true;
        }
        else if (arg == "-refine_max_iterations" && i + 1 < argc)
        {
            vp.refine_max_iterations = std::max(0, std::atoi(argv[++i]));
            vp.refine_small_angles = true;
        }
        else if (arg == "-refine_max_inserted_per_iteration" && i + 1 < argc)
        {
            vp.refine_max_inserted_per_iteration = std::max(0, std::atoi(argv[++i]));
            vp.refine_small_angles = true;
        }
        else if (arg == "-no_dihedral_flip")
        {
            vp.flip_small_dihedral_cells = false;
        }
        else if (arg == "-dihedral_angle_threshold" && i + 1 < argc)
        {
            vp.dihedral_angle_threshold_deg = std::atof(argv[++i]);
        }
        else if (arg == "-terse")
        {
            vp.terse = true; // Reduce output: only print vertex/triangle counts and output file.
        }
        else if (arg == "-help")
        {
            print_help();
            exit(EXIT_SUCCESS);
        }
        else if (arg == "-timing_stats")
        {
            vp.timing_stats = true; // Enable timing statistics report
        }
        else if (arg == "-debug")
        {
            debug = true; // Enable global debug logging
        }
        else if (arg == "-no_modcyc")
        {
            vp.mod_cyc = false; // Disable modify-cycles pass
        }
        else if (arg == "-pair_decider")
        {
            vp.pair_decider = true; // Scalar-based initial pairing at ambiguous edges
        }
        else
        {
            // Handle unknown options.
            std::cerr << "Unknown option: " << arg << "\n";
            usage_message();
            exit(EXIT_FAILURE);
        }
        ++i;
    }

    // Parse required arguments: isovalue and file path.
    if (i + 2 > argc)
    {
        std::cerr << "Error: Missing required arguments.\n";
        usage_message();
        exit(EXIT_FAILURE);
    }

    vp.isovalue = std::atof(argv[i++]); // Parse isovalue as a floating-point number.
    vp.file_path = argv[i++];           // Parse the raw data file path.

    // Normalize separation parameters
    if (vp.sep_dist < 0) vp.sep_dist = 0;
    if (vp.sep_split < 0) vp.sep_split = 0;
    vp.sep = sep_requested || (vp.sep_dist > 1 || vp.sep_split > 0);

    // Maximal-separation site selection replaces subgrid separation.
    if (vp.max_sep_mode)
    {
        if (sep_requested)
        {
            std::cerr << "Error: -max_sep cannot be combined with -sep_dist/-sep_split.\n";
            exit(EXIT_FAILURE);
        }
        if (!(vp.max_sep_dist > 0.0))
        {
            std::cerr << "Error: -max_sep distance must be > 0.\n";
            exit(EXIT_FAILURE);
        }
        if (vp.site_subdiv < 0) vp.site_subdiv = 0;
        for (const auto &r : vp.max_sep_regions)
        {
            if (!(r[6] > 0.0) || r[0] > r[3] || r[1] > r[4] || r[2] > r[5])
            {
                std::cerr << "Error: -max_sep_region box must satisfy min <= max and sep > 0.\n";
                exit(EXIT_FAILURE);
            }
        }
    }
    else if (!vp.max_sep_regions.empty())
    {
        std::cerr << "Error: -max_sep_region requires -max_sep.\n";
        exit(EXIT_FAILURE);
    }

    // Generate default output filename if not specified.
    if (vp.output_filename.empty())
    {
        // Extract base name from the file path (strip directory and extension).
        const std::filesystem::path input_path(vp.file_path);
        std::string base_name = input_path.stem().string();
        if (base_name.empty())
        {
            base_name = input_path.filename().string();
        }
        if (base_name.empty())
        {
            base_name = "vdc_output";
        }
        vp.output_filename = base_name;

        // Append processing details to the filename.
        if (!vp.multi_isov)
        {
            vp.output_filename += "_single-isov";
        }

        if (vp.supersample)
        {
            vp.output_filename += "_sup" + std::to_string(vp.supersample_r);
        }

        if (vp.sep)
        {
            vp.output_filename += "_sep-isov-D" + std::to_string(vp.sep_dist)
                                  + "-S" + std::to_string(vp.sep_split);
        }

        if (vp.max_sep_mode)
        {
            std::ostringstream sep_label;
            sep_label << "_max-sep" << vp.max_sep_dist;
            if (vp.site_subdiv > 0)
            {
                sep_label << "-sub" << vp.site_subdiv;
            }
            vp.output_filename += sep_label.str();
        }

        if (!vp.mod_cyc)
        {
            vp.output_filename += "_no-mod-cyc";
        }

        if (vp.refine_small_angles)
        {
            vp.output_filename += "_refine";
            if (vp.refine_min_angle_enabled)
            {
                vp.output_filename += "-min" + std::to_string(static_cast<int>(vp.refine_min_surface_angle_deg));
            }
            if (vp.refine_max_angle_enabled)
            {
                vp.output_filename += "-max" + std::to_string(static_cast<int>(vp.refine_max_surface_angle_deg));
            }
        }

        // Add file format extension.
        vp.output_filename += "." + vp.output_format;
    }
}
