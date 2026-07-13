# Delaunay-Based Dual Contouring (VDC-del) - 3D Isosurface Extraction

## Overview

VDC-del is a C++ implementation of a Delaunay-based dual contouring method for high-quality isosurface extraction from 3D scalar fields. Unlike standard dual contouring which uses a grid-based approach, this algorithm works directly in the Delaunay domain to generate high-quality triangle meshes. The algorithm is described in `vdc-DelaunayBased.txt` and `vdc-cycles-DelaunayBased.txt`.

## Installation

### Prerequisites
- CMake (3.12+)
- CGAL (5.x) with Core component
- Zlib
- Teem (for NRRD/NHDR IO)

### Building from Source

```bash
git clone <repository-url>
cd Vdc-del
mkdir build && cd build
cmake .. -DTEEM_ROOT=/path/to/teem  # Optional if Teem is in default path
make -j
```

This builds two targets: `vdc-del` (the isosurface extractor) and `vdc-meshdist` (a mesh comparison utility).

## Usage

### Basic Command Line Syntax

Options must come before the positional arguments:

```bash
./vdc-del [OPTIONS] <isovalue> <(nhdr/nrrd) raw data file path>
```

### Output Options
- `-o {output_filename}`: Specify output filename (default: derived from input filename)
- `-off`: Generate output in .off format (default)
- `-ply`: Generate output in .ply format
- `-out_delv ["xmin ymin zmin" "xmax ymax zmax"]`: Output the Delaunay triangulation to `delv_<mesh>.off`; the optional bounding box (physical/output-space coordinates) crops the output

### Site Selection / Separation
- `-sep_dist {D}`: Separation distance in refined subcubes (default: 1 = off)
- `-sep_split {K}`: Number of cube splits per axis (default: 0 = no split; K=1 splits each cube into 8 subcubes)
- `-max_sep {D}`: Select Delaunay sites as a maximal set of isosurface/grid-edge intersection points with pairwise Euclidean distance >= D, measured in physical units. Grid-boundary points are selected first. Replaces `-sep_dist`/`-sep_split`
- `-site_subdiv {n}`: With `-max_sep`, virtually split each cube n times per axis before computing edge intersections (default: 0 = grid edges only)
- `-max_sep_region "x0 y0 z0 x1 y1 z1 D"`: With `-max_sep`, use separation D inside the given axis-aligned box (physical coordinates). Repeatable; the last matching region wins (multi-resolution generation)

### Grid Options
- `-supersample {factor}`: Supersample the input data by the given factor

### Isovertex Options
- `-multi_isov`: Use multi iso-vertices mode (default)
- `-single_isov`: Use single iso-vertices mode
- `-position_delv_on_grid_center`: Position Delaunay vertices on cube centers

### Multi-Cycle Resolution
- `-no_modcyc`: Disable the modify-cycles pass (enabled by default)
- `-pair_decider`: Decide the initial facet pairing at each ambiguous Delaunay edge from the scalar (trilinear) at the dual Voronoi polygon centroid, instead of the fixed separate-negatives convention
- `-foldover`: Enable deterministic within-cycle fan foldover resolution (integrated into Stage 2 stabilization)
- `-use_sep_dir`: Use separation-direction-based resolution (min-sphere of facet normals) instead of reflection candidates
- `-move_cap_strict`: Strict tet-preservation gating for move-cap and orientation checks
- `-move_cap_relax`: Relaxed gating: allow any opposite face (default)
- `-no_move_cap`: Disable move-cap (restores the pre-cap multi-cycle projection radius)

### Delaunay Refinement
- `-refine_small_angles`: Insert Delaunay sites at circumsphere centers to improve small angles near the isosurface (default trigger: min_angle=20 deg, max_angle=off)
- `-min_angle {deg}`: Trigger refinement if any isosurface-facet triangle angle is below this threshold (default: 20)
- `-max_angle {deg}`: Trigger refinement if any isosurface-facet triangle angle is above this threshold (default: off)
- `-refine_max_iterations {n}`: Maximum refinement iterations (default: 10)
- `-refine_max_inserted_per_iteration {n}`: Maximum sites inserted per refinement iteration (default: 500)

### Dihedral Flip
- `-no_dihedral_flip`: Do not flip cell sign when a cell has 3/4 isosurface facets and any dihedral angle between those facets is below the threshold
- `-dihedral_angle_threshold {deg}`: Dihedral angle threshold in degrees (default: 5)

### Reporting
- `-terse`: Print only the number of vertices/triangles and the output file
- `-timing_stats`: Print timing statistics after the run
- `-help`: Print the detailed help message

### Debugging Options
- `-debug`: Enable debug logging
- `-position_multi_isov_on_delv`: For multi-cycle vertices, place all iso-vertices at the Delaunay vertex (disables repositioning)
- `-multi_isov_trace`: Dump multi-cycle isovertex resolution trace as OFF/TXT under `simple_multi_failures_trace/`
- `-dump_site_selection {json}`: Dump active cube sites (pre/post separation) to a JSON file
- `-dump_facet_example {json}`: Dump one isosurface facet + Voronoi edge crossing example to a JSON file
- `-dump_multicycle {json}`: Dump one multi-cycle vertex example (cycles, Voronoi edges, centroids) to a JSON file
- `-dump_multicycle_vertex {i}`: Choose a specific Delaunay vertex index for `-dump_multicycle`
- `-dump_isovertex_map {txt}`: Dump the isovertex->(delv,cycle,position) map as a text file

### Examples

Basic run (OFF output, multi-isov enabled by default):
```bash
./vdc-del 70.5 ./data/volvis/fuel.nhdr
```

PLY output with supersampling x2:
```bash
./vdc-del -ply -supersample 2 70.5 ./data/volvis/fuel.nhdr
```

Single iso-vertices mode with separation:
```bash
./vdc-del -single_isov -sep_dist 2 -sep_split 2 70.5 ./data/volvis/fuel.nhdr
```

Maximal-separation site selection:
```bash
./vdc-del -max_sep 2 -site_subdiv 2 70.5 ./data/volvis/fuel.nhdr
```

Terse output (useful for batch runs):
```bash
./vdc-del -terse 70.5 ./data/volvis/fuel.nhdr
```

Angle-based refinement (adds extra Delaunay sites near the isosurface):
```bash
./vdc-del -refine_small_angles -min_angle 20 70.5 ./data/volvis/fuel.nhdr
```

### Mesh Comparison Tool

`vdc-meshdist` computes a sampled symmetric Hausdorff distance between two OFF meshes:

```bash
./vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] meshA.off meshB.off
```

- `-sub L`: Barycentric sampling lattice level per triangle (default: 3)
- `-scale_a S` / `-scale_b S`: Multiply mesh A/B vertex coordinates by S (default: 1)
- `-terse`: Print a single CSV line: `hausdorff,meanAB,meanBA`

## File Structure

```
.
├── CMakeLists.txt                    # CMake build configuration (targets: vdc-del, vdc-meshdist)
├── README.md                         # Project documentation
├── include/                          # Header files
│   ├── core/                         # Core infrastructure
│   │   ├── vdc.h                     # Main umbrella header
│   │   ├── vdc_type.h                # Type definitions and CGAL types
│   │   ├── vdc_utilities.h           # Utility functions and helpers
│   │   ├── vdc_debug.h               # Compatibility wrapper for <vdc_debug.h>
│   │   ├── vdc_commandline.h         # CLI parsing
│   │   ├── vdc_timing.h              # Performance timing
│   │   └── vdc_stats.h               # Statistics collection and reporting
│   ├── processing/                   # Algorithm headers
│   │   ├── vdc_func.h                # High-level algorithm orchestration
│   │   ├── vdc_delaunay.h            # Delaunay triangulation structures
│   │   ├── vdc_del_isosurface.h      # Isosurface extraction structures
│   │   ├── vdc_del_cycles.h          # Cycle detection and self-intersection
│   │   ├── vdc_grid.h                # Grid data structures
│   │   ├── vdc_refinement.h          # Angle-based Delaunay refinement
│   │   ├── vdc_sep_isov.h            # Isosurface vertex separation methods
│   │   └── vdc_site_select.h         # Maximal-separation site selection
│   ├── vdc_debug.h                   # Debug logging, tracing, and dump utilities
│   └── vdc_io.h                      # Mesh output (OFF, PLY)
├── src/                              # Source files
│   ├── core/
│   │   ├── vdc_commandline.cpp
│   │   ├── vdc_utilities.cpp
│   │   ├── vdc_timing.cpp
│   │   └── vdc_stats.cpp
│   ├── processing/
│   │   ├── vdc_func_delaunay.cpp     # Delaunay triangulation construction
│   │   ├── vdc_del_cells.cpp         # Cell circumcenters and facet marking
│   │   ├── vdc_del_cycles.cpp        # Cycle detection, isovertex positioning, self-intersection resolution
│   │   ├── vdc_del_triangles.cpp     # Triangle generation
│   │   ├── vdc_grid.cpp              # Grid operations and supersampling
│   │   ├── vdc_sep_isov.cpp          # Separation implementations
│   │   ├── vdc_site_select.cpp       # Maximal-separation site selection
│   │   └── vdc_refinement.cpp        # Angle-based Delaunay refinement
│   ├── tools/
│   │   └── mesh_distance.cpp         # vdc-meshdist: sampled symmetric Hausdorff distance
│   ├── vdc_del_main.cpp              # Main application entry point
│   ├── vdc_debug.cpp                 # Debug/trace/dump implementations
│   └── vdc_io.cpp                    # Mesh output implementations
```

**Directory Organization:**
- **`core/`**: Infrastructure code (types, utilities, CLI, timing, stats)
- **`processing/`**: All computational geometry algorithms (Delaunay, grid, isosurface extraction)
- **`tools/`**: Standalone utilities built alongside the main executable

Headers and sources carry Doxygen-style (`//!`) comments; key modules for orientation are `vdc_del_cycles.h` (cycle detection, isovertex computation, self-intersection resolution), `vdc_del_isosurface.h` (isosurface data structures), and `vdc_grid.h` (grid loading, supersampling, interpolation).
