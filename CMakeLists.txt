cmake_minimum_required(VERSION 3.20)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()

project(VDC-DEL
  VERSION 1.0
  DESCRIPTION "Delaunay-based dual contouring for isosurface extraction"
  LANGUAGES CXX
)

include(CTest)
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

set(CMAKE_CXX_EXTENSIONS OFF)

option(VDC_BUILD_EXTRACTOR "Build the Teem-backed vdc-del executable" ON)
option(VDC_ENABLE_WARNINGS "Enable project warning flags" ON)
option(VDC_ENABLE_WARNINGS_AS_ERRORS "Treat project warnings as errors" OFF)
option(VDC_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(VDC_BUILD_CGAL_MESHER "Build the experimental CGAL mesher" OFF)
set(TEEM_ROOT "" CACHE PATH "Optional Teem installation prefix")

include(VdcCompilerOptions)
find_package(CGAL REQUIRED COMPONENTS Core)

add_library(vdc_core STATIC
  src/core/diagnostics.cpp
  src/core/metrics.cpp
  src/grid/scalar_grid.cpp
)
target_include_directories(vdc_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
vdc_configure_target(vdc_core)

add_library(vdc_cli STATIC src/cli/command_line.cpp)
target_include_directories(vdc_cli
  PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
)
target_link_libraries(vdc_cli PUBLIC vdc_core)
vdc_configure_target(vdc_cli)

add_library(vdc_geometry STATIC src/geometry/triangle_intersection.cpp)
target_include_directories(vdc_geometry PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(vdc_geometry PUBLIC vdc_core CGAL::CGAL)
vdc_configure_target(vdc_geometry)

add_library(vdc_pipeline STATIC
  src/delaunay/delaunay_state.cpp
  src/cycles/cycle_topology.cpp
)
target_include_directories(vdc_pipeline PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(vdc_pipeline PUBLIC vdc_core vdc_geometry)
vdc_configure_target(vdc_pipeline)

if(VDC_BUILD_EXTRACTOR)
  find_package(Teem REQUIRED)

  add_library(vdc_io STATIC
    src/io/mesh_writer.cpp
    src/io/nrrd_reader.cpp
    src/io/off_writer.cpp
    src/io/ply_writer.cpp
  )
  target_include_directories(vdc_io
    PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src"
  )
  target_link_libraries(vdc_io PUBLIC vdc_core PRIVATE Teem::Teem)
  vdc_configure_target(vdc_io)

  # Transitional target retained while the remaining CGAL-backed stages move
  # behind the public extraction API.
  add_library(vdc_legacy_pipeline STATIC
    src/core/vdc_utilities.cpp
    src/vdc_debug.cpp
    src/processing/vdc_grid.cpp
    src/processing/vdc_func_delaunay.cpp
    src/processing/vdc_sep_isov.cpp
    src/processing/vdc_site_select.cpp
    src/processing/vdc_refinement.cpp
    src/processing/vdc_del_cells.cpp
    src/processing/vdc_isovertex_snapshot.cpp
    src/processing/vdc_cycle_position_adapter.cpp
    src/cycles/cycle_positioning.cpp
    src/cycles/cycle_resolution.cpp
    src/cycles/cycle_validation.cpp
    src/mesh/mesh_generation.cpp
    src/processing/vdc_del_cycles.cpp
    src/processing/vdc_del_triangles.cpp
  )
  target_include_directories(vdc_legacy_pipeline PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
  target_link_libraries(vdc_legacy_pipeline PUBLIC vdc_pipeline)
  vdc_configure_target(vdc_legacy_pipeline)

  add_library(vdc_extraction STATIC src/processing/extraction.cpp)
  target_include_directories(vdc_extraction
    PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src"
  )
  target_link_libraries(vdc_extraction PUBLIC vdc_legacy_pipeline)
  vdc_configure_target(vdc_extraction)

  add_executable(vdc-del src/app/vdc_del_main.cpp)
  target_include_directories(vdc-del PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_link_libraries(vdc-del PRIVATE vdc_cli vdc_extraction vdc_io)
  vdc_configure_target(vdc-del)
endif()

add_executable(vdc-meshdist src/tools/mesh_distance.cpp)
target_link_libraries(vdc-meshdist PRIVATE vdc_geometry)
vdc_configure_target(vdc-meshdist)

set(vdc_install_targets vdc-meshdist)
if(TARGET vdc-del)
  list(APPEND vdc_install_targets vdc-del)
endif()
install(TARGETS ${vdc_install_targets} RUNTIME DESTINATION bin)

if(BUILD_TESTING)
  add_subdirectory(tests)
endif()

if(VDC_BUILD_CGAL_MESHER)
  message(FATAL_ERROR "VDC_BUILD_CGAL_MESHER is reserved until the Package 12 integration is complete")
endif()
