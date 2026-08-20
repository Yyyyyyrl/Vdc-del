include(FetchContent)

FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG v3.8.1
  GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(Catch2)

add_library(vdc-test-support INTERFACE)
target_compile_features(vdc-test-support INTERFACE cxx_std_17)

add_executable(vdc-test-smoke unit/test_smoke.cpp)
target_link_libraries(vdc-test-smoke PRIVATE Catch2::Catch2WithMain)
add_test(NAME unit.smoke COMMAND vdc-test-smoke)
set_tests_properties(unit.smoke PROPERTIES LABELS unit)

add_executable(vdc-test-scalar-grid unit/test_scalar_grid.cpp)
target_link_libraries(vdc-test-scalar-grid PRIVATE vdc_core Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-scalar-grid)
add_test(NAME unit.scalar_grid COMMAND vdc-test-scalar-grid)
set_tests_properties(unit.scalar_grid PROPERTIES LABELS unit)

add_executable(vdc-test-command-line unit/test_command_line.cpp)
target_include_directories(vdc-test-command-line PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-command-line PRIVATE vdc_cli Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-command-line)
add_test(NAME unit.command_line COMMAND vdc-test-command-line)
set_tests_properties(unit.command_line PROPERTIES LABELS unit)

add_executable(vdc-test-metrics unit/test_metrics.cpp)
target_link_libraries(vdc-test-metrics PRIVATE vdc_core Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-metrics)
add_test(NAME unit.metrics COMMAND vdc-test-metrics)
set_tests_properties(unit.metrics PROPERTIES LABELS unit)

add_executable(vdc-test-triangle-intersection test_triangle_intersection.cpp)
target_include_directories(vdc-test-triangle-intersection PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-triangle-intersection PRIVATE vdc_geometry)
vdc_configure_target(vdc-test-triangle-intersection)
add_test(NAME unit.triangle_intersection COMMAND vdc-test-triangle-intersection)
set_tests_properties(unit.triangle_intersection PROPERTIES LABELS unit)

add_executable(vdc-test-hermite-qef unit/test_hermite_qef.cpp)
target_include_directories(vdc-test-hermite-qef PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-hermite-qef PRIVATE vdc_geometry Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-hermite-qef)
add_test(NAME unit.hermite_qef COMMAND vdc-test-hermite-qef)
set_tests_properties(unit.hermite_qef PROPERTIES LABELS unit)

add_executable(vdc-test-hermite-placement unit/test_hermite_site_placement.cpp)
target_include_directories(vdc-test-hermite-placement PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-hermite-placement PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-hermite-placement)
add_test(NAME unit.hermite_placement COMMAND vdc-test-hermite-placement)
set_tests_properties(unit.hermite_placement PROPERTIES LABELS unit)

if(TARGET vdc_hgen_adapter)
  add_executable(vdc-test-hgen-adapter unit/test_hgen_adapter.cpp)
  target_include_directories(
    vdc-test-hgen-adapter PRIVATE ${PROJECT_SOURCE_DIR}/tools/hgen_experiment
  )
  target_link_libraries(
    vdc-test-hgen-adapter PRIVATE vdc_hgen_adapter Catch2::Catch2WithMain
  )
  vdc_configure_target(vdc-test-hgen-adapter)
  add_test(NAME experimental.hgen_adapter COMMAND vdc-test-hgen-adapter)
  set_tests_properties(experimental.hgen_adapter PROPERTIES LABELS "experimental;unit")
endif()

add_executable(vdc-test-delaunay-state unit/test_delaunay_state.cpp)
target_include_directories(vdc-test-delaunay-state PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-delaunay-state PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-delaunay-state)
add_test(NAME unit.delaunay_state COMMAND vdc-test-delaunay-state)
set_tests_properties(unit.delaunay_state PROPERTIES LABELS unit)

add_executable(vdc-test-cycle-topology unit/test_cycle_topology.cpp)
target_include_directories(vdc-test-cycle-topology PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-cycle-topology PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-cycle-topology)
add_test(NAME unit.cycle_topology COMMAND vdc-test-cycle-topology)
set_tests_properties(unit.cycle_topology PROPERTIES LABELS unit)

add_executable(vdc-test-cycle-resolution-types unit/test_cycle_resolution_types.cpp)
target_include_directories(vdc-test-cycle-resolution-types PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-cycle-resolution-types PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-cycle-resolution-types)
add_test(NAME unit.cycle_resolution_types COMMAND vdc-test-cycle-resolution-types)
set_tests_properties(unit.cycle_resolution_types PROPERTIES LABELS unit)

add_executable(vdc-test-delaunay-builder unit/test_delaunay_builder.cpp)
target_include_directories(vdc-test-delaunay-builder PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-delaunay-builder PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-delaunay-builder)
add_test(NAME unit.delaunay_builder COMMAND vdc-test-delaunay-builder)
set_tests_properties(unit.delaunay_builder PROPERTIES LABELS unit)

add_executable(vdc-test-legacy-grid unit/test_legacy_grid.cpp)
target_include_directories(vdc-test-legacy-grid PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-legacy-grid PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-legacy-grid)
add_test(NAME unit.legacy_grid COMMAND vdc-test-legacy-grid)
set_tests_properties(unit.legacy_grid PROPERTIES LABELS unit)

add_executable(vdc-test-cycle-positioning-api unit/test_cycle_positioning_api.cpp)
target_include_directories(vdc-test-cycle-positioning-api PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-cycle-positioning-api PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-cycle-positioning-api)
add_test(NAME unit.cycle_positioning_api COMMAND vdc-test-cycle-positioning-api)
set_tests_properties(unit.cycle_positioning_api PROPERTIES LABELS unit)

add_executable(vdc-test-mesh-generation unit/test_mesh_generation.cpp)
target_include_directories(vdc-test-mesh-generation PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(vdc-test-mesh-generation PRIVATE vdc_pipeline Catch2::Catch2WithMain)
vdc_configure_target(vdc-test-mesh-generation)
add_test(NAME unit.mesh_generation COMMAND vdc-test-mesh-generation)
set_tests_properties(unit.mesh_generation PROPERTIES LABELS unit)

if(TARGET vdc_io)
  add_executable(vdc-test-mesh-writers unit/test_mesh_writers.cpp)
  target_include_directories(vdc-test-mesh-writers PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_link_libraries(vdc-test-mesh-writers PRIVATE vdc_io Catch2::Catch2WithMain)
  vdc_configure_target(vdc-test-mesh-writers)
  add_test(NAME unit.mesh_writers COMMAND vdc-test-mesh-writers)
  set_tests_properties(unit.mesh_writers PROPERTIES LABELS unit)

  add_executable(vdc-test-nrrd-reader unit/test_nrrd_reader.cpp)
  target_link_libraries(vdc-test-nrrd-reader PRIVATE vdc_io Catch2::Catch2WithMain)
  vdc_configure_target(vdc-test-nrrd-reader)
  add_test(NAME unit.nrrd_reader COMMAND vdc-test-nrrd-reader)
  set_tests_properties(unit.nrrd_reader PROPERTIES LABELS unit)
endif()

find_package(Python3 REQUIRED COMPONENTS Interpreter)

add_test(
  NAME unit.benchmark_runner
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_run_benchmarks.py
)
set_tests_properties(unit.benchmark_runner PROPERTIES LABELS unit)

add_test(
  NAME unit.regression_runner
  COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_run_regression.py
)
set_tests_properties(unit.regression_runner PROPERTIES LABELS unit)

if(TARGET vdc-cgal-mesher)
  add_test(
    NAME experimental.cgal_mesher
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_cgal_mesher.py
      --binary $<TARGET_FILE:vdc-cgal-mesher>
      --fixture-dir ${CMAKE_CURRENT_SOURCE_DIR}/fixtures
  )
  set_tests_properties(
    experimental.cgal_mesher
    PROPERTIES
      LABELS "experimental;integration"
      TIMEOUT 600
  )
endif()

add_test(
  NAME unit.meshdist_calibration
  COMMAND
    ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_meshdist.py
    --binary $<TARGET_FILE:vdc-meshdist>
)
set_tests_properties(unit.meshdist_calibration PROPERTIES LABELS unit)

if(TARGET vdc-del)
  add_test(
    NAME integration.cycle_topology_parity
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/support/check_cycle_topology_snapshot.py
      --binary $<TARGET_FILE:vdc-del>
      --fixture-dir ${CMAKE_CURRENT_SOURCE_DIR}/fixtures
      --golden ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/cycle_topology/legacy_hashes.json
  )
  set_tests_properties(
    integration.cycle_topology_parity
    PROPERTIES
      LABELS "integration;characterization"
      TIMEOUT 300
  )

  add_test(
    NAME integration.isovertex_pass_parity
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/support/check_isovertex_snapshot.py
      --binary $<TARGET_FILE:vdc-del>
      --fixture-dir ${CMAKE_CURRENT_SOURCE_DIR}/fixtures
      --golden ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/isovertex_resolution/legacy_hashes.json
  )
  set_tests_properties(
    integration.isovertex_pass_parity
    PROPERTIES
      LABELS "integration;characterization"
      TIMEOUT 300
  )

  add_test(
    NAME integration.mesh_io_parity
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/support/check_mesh_io_snapshot.py
      --binary $<TARGET_FILE:vdc-del>
      --fixture-dir ${CMAKE_CURRENT_SOURCE_DIR}/fixtures
      --manifest ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/mesh_io/legacy_hashes.json
  )
  set_tests_properties(
    integration.mesh_io_parity
    PROPERTIES
      LABELS "integration;characterization"
      TIMEOUT 300
  )

  add_test(
    NAME integration.timing_report_compat
    COMMAND
      ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/support/check_timing_report.py
      --binary $<TARGET_FILE:vdc-del>
      --fixture ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/sphere_float_gzip.nrrd
  )
  set_tests_properties(
    integration.timing_report_compat
    PROPERTIES
      LABELS "integration;characterization"
      TIMEOUT 300
  )

  add_test(
    NAME characterization.generated
    COMMAND
      ${Python3_EXECUTABLE}
      ${PROJECT_SOURCE_DIR}/scripts/run_regression.py
      characterize
      --binary $<TARGET_FILE:vdc-del>
      --fixture-dir ${CMAKE_CURRENT_SOURCE_DIR}/fixtures
      --output-dir ${CMAKE_CURRENT_BINARY_DIR}/characterization
  )
  set_tests_properties(
    characterization.generated
    PROPERTIES
      LABELS characterization
      TIMEOUT 300
  )

  if(VDC_ENABLE_LOCAL_DATA_TESTS)
    if(NOT IS_DIRECTORY "${VDC_LOCAL_DATA_DIR}")
      message(FATAL_ERROR
        "VDC_ENABLE_LOCAL_DATA_TESTS requires VDC_LOCAL_DATA_DIR: ${VDC_LOCAL_DATA_DIR}"
      )
    endif()
    if(NOT EXISTS "${VDC_LOCAL_IJKMESHINFO}" OR IS_DIRECTORY "${VDC_LOCAL_IJKMESHINFO}")
      message(FATAL_ERROR
        "VDC_ENABLE_LOCAL_DATA_TESTS requires VDC_LOCAL_IJKMESHINFO: "
        "${VDC_LOCAL_IJKMESHINFO}"
      )
    endif()
    if(VDC_LOCAL_BASELINE_REPORT STREQUAL "")
      message(FATAL_ERROR
        "VDC_ENABLE_LOCAL_DATA_TESTS requires VDC_LOCAL_BASELINE_REPORT"
      )
    endif()
    set(vdc_local_baseline_json "${VDC_LOCAL_BASELINE_REPORT}")
    if(IS_DIRECTORY "${vdc_local_baseline_json}")
      string(APPEND vdc_local_baseline_json "/report.json")
    endif()
    if(NOT EXISTS "${vdc_local_baseline_json}")
      message(FATAL_ERROR
        "VDC_LOCAL_BASELINE_REPORT has no report.json: ${VDC_LOCAL_BASELINE_REPORT}"
      )
    endif()
    if(VDC_LOCAL_DATA_CASES STREQUAL "")
      message(FATAL_ERROR "VDC_ENABLE_LOCAL_DATA_TESTS requires VDC_LOCAL_DATA_CASES")
    endif()
    set(vdc_local_case_arguments)
    foreach(vdc_local_case IN LISTS VDC_LOCAL_DATA_CASES)
      list(APPEND vdc_local_case_arguments --case "${vdc_local_case}")
    endforeach()

    set(vdc_local_candidate_dir "${CMAKE_CURRENT_BINARY_DIR}/local-data-candidate")
    add_test(
      NAME characterization.local_data
      COMMAND
        ${Python3_EXECUTABLE}
        ${PROJECT_SOURCE_DIR}/scripts/run_benchmarks.py
        datasets
        --binary $<TARGET_FILE:vdc-del>
        --data-dir ${VDC_LOCAL_DATA_DIR}
        --ijkmeshinfo ${VDC_LOCAL_IJKMESHINFO}
        ${vdc_local_case_arguments}
        --configuration default
        --jobs 1
        --repetitions 3
        --quality-policy record
        --keep-meshes
        --output-dir ${vdc_local_candidate_dir}
    )
    set_tests_properties(
      characterization.local_data
      PROPERTIES
        LABELS "characterization;local-data"
        TIMEOUT 1800
    )

    add_test(
      NAME characterization.local_data_compare
      COMMAND
        ${Python3_EXECUTABLE}
        ${PROJECT_SOURCE_DIR}/scripts/run_benchmarks.py
        compare
        --baseline ${VDC_LOCAL_BASELINE_REPORT}
        --candidate ${vdc_local_candidate_dir}
        --max-regression-percent 10
        --ignore-phase-regressions
        --meshdist $<TARGET_FILE:vdc-meshdist>
        --require-mesh-distance
        --output-dir ${CMAKE_CURRENT_BINARY_DIR}/local-data-comparison
    )
    set_tests_properties(
      characterization.local_data_compare
      PROPERTIES
        DEPENDS characterization.local_data
        LABELS "characterization;local-data"
        TIMEOUT 1800
    )

    # Trilinear-interpolant reference smoke (Package 13 E4): requires the
    # system `unu` resampler and the local ijkmcube comparison binary; both
    # are optional local tools, so the test registers only when present.
    find_program(VDC_UNU_EXECUTABLE unu)
    set(vdc_local_ijkmcube "${PROJECT_SOURCE_DIR}/tool/ijkmcube")
    if(VDC_UNU_EXECUTABLE AND EXISTS "${vdc_local_ijkmcube}")
      add_test(
        NAME experimental.trilinear_ref_smoke
        COMMAND
          ${Python3_EXECUTABLE}
          ${PROJECT_SOURCE_DIR}/scripts/run_experiments.py
          trilinear-ref
          --binary $<TARGET_FILE:vdc-del>
          --meshdist $<TARGET_FILE:vdc-meshdist>
          --unu ${VDC_UNU_EXECUTABLE}
          --ijkmcube ${vdc_local_ijkmcube}
          --dataset ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/sphere_float_gzip.nrrd
          --isovalue 2
          --factor 3
          --max-hausdorff 1.5
          --output-dir ${CMAKE_CURRENT_BINARY_DIR}/trilinear-ref-smoke
      )
      set_tests_properties(
        experimental.trilinear_ref_smoke
        PROPERTIES
          LABELS "experimental;local-data"
          TIMEOUT 300
      )
    endif()
  endif()
endif()
