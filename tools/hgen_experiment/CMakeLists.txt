execute_process(
  COMMAND git -C "${HGEN_ROOT}" rev-parse HEAD
  OUTPUT_VARIABLE VDC_HGEN_REVISION
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET
  RESULT_VARIABLE VDC_HGEN_REVISION_RESULT
)
if(NOT VDC_HGEN_REVISION_RESULT EQUAL 0 OR VDC_HGEN_REVISION STREQUAL "")
  set(VDC_HGEN_REVISION "unknown")
endif()

add_library(vdc_hgen_adapter STATIC hgen_field_source.cpp)
target_include_directories(vdc_hgen_adapter PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(vdc_hgen_adapter SYSTEM PRIVATE "${HGEN_ROOT}/include")
target_link_libraries(vdc_hgen_adapter PUBLIC vdc_pipeline)
vdc_configure_target(vdc_hgen_adapter)
# HGen is a read-only external template dependency. Its current headers emit
# these warnings at the VDC adapter's instantiation sites; suppress only those
# external diagnostics while retaining the project's normal -Werror policy.
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
  target_compile_options(vdc_hgen_adapter PRIVATE
    -Wno-implicit-int-float-conversion
    -Wno-shadow
    -Wno-shorten-64-to-32
    -Wno-sign-compare
    -Wno-sign-conversion
    -Wno-unused-variable
  )
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(vdc_hgen_adapter PRIVATE
    -Wno-conversion
    -Wno-shadow
    -Wno-sign-compare
    -Wno-sign-conversion
    -Wno-unused-variable
  )
endif()

add_executable(vdc-hgen-experiment hgen_experiment.cpp)
target_compile_definitions(vdc-hgen-experiment PRIVATE
  VDC_HGEN_REVISION="${VDC_HGEN_REVISION}"
)
target_link_libraries(vdc-hgen-experiment PRIVATE vdc_hgen_adapter vdc_io)
vdc_configure_target(vdc-hgen-experiment)
