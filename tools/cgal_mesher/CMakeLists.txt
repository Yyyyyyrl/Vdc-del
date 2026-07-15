if(NOT TARGET vdc_core OR NOT TARGET vdc_io OR NOT TARGET CGAL::CGAL)
  message(FATAL_ERROR "The CGAL mesher requires vdc_core, vdc_io, and CGAL::CGAL")
endif()

add_library(vdc_cgal_mesher STATIC cgal_mesher.cpp)
target_include_directories(vdc_cgal_mesher
  PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}"
)
target_link_libraries(vdc_cgal_mesher
  PUBLIC
    vdc_core
  PRIVATE
    CGAL::CGAL
)
vdc_configure_target(vdc_cgal_mesher)

add_executable(vdc-cgal-mesher main.cpp)
target_link_libraries(vdc-cgal-mesher
  PRIVATE
    vdc_cgal_mesher
    vdc_io
)
vdc_configure_target(vdc-cgal-mesher)
