#[=======================================================================[.rst:
FindTeem
--------

Find the Teem headers and library and provide the imported target
``Teem::Teem``. ``TEEM_ROOT`` is used only as an optional search hint.
#]=======================================================================]

find_path(Teem_INCLUDE_DIR
  NAMES teem/nrrd.h teem/ten.h
  HINTS "${TEEM_ROOT}"
  PATH_SUFFIXES include
  DOC "Directory containing Teem headers"
)

find_library(Teem_LIBRARY
  NAMES teem
  HINTS "${TEEM_ROOT}"
  PATH_SUFFIXES lib lib64
  DOC "Teem library"
)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Teem REQUIRED_VARS Teem_INCLUDE_DIR Teem_LIBRARY)

if(Teem_FOUND)
  if(NOT EXISTS "${Teem_INCLUDE_DIR}/teem/nrrd.h")
    message(FATAL_ERROR "Teem include directory does not contain teem/nrrd.h: ${Teem_INCLUDE_DIR}")
  endif()
  if(NOT EXISTS "${Teem_LIBRARY}")
    message(FATAL_ERROR "Teem library does not exist: ${Teem_LIBRARY}")
  endif()

  if(NOT TARGET Teem::Teem)
    add_library(Teem::Teem UNKNOWN IMPORTED)
    set_target_properties(Teem::Teem PROPERTIES
      IMPORTED_LOCATION "${Teem_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${Teem_INCLUDE_DIR}"
    )

    # Shared Teem carries its own dependency metadata. Static Teem needs zlib
    # exposed transitively for gzip-compressed NRRD support.
    if(Teem_LIBRARY MATCHES "\\.a$")
      find_package(ZLIB REQUIRED)
      set_property(TARGET Teem::Teem APPEND PROPERTY INTERFACE_LINK_LIBRARIES ZLIB::ZLIB)
    endif()
  endif()
endif()

mark_as_advanced(Teem_INCLUDE_DIR Teem_LIBRARY)
