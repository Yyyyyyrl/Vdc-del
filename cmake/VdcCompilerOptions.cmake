function(vdc_configure_target target_name)
  target_compile_features(${target_name} PUBLIC cxx_std_17)

  # CMake 4.1+ can leave the standard configuration flags empty for
  # AppleClang. Backfill them per project target so dependencies brought in by
  # FetchContent are not affected by project compiler policy.
  if(CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    if(CMAKE_CXX_FLAGS_RELEASE STREQUAL "")
      target_compile_options(${target_name} PRIVATE "$<$<CONFIG:Release>:-O3>")
      target_compile_definitions(${target_name} PRIVATE "$<$<CONFIG:Release>:NDEBUG>")
    endif()
    if(CMAKE_CXX_FLAGS_RELWITHDEBINFO STREQUAL "")
      target_compile_options(${target_name} PRIVATE "$<$<CONFIG:RelWithDebInfo>:-O2;-g>")
      target_compile_definitions(${target_name} PRIVATE "$<$<CONFIG:RelWithDebInfo>:NDEBUG>")
    endif()
    if(CMAKE_CXX_FLAGS_MINSIZEREL STREQUAL "")
      target_compile_options(${target_name} PRIVATE "$<$<CONFIG:MinSizeRel>:-Os>")
      target_compile_definitions(${target_name} PRIVATE "$<$<CONFIG:MinSizeRel>:NDEBUG>")
    endif()
    if(CMAKE_CXX_FLAGS_DEBUG STREQUAL "")
      target_compile_options(${target_name} PRIVATE "$<$<CONFIG:Debug>:-g>")
    endif()
  endif()

  if(VDC_ENABLE_WARNINGS)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
      target_compile_options(${target_name} PRIVATE
        -Wall
        -Wextra
        -Wpedantic
        -Wconversion
        -Wshadow
      )
      if(VDC_ENABLE_WARNINGS_AS_ERRORS)
        target_compile_options(${target_name} PRIVATE -Werror)
      endif()
    elseif(MSVC)
      target_compile_options(${target_name} PRIVATE /W4)
      if(VDC_ENABLE_WARNINGS_AS_ERRORS)
        target_compile_options(${target_name} PRIVATE /WX)
      endif()
    endif()
  endif()

  if(VDC_ENABLE_SANITIZERS)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
      target_compile_options(${target_name} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
      target_link_options(${target_name} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    else()
      message(FATAL_ERROR "VDC_ENABLE_SANITIZERS is supported only with Clang-family and GNU compilers")
    endif()
  endif()
endfunction()
