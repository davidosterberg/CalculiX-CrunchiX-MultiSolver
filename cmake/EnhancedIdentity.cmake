# Distribution identity only: keep numerical features independent of this file.
set(CCX_PRODUCT_NAME "CalculiX Enhanced" CACHE STRING "Distribution display name")
set(CCX_PRODUCT_VERSION "0.1.0-dev" CACHE STRING "Distribution version (not the upstream version)")
set(CCX_EXECUTABLE_NAME "ccx_enh" CACHE STRING "Distribution executable basename")
if(NOT CCX_EXECUTABLE_NAME MATCHES "^[A-Za-z0-9_+-]+$")
    message(FATAL_ERROR "CCX_EXECUTABLE_NAME must be a basename containing letters, digits, _, + or -")
endif()

find_package(Git QUIET)
set(CCX_IDENTITY_SOLVERS "${_ccx_solvers_csv}")
set(CCX_IDENTITY_DEFAULT_SOLVER "${_ccx_default_solver}")
set(CCX_IDENTITY_C_COMPILER "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}")
set(CCX_IDENTITY_FORTRAN_COMPILER "${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION}")
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/IdentitySettings.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/generated/IdentitySettings.cmake" @ONLY)

# Run on every build, not only configuration: commits and dirty state can
# change without any CMake input changing. Unchanged content keeps its mtime.
add_custom_target(ccx_identity_metadata
    COMMAND "${CMAKE_COMMAND}"
        "-DSETTINGS=${CMAKE_CURRENT_BINARY_DIR}/generated/IdentitySettings.cmake"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/WriteIdentity.cmake"
    BYPRODUCTS "${CMAKE_CURRENT_BINARY_DIR}/generated/ccx_build_identity.h"
    VERBATIM)
add_dependencies(CalculiX_lib ccx_identity_metadata)
target_include_directories(CalculiX_lib PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
set_property(SOURCE src/ccx_identity.c APPEND PROPERTY COMPILE_DEFINITIONS CCX_HAVE_BUILD_IDENTITY)

# Preserve the historical target and binary as compatibility entry points.
set_target_properties(CalculiX PROPERTIES OUTPUT_NAME "${CCX_EXECUTABLE_NAME}")
if(NOT CCX_EXECUTABLE_NAME STREQUAL "CalculiX")
    add_custom_command(TARGET CalculiX POST_BUILD
        COMMAND "${CMAKE_COMMAND}" -E copy_if_different "$<TARGET_FILE:CalculiX>"
            "$<TARGET_FILE_DIR:CalculiX>/CalculiX${CMAKE_EXECUTABLE_SUFFIX}"
        VERBATIM)
endif()
