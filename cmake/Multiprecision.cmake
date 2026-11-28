# Multiprecision dependencies for the coefficient generators and tests.
# Rgesv uses MPLAPACK's C++ mpreal type, so look for mplapack_mpfr and
# mpblas_mpfr under the same prefix as the MPLAPACK headers.
# Set ECEF2GEO_MPLAPACK_ROOT to override the detected installation prefix.
set(ECEF2GEO_MPLAPACK_ROOT "" CACHE PATH "MPLAPACK 2.0.1 installation prefix")
if(ECEF2GEO_MPLAPACK_ROOT)
    set(_mplapack_include "${ECEF2GEO_MPLAPACK_ROOT}/include")
else()
    find_path(_mplapack_include NAMES mplapack/mpreal.h)
endif()
get_filename_component(_mplapack_prefix "${_mplapack_include}" DIRECTORY)
set(_mplapack_library_dirs
        "${_mplapack_prefix}/lib/${CMAKE_LIBRARY_ARCHITECTURE}"
        "${_mplapack_prefix}/lib"
        "${_mplapack_prefix}/lib64")

# Re-search when the installation prefix changes in an existing build directory.
unset(_mplapack_mpfr_library CACHE)
unset(_mpblas_mpfr_library CACHE)
find_library(_mplapack_mpfr_library NAMES mplapack_mpfr PATHS ${_mplapack_library_dirs} NO_DEFAULT_PATH)
find_library(_mpblas_mpfr_library NAMES mpblas_mpfr PATHS ${_mplapack_library_dirs} NO_DEFAULT_PATH)
if(NOT _mplapack_mpfr_library OR NOT _mpblas_mpfr_library
        OR NOT EXISTS "${_mplapack_include}/mplapack/mpreal.h"
        OR NOT EXISTS "${_mplapack_include}/mplapack/mplapack_mpfr.h")
    message(FATAL_ERROR
            "MPLAPACK 2.0.1 headers and MPFR libraries must come from one installation. "
            "Set ECEF2GEO_MPLAPACK_ROOT to its installation prefix.")
endif()

# MPFR and GMP can come from the system. Use the MPLAPACK paths as search hints.
find_path(ECEF2GEO_MPFR_INCLUDE_DIR NAMES mpfr.h HINTS "${_mplapack_include}")
find_path(ECEF2GEO_GMP_INCLUDE_DIR NAMES gmp.h HINTS "${_mplapack_include}")
find_library(ECEF2GEO_MPFR_LIBRARY NAMES mpfr HINTS ${_mplapack_library_dirs})
find_library(ECEF2GEO_GMP_LIBRARY NAMES gmp HINTS ${_mplapack_library_dirs})
if(NOT ECEF2GEO_MPFR_INCLUDE_DIR OR NOT ECEF2GEO_GMP_INCLUDE_DIR
        OR NOT ECEF2GEO_MPFR_LIBRARY OR NOT ECEF2GEO_GMP_LIBRARY)
    message(FATAL_ERROR "MPFR and GMP development headers and libraries are required.")
endif()

add_library(ecef2geo_multiprecision INTERFACE)
target_include_directories(ecef2geo_multiprecision INTERFACE
        "${_mplapack_include}" "${ECEF2GEO_MPFR_INCLUDE_DIR}" "${ECEF2GEO_GMP_INCLUDE_DIR}")
target_link_libraries(ecef2geo_multiprecision INTERFACE
        "${_mplapack_mpfr_library}" "${_mpblas_mpfr_library}"
        "${ECEF2GEO_MPFR_LIBRARY}" "${ECEF2GEO_GMP_LIBRARY}")
