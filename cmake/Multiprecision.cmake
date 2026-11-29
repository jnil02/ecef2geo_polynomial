# Multiprecision dependencies for the coefficient generators and tests.
find_path(ECEF2GEO_MPREAL_INCLUDE_DIR NAMES mpreal.h)
find_path(ECEF2GEO_MPFR_INCLUDE_DIR NAMES mpfr.h)
find_path(ECEF2GEO_GMP_INCLUDE_DIR NAMES gmp.h)
find_library(ECEF2GEO_MPFR_LIBRARY NAMES mpfr)
find_library(ECEF2GEO_GMP_LIBRARY NAMES gmp)
if(NOT ECEF2GEO_MPREAL_INCLUDE_DIR OR NOT ECEF2GEO_MPFR_INCLUDE_DIR
        OR NOT ECEF2GEO_GMP_INCLUDE_DIR OR NOT ECEF2GEO_MPFR_LIBRARY OR NOT ECEF2GEO_GMP_LIBRARY)
    message(FATAL_ERROR "MPFR C++ (mpreal.h), MPFR and GMP development files are required. "
            "Set CMAKE_PREFIX_PATH for non-standard installations.")
endif()

add_library(ecef2geo_multiprecision INTERFACE)
target_include_directories(ecef2geo_multiprecision INTERFACE
        "${ECEF2GEO_MPREAL_INCLUDE_DIR}" "${ECEF2GEO_MPFR_INCLUDE_DIR}" "${ECEF2GEO_GMP_INCLUDE_DIR}")
target_link_libraries(ecef2geo_multiprecision INTERFACE
        "${ECEF2GEO_MPFR_LIBRARY}" "${ECEF2GEO_GMP_LIBRARY}")
