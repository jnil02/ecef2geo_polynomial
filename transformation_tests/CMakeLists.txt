
# Catch2 unit test build target.
# For testing reference transformations which the polynomial transformation
# generations are based on.

cmake_minimum_required(VERSION 3.12)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(transformation_tests CXX)
    enable_testing()
endif()

if(NOT TARGET ecef2geo_multiprecision)
    include(../cmake/Multiprecision.cmake)
endif()

find_path(ECEF2GEO_CATCH2_INCLUDE_DIR NAMES catch.hpp PATH_SUFFIXES catch2)
if(NOT ECEF2GEO_CATCH2_INCLUDE_DIR)
    message(FATAL_ERROR
            "Transformation tests require the Catch2 v2 single header catch.hpp. "
            "Set ECEF2GEO_CATCH2_INCLUDE_DIR to the directory containing it.")
endif()

set(CMAKE_CXX_STANDARD 17)  # At least 17 required.

add_executable(transformation_tests
        transformation_tests.cpp
        )
target_include_directories(transformation_tests PRIVATE "${ECEF2GEO_CATCH2_INCLUDE_DIR}")
target_link_libraries(transformation_tests PRIVATE ecef2geo_multiprecision)
add_test(NAME transformation_tests COMMAND transformation_tests)
