// Copyright (c) 2024, John-Olof Nilsson
// Distributed under the terms of the BSD 2-Clause License.

/*
 * Simple structs used for representing ECEF and geodetic coordinates.
 */

#ifndef COORDINATE_STRUCTS_HPP
#define COORDINATE_STRUCTS_HPP

template<class T = double>
struct xyz_t {
    T x;
    T y;
    T z;
};

template<class T = double>
struct nva_t {
    xyz_t<T> n;
    T alt;
};

template<class T = double>
struct lla_t {
    T lat;
    T lon;
    T alt;
};

using xyz = xyz_t<double>;
using nva = nva_t<double>;
using lla = lla_t<double>;

#endif // COORDINATE_STRUCTS_HPP
