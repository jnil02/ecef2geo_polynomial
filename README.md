
# Minimax polynomial ECEF to geodetic coordinate transformation approximations

This repository contains transformation implementations and related coefficient
computations and polynomial evaluation code generation for:

<b>Nilsson, J.-O. Minimax polynomial ECEF to geodetic coordinate transformation 
approximations. doi:
[https://doi.org/10.48550/arXiv.2405.06572](https://doi.org/10.48550/arXiv.2405.06572)
arXiv: 2405.06572 [physics.geo-ph]</b>

<i>Note, a copy of the article is found here in the repo,
[2405.06572v2.pdf](2405.06572v2.pdf).</i>

<i>Note, the presented ECEF to geodetic coordinate transformation are not 
suitable for all use-cases -- no transformation method is! The 
transformation approximations can give you unprecedented performance but are 
only valid for a preselected altitude range. Do study the article to 
understand what the pros and cons are for different methods! Mileage may vary!
</i>

The clock cycle count vs maximum error within the altitude range [-5000,
100000]m for <i>lla</i> (latitude, longitude and altitude) and <i>nva</i> 
(n-vector, altitude) transformations for different polynomial orders (grey), 
i.e. template arguments, and for a large set of methods found in the 
literature (black) are shown below. (Plots adapted, non-vector graphic, from 
the article.) This gives a hint of what is achievable with this project. 
However, again, mileage may vary!

![Maximum Euclidean error lla](euclidean_lla.png)
![Maximum Euclidean error lla](euclidean_nva.png)
<!---
<img src="euclidean_lla.png" width="400" /><img src="euclidean_nva.png" width="400" />
-->

The transformation implementations are header-only. They are range-agnostic in
the sense that the range-specific polynomial coefficients are kept separate --
there is no universal approximation -- and are supplied by the consumer rather
than bundled with the transformations. A pregenerated coefficient set for the
altitude range [-5000,100000]m is provided (and checked in) so the
transformations can be used without running the coefficient computations. See
the Installation and usage section below. In contrast, the coefficient
computations and the code generation are provided as a set of mains which have
to be linked with multiple other libraries, see dependencies section below. The
dependencies mean that the code generation essentially requires Unix/Linux.

This project also contains some components of general usefulness such as a 
basic multiprecision Remez algorithm implementation and C-code generation for 
different polynomial evaluation schema, e.g. Estrin, Horner, Horner-2, etc.

## Transformation approximation implementations

The transformation approximation implementations are found in the header 
file [ecef2geo_polynomial.hpp](transformation_implementations/ecef2geo_polynomial.hpp).
They are used by including it -- together with a set of range-specific 
coefficients (see Installation and usage below) -- and specifying polynomial 
degrees as template arguments. The quickest way to try them is to include 
[ecef2geo_default.hpp](transformation_implementations/ecef2geo_default.hpp), 
which bundles the transformations with the checked-in [-5000,100000]m 
coefficient set. For example, a fast and coarse ECEF to geodetic transformation 
is performed with
```c++
#define _USE_MATH_DEFINES
#include <cmath>  // M_PI
#include <cstdio>  // printf
#include "ecef2geo_default.hpp"  // Transformations + the checked-in [-5000,100000]m coefficients.
int main() {
    xyz ecef = {303009.485, 5636118.439, 2979293.768};  // Mount Everest.
    lla geo = ecef2geo::ecef2lla_asina<2,1,2,0,7,8>(ecef);  // Max error ~0.41m.
    printf("%.6f, %.6f, %.1f\n", 180./M_PI*geo.lat, 180./M_PI*geo.lon, geo.alt);
    return 0;
}
```
giving the coordinate of the peak of Mount Everest as
```
 27.986071, 86.922621, 8847.6
```

### Working precision

The scalar type `T` follows the polynomial orders as the last template
argument and defaults to `double`. The existing `xyz`, `lla`, and `nva` names
denote the double versions. Pass an `xyz_t<T>` to deduce the scalar type.

```c++
xyz_t<float> ecef{303009.485f, 5636118.439f, 2979293.768f};
lla_t<float> geo = ecef2geo::ecef2lla_asina<2,1,2,0,7,8>(ecef);
```

For MPFR C++, include its `mpreal` header and link MPFR and GMP. Set the
wrapper's default working precision before constructing the input and calling
the approximation. For example, with the MPFR C++ wrapper (`<mpreal.h>`):

```c++
using mpfr::mpreal;
mpreal::set_default_prec(80);
xyz_t<mpreal> ecef{mpreal("303009.485"), mpreal("5636118.439"), mpreal("2979293.768")};
lla_t<mpreal> geo = ecef2geo::ecef2lla_asina<2,1,2,0,7,8>(ecef);
```

The legacy MPLAPACK wrapper (`<mplapack/mpreal.h>`) uses
`mpreal::default_prec = 80` and also requires its MPFR support library
(`mpblas_mpfr` in MPLAPACK 2.0.1). Use one wrapper throughout the program.
Each generated polynomial order has one evaluation body and one decimal
literal per coefficient. The literals round-trip the MPFR coefficients at
their source precision. `mpreal` parses them at the current working precision
on each evaluation. Higher working precision reduces arithmetic rounding,
while the fitted range and polynomial orders still determine approximation
error. Previously generated coefficient sets can still be used with
`double`. Regenerate the complete set for other scalar types.

The transformation implementations depend on the polynomial coefficients 
generated by the remainder of the project (found under the generated folder). 
A pregenerated set resulting from running the coefficient computations as-is, 
i.e. approximations for the altitude range [-5000,100000]m, is provided and 
checked in, so the implementations are usable without getting the more complex 
coefficient computations to run. How to install the transformations and supply 
these coefficients to your own project is described next.

The user still has to select polynomial orders, i.e. the template arguments,
determining the transformation accuracy and speed. The exact trade-off 
between accuracy and speed and the suitable polynomial orders will be 
application specific. The article contains suitable polynomial order 
combinations minimizing Euclidean errors for accuracies from 10<sup>4</sup> 
to 10<sup>-9</sup> meters. These approximations can also be 
seen as the labeled approximations in the plots above.

## Installation and usage

The transformations and the range-specific coefficients are provided and 
installed separately.

**Transformations (header-only, range-agnostic).** Install them as a normal 
header-only CMake package. `ECEF2GEO_BUILD_CODEGEN` defaults to `ON`. Set it
to `OFF` when you only need the library or the checked-in coefficients.
```sh
cmake -S . -B build -DECEF2GEO_BUILD_CODEGEN=OFF
cmake --install build          # optionally: --prefix <dir>
```
A consuming project then uses them via
```cmake
find_package(ecef2geo_polynomial CONFIG REQUIRED)
target_link_libraries(<target> PRIVATE ecef2geo_polynomial::ecef2geo_polynomial)
```
and includes, e.g., `<ecef2geo/ecef2geo_polynomial.hpp>`. Only the
transformation headers are installed. The range-specific coefficients are not.

**Coefficients (range-specific).** Because the approximations are optimized for 
a specific altitude range -- there is no universal set -- the coefficients are 
placed into the consuming project rather than installed system-wide. To copy
the checked-in range of −5,000 to 100,000 m, use the header-only build above
and set its destination.

```sh
cmake -S . -B build -DECEF2GEO_COEF_DEST=/path/to/your/project/coeffs
cmake --build build --target copy_insource_coefficients
```

To optimize a fresh set, configure a separate build directory with the
coefficient computation dependencies installed.

```sh
cmake -S . -B build-codegen -DECEF2GEO_COEF_DEST=/path/to/your/project/coeffs \
      -DECEF2GEO_ALT_LO_LIMIT=-5000 -DECEF2GEO_ALT_HI_LIMIT=100000
cmake --build build-codegen --target generate_coefficients
```
The transformation headers are coefficient-agnostic. The coefficient headers 
must be included *before* them (otherwise a `#error` is raised). See 
[ecef2geo_default.hpp](transformation_implementations/ecef2geo_default.hpp) for 
the include order.

**Quick, no-install option.** Include 
[ecef2geo_default.hpp](transformation_implementations/ecef2geo_default.hpp), 
which bundles the transformations with the checked-in [-5000,100000]m 
coefficients -- handy for trying the library or running the tests without 
installing or provisioning anything.

## Transformation tests

The tests use the checked-in common-range coefficients, the MPLAPACK MPFR
backend, and the Catch2 v2 single header. Build and run them from the repository root.

```sh
cmake -S . -B build-tests -DBUILD_TESTING=ON
cmake --build build-tests --target transformation_tests
(cd build-tests && ctest --output-on-failure)
```

For a nonstandard Catch2 installation, set `ECEF2GEO_CATCH2_INCLUDE_DIR` to the
directory containing `catch.hpp`. The test directory can also be configured
as a standalone project with `cmake -S transformation_tests -B build-tests`.

## Coefficient computations and polynomial evaluation code generation

The coefficient computations and polynomial approximations (C-code generation)
are provided as three mains:
 1. Trigonometric function polynomial approximation, [main_trigonometric.cpp](coefficient_computations/main_trigonometric.cpp).
 2. Additive correction polynomial approximations, [main_additive.cpp](coefficient_computations/main_additive.cpp).
 3. Multiplicative correction polynomial approximations, [main_multiplicative.cpp](coefficient_computations/main_multiplicative.cpp).

For detailed definitions and descriptions of what is actually being computed, 
see the article.

Note, the information about the actual reference, i.e. WGS 84, is built into 
the coefficients. To use a different reference, e.g. GSR 80, the 
corresponding semi-major axis and flattening of the coefficient calculations 
have to be changed and the coefficients regenerated.

Overall settings are found in settings.hpp and specific settings are found in
the respective main file. The settings which would typically be changed are 
the altitude range limits. Each executable generates a set of files in the 
gen-folder. These files contain the respective polynomial approximations. 
Generating all the approximations, up to polynomial degrees required to 
reach numerical precision, takes order of magnitude 10min.

## Dependencies and requirements

The transformation implementations require C++17. For built-in scalar types,
the math functions come from `<cmath>`, including
[std::sqrt](https://en.cppreference.com/w/cpp/numeric/math/sqrt),
[std::copysign](https://en.cppreference.com/w/cpp/numeric/math/copysign),
[std::abs](https://en.cppreference.com/w/cpp/numeric/math/abs), and
[std::signbit](https://en.cppreference.com/w/cpp/numeric/math/signbit).

The coefficient computations have all kinds of std dependencies and depend 
on the following libraries (license in parenthesis):
1. [MPFR](https://www.mpfr.org/) 4.1 (LGPLv3) Basic multi precision number 
   representation.
2. [MPLAPACK](https://github.com/nakatamaho/mplapack) 2.0.1 (2-clause 
   BSD-style license) Supplies the MPFR C++ wrapper and the `Rgesv` solver for
   the additive corrections. Install the headers and both MPFR libraries
   (`mplapack_mpfr` and `mpblas_mpfr`) under one prefix. Set
   `ECEF2GEO_MPLAPACK_ROOT` if CMake does not find that installation.
3. [Sollya](https://www.sollya.org/) 8.0 (CeCILL-C) Remez algorithm 
   implementation used for computing the multiplicative corrections and the 
   trigonometric function approximations.
4. [SymEngine](https://github.com/symengine/symengine) (MIT) Symbolic 
   manipulation for working (building, transforming, extracting coefficients, 
   etc.) with symbolic polynomials.
5. [GMP](LGPLv3) Arithmetic back-end for SymEngine.
6. [TBB](https://github.com/oneapi-src/oneTBB) - Threading Building Blocks 
   (Apache 2.0) Used for parallel execution of coefficient computations. 
   Only to support the C++17 std::execution::par language feature.

The coefficient computations require C++17. The project has so far only been 
built with gcc on Linux.

## License

The project is distributed under the 2-clause BSD license.

Earlier versions had parts distributed under the GPLv3 license due to 
linking with the GNU library GiNaC which was peviously used in place of the 
SymEngine library.

## Contact
john_nil at hotmail period se.