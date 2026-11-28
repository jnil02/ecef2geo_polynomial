/*
 * Generated. DO NOT EDIT.
 */

#ifndef ECEF2GEO_SIGMA2_HPP
#define ECEF2GEO_SIGMA2_HPP

#include <type_traits>

#ifndef ECEF2GEO_COEFFICIENT_VALUE_HPP
#define ECEF2GEO_COEFFICIENT_VALUE_HPP
namespace ecef2geo { namespace priv {
template<class T> constexpr T coefficient_value(double binary64, long double extended, const char *decimal) {
    if constexpr (std::is_same_v<T, double>)
        return binary64;
    else if constexpr (std::is_floating_point_v<T>)
        return static_cast<T>(extended);
    else
        return T(decimal);
}
} }
#endif

// File-local macro. Undefined at the end of this header.
#define POLY_C(T, value) ::ecef2geo::priv::coefficient_value<T>(value, value##L, #value)

namespace pteseries {

namespace priv {

/** Point-to-ellipse Fourier series expansions.
 *
 * Nilsson, J.-O. Point-to-ellipse Fourier series. doi:
 * https://doi.org/10.48550/arXiv.2507.08807
 *
 * @paramt L Total degree of the multiplicative polynomial correction.
 * @param d (phi-phi_c)^2.
 * @return Minimax approximation of sigma.
 */
template<int L> struct sigma_evaluator;
template<int L, class T = double>
inline T sigma(T d) { return sigma_evaluator<L>::eval(d); }
template<> struct sigma_evaluator<0> { template<class T> static T eval(T d) { return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00); } };
template<> struct sigma_evaluator<1> { template<class T> static T eval(T d) { return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00); } };
template<> struct sigma_evaluator<2> { template<class T> static T eval(T d) { return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d; } };
template<> struct sigma_evaluator<3> { template<class T> static T eval(T d) { return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d; } };
template<> struct sigma_evaluator<4> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d + POLY_C(T, 4.1666666666666666666666666666666666666666666666666666666666680e-02) * d2; } };
template<> struct sigma_evaluator<5> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d + POLY_C(T, 4.1666666666666666666666666666666666666666666666666666666666680e-02) * d2; } };
template<> struct sigma_evaluator<6> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d + (POLY_C(T, 4.1666666666666666666666666666666666666666666666666666666666680e-02) + POLY_C(T, -1.3888888888888888888888888888888888888888888888888888888888888e-03) * d) * d2; } };
template<> struct sigma_evaluator<7> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 1.0000000000000000000000000000000000000000000000000000000000000e+00) + POLY_C(T, -5.0000000000000000000000000000000000000000000000000000000000000e-01) * d + (POLY_C(T, 4.1666666666666666666666666666666666666666666666666666666666680e-02) + POLY_C(T, -1.3888888888888888888888888888888888888888888888888888888888888e-03) * d) * d2; } };

}  // namespace pteseries
}  // namespace priv

#undef POLY_C

#endif // ECEF2GEO_SIGMA2_HPP
