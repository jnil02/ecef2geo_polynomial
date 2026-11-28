/*
 * Generated. DO NOT EDIT.
 */

#ifndef ECEF2GEO_TAU_HPP
#define ECEF2GEO_TAU_HPP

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

namespace ecef2geo {

// Minimax approximation ranges.
constexpr double TAU_H_MIN = -5.00000000000000000e+03;
constexpr double TAU_H_MAX = 1.00000000000000000e+05;
constexpr double TAU_DELTA_MIN = 0.00000000000000000e+00;
constexpr double TAU_DELTA_MAX = 1.1334967451904289e-05;

namespace priv {

/** Minimax approximations of tau.
 *
 * Nilsson, J.-O. Minimax polynomial ECEF to geodetic coordinate transformation
 * approximations. doi: https://doi.org/10.48550/arXiv.2405.06572
 *
 * @paramt L Total degree of the multiplicative polynomial correction.
 * @param d (phi-phi_c)^2.
 * @return Minimax approximation of tau.
 */
template<int L> struct tau_evaluator;
template<int L, class T = double>
inline T tau(T w, T d) { return tau_evaluator<L>::eval(w, d); }
template<> struct tau_evaluator<0> { template<class T> static T eval(T w, T d) { return T(0); } };
template<> struct tau_evaluator<1> { template<class T> static T eval(T w, T d) { return w * (POLY_C(T, 9.9999905541991434736116232800306520185641215533507087876263353312448031770181208667613337724354656545901150482502688951328847259366014918708881048897697786052157775671389572380576282739639282226562500000000000000000000000000000000000000000000000000000e-01)); } };
template<> struct tau_evaluator<2> { template<class T> static T eval(T w, T d) { return w * (POLY_C(T, 9.9999905541991434736116232800306520185641215533507087876263353312448031770181208667613337724354656545901150482502688951328847259366014918708881048897697786052157775671389572380576282739639282226562500000000000000000000000000000000000000000000000000000e-01)); } };
template<> struct tau_evaluator<3> { template<class T> static T eval(T w, T d) { return w * (POLY_C(T, 9.999999999998661651717460104852425850949714872230501972478738e-01) + POLY_C(T, -1.666665722086300598188028415249502380923620717094029875324952e-01) * d); } };
template<> struct tau_evaluator<4> { template<class T> static T eval(T w, T d) { return w * (POLY_C(T, 9.999999999998661651717460104852425850949714872230501972478738e-01) + POLY_C(T, -1.666665722086300598188028415249502380923620717094029875324952e-01) * d); } };
template<> struct tau_evaluator<5> { template<class T> static T eval(T w, T d) { T d2 = d * d; return w * (POLY_C(T, 9.9999999999999999999097015739028193733404647864986439012535791e-01) + POLY_C(T, -1.6666666666665232721874088223071879561056166896653286306983747e-01) * d + POLY_C(T, 8.3333299598317573095798753497281951367463375430952117904540964e-03) * d2); } };
template<> struct tau_evaluator<6> { template<class T> static T eval(T w, T d) { T d2 = d * d; return w * (POLY_C(T, 9.9999999999999999999097015739028193733404647864986439012535791e-01) + POLY_C(T, -1.6666666666665232721874088223071879561056166896653286306983747e-01) * d + POLY_C(T, 8.3333299598317573095798753497281951367463375430952117904540964e-03) * d2); } };
template<> struct tau_evaluator<7> { template<class T> static T eval(T w, T d) { T d2 = d * d; return w * (POLY_C(T, 9.9999999999999999999999999964460771548961745163622304003008598e-01) + POLY_C(T, -1.6666666666666666666566335073775352909103242195831374279912239e-01) * d + (POLY_C(T, 8.3333333333328907577528454457865563285217033482193577935655351e-03) + POLY_C(T, -1.9841263594044437336289220339487997546751521189894368461428551e-04) * d) * d2); } };

}  // namespace ecef2geo
}  // namespace priv

#undef POLY_C

#endif // ECEF2GEO_TAU_HPP
