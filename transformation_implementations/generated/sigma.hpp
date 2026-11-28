/*
 * Generated. DO NOT EDIT.
 */

#ifndef ECEF2GEO_SIGMA_HPP
#define ECEF2GEO_SIGMA_HPP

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
constexpr double SIGMA_H_MIN = -5.00000000000000000e+03;
constexpr double SIGMA_H_MAX = 1.00000000000000000e+05;
constexpr double SIGMA_DELTA_MIN = 0.00000000000000000e+00;
constexpr double SIGMA_DELTA_MAX = 1.1334967451904289e-05;

namespace priv {

/** Minimax approximations of sigma.
 *
 * For details see:
 * Nilsson, J.-O. Minimax polynomial ECEF to geodetic coordinate transformation
 * approximations. doi: https://doi.org/10.48550/arXiv.2405.06572
 *
 * @paramt L Total degree of the multiplicative polynomial correction.
 * @param d (phi-phi_c)^2.
 * @return Minimax approximation of sigma.
 */
template<int L> struct sigma_evaluator;
template<int L, class T = double>
inline T sigma(T d) { return sigma_evaluator<L>::eval(d); }
template<> struct sigma_evaluator<0> { template<class T> static T eval(T d) { return POLY_C(T, 9.9999716626081372056504142484863765981303549914918708413182847761124833825980588354486423849375744982381619399620640304471645082104439585944348731010052321868317171116302688460564240813255310058593750000000000000000000000000000000000000000000000000000e-01); } };
template<> struct sigma_evaluator<1> { template<class T> static T eval(T d) { return POLY_C(T, 9.9999716626081372056504142484863765981303549914918708413182847761124833825980588354486423849375744982381619399620640304471645082104439585944348731010052321868317171116302688460564240813255310058593750000000000000000000000000000000000000000000000000000e-01); } };
template<> struct sigma_evaluator<2> { template<class T> static T eval(T d) { return POLY_C(T, 9.9999999999933082596708815514847959945226834299910839884788580e-01) + POLY_C(T, -4.9999952770986795046174517120831439676879728740429894941809600e-01) * d; } };
template<> struct sigma_evaluator<3> { template<class T> static T eval(T d) { return POLY_C(T, 9.9999999999933082596708815514847959945226834299910839884788580e-01) + POLY_C(T, -4.9999952770986795046174517120831439676879728740429894941809600e-01) * d; } };
template<> struct sigma_evaluator<4> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 9.9999999999999999993679110741824986110638966974860578058755405e-01) + POLY_C(T, -4.9999999999989962387204437814759537375661364272832070458798156e-01) * d + POLY_C(T, 4.1666643052156917969537030722671744801130288495357627061810333e-02) * d2; } };
template<> struct sigma_evaluator<5> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 9.9999999999999999993679110741824986110638966974860578058755405e-01) + POLY_C(T, -4.9999999999989962387204437814759537375661364272832070458798156e-01) * d + POLY_C(T, 4.1666643052156917969537030722671744801130288495357627061810333e-02) * d2; } };
template<> struct sigma_evaluator<6> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 9.9999999999999999999999999680146962251383101565377675976444045e-01) + POLY_C(T, -4.9999999999999999999097015710502258463474852476492368085550961e-01) * d + (POLY_C(T, 4.1666666666662683486620136233846961880101920214539803793628346e-02) + POLY_C(T, -1.3888883266386210425756254194950366727847108533178519838323942e-03) * d) * d2; } };
template<> struct sigma_evaluator<7> { template<class T> static T eval(T d) { T d2 = d * d; return POLY_C(T, 9.9999999999999999999999999680146962251383101565377675976444045e-01) + POLY_C(T, -4.9999999999999999999097015710502258463474852476492368085550961e-01) * d + (POLY_C(T, 4.1666666666662683486620136233846961880101920214539803793628346e-02) + POLY_C(T, -1.3888883266386210425756254194950366727847108533178519838323942e-03) * d) * d2; } };

}  // namespace ecef2geo
}  // namespace priv

#undef POLY_C

#endif // ECEF2GEO_SIGMA_HPP
