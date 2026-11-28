// Copyright (c) 2024, John-Olof Nilsson
// Distributed under the terms of the BSD 2-Clause License.

/*
 * Polynomial ECEF coordinate (x,y,z) to geodetic coordinate
 * (latitude, longitude, altitude) or (n-vector, altitude) transformation
 * approximations.
 */

#ifndef ECEF2GEO_FOURIER_HPP_
#define ECEF2GEO_FOURIER_HPP_

// Input and output (coordinate) structs.
#include "coordinate_structs.hpp"

// Range-specific generated coefficient components must be included by the
// consumer BEFORE this header (see the explanation in ecef2geo_polynomial.hpp /
// nilsson.hpp / ecef2geo_default.hpp). There is no universal range, so this
// header does not bundle any coefficients.
#if !defined(POINT_TO_ELLIPSE_FOURIER_ptepoly_phi_HPP) || \
    !defined(POINT_TO_ELLIPSE_FOURIER_ptepoly_h_HPP) || \
    !defined(POINT_TO_ELLIPSE_FOURIER_ptepoly_cos_HPP) || \
    !defined(POINT_TO_ELLIPSE_FOURIER_ptepoly_sin_HPP) || \
    !defined(ECEF2GEO_SIGMA2_HPP) || !defined(ECEF2GEO_TAU2_HPP) || \
    !defined(ECEF2GEO_PHI_HPP) || !defined(ECEF2GEO_H_HPP) || \
    !defined(ECEF2GEO_SIGMA_HPP) || !defined(ECEF2GEO_TAU_HPP)
#error "ecef2geo: include the generated Fourier coefficient headers (ptepoly_*.hpp, phi.hpp, h.hpp, sigma.hpp, tau.hpp) before <ecef2geo/ecef2geo_fourier.hpp>. There is no universal range. See nilsson.hpp / ecef2geo_default.hpp."
#endif

// The current n-vector/altitude Fourier method needs no arcsin/arctan, so the
// trigonometric approximations are not included. Kept commented out because the
// planned lla (latitude/longitude) Fourier approximations will need them.
//#include "ecef2geo_trigonometric.hpp"

#include <cmath>  // std::copysign, std::sqrt

namespace ecef2geo {

/** ECEF to n-vector and altitude via the point-to-ellipse Fourier series.
 *
 * Transforms ECEF coordinates (x, y, z) to the geodetic n-vector and
 * ellipsoidal altitude. The point-to-ellipse Fourier series is evaluated
 * directly as truncated power-series polynomials (the ptepoly_* components):
 *
 * Nilsson, J.-O. Point-to-ellipse Fourier series. doi:
 * https://doi.org/10.48550/arXiv.2507.08807
 *
 * The geocentric radius p = |ecef| gives the altitude (h = p + a height
 * correction), and t = z / p (the sine of the geocentric latitude) drives the
 * latitude-dependent series. The template orders trade accuracy for speed.
 *
 * @paramt L Degree of the sigma/tau correction polynomials.
 * @paramt N Number of Fourier coefficients of the latitude (phi) series.
 * @paramt M Order of the radial (altitude) dependency of the phi series.
 * @paramt Nh Number of Fourier coefficients of the height (h) series.
 * @paramt Mh Order of the radial dependency of the height series.
 * @param ecef {x, y, z}
 * @return {n-vector, altitude}
 */
template<int L, int N, int M, int Nh, int Mh, class T = double>
static nva_t<T> ecef2nvaf(xyz_t<T> ecef) {
	using std::sqrt;
	T &x = ecef.x;
	T &y = ecef.y;
	T &z = ecef.z;

	T p = sqrt(x * x + y * y + z * z);
	T rho_inv = T(1) / p;
	T t = z * rho_inv;
	T t2 = t * t;
	T h = p + ecef2geo::priv::ptepoly_h<Nh,Mh>(rho_inv, t2);
	T w = ecef2geo::priv::ptepoly_phi<N,M>(rho_inv, t2);
	T de = t2 * (T(1) - t2) * w * w;
	T si = pteseries::priv::sigma<L>(de);
	T ta = pteseries::priv::tau<L>(w, de);
	T inv_p_rho = (si - t2 * ta) * rho_inv;
	T t_eta = t * (si + (T(1) - t2) * ta);
	return {{x * inv_p_rho, y * inv_p_rho, t_eta}, h};
}

/** ECEF to n-vector and altitude via minimax point-to-ellipse approximations.
 *
 * Same transformation and algorithm as ecef2nvaf(), but the point-to-ellipse
 * Fourier series coefficients and the sigma/tau corrections are replaced by
 * minimax polynomial approximations (the phi/h and sigma/tau components),
 * combining the point-to-ellipse Fourier series
 *
 * Nilsson, J.-O. Point-to-ellipse Fourier series. doi:
 * https://doi.org/10.48550/arXiv.2507.08807
 *
 * with the minimax polynomial approach of
 *
 * Nilsson, J.-O. Minimax polynomial ECEF to geodetic coordinate transformation
 * approximations. doi: https://doi.org/10.48550/arXiv.2405.06572
 *
 * For the same template orders this generally gives a smaller worst-case error
 * over the supported altitude range than the truncated series of ecef2nvaf().
 *
 * @paramt L Degree of the sigma/tau minimax correction polynomials.
 * @paramt N Number of Fourier coefficients of the latitude (phi) series.
 * @paramt M Order of the radial (altitude) dependency of the phi series.
 * @paramt Nh Number of Fourier coefficients of the height (h) series.
 * @paramt Mh Order of the radial dependency of the height series.
 * @param ecef {x, y, z}
 * @return {n-vector, altitude}
 */
template<int L, int N, int M, int Nh, int Mh, class T = double>
static nva_t<T> ecef2nvaf2(xyz_t<T> ecef) {
	using std::sqrt;
	T &x = ecef.x;
	T &y = ecef.y;
	T &z = ecef.z;

	T p = sqrt(x * x + y * y + z * z);
	T rho_inv = T(1) / p;
	T t = z * rho_inv;
	T t2 = t * t;
	T h = p + ecef2geo::priv::h<Nh,Mh>(rho_inv, t2);
	T w = ecef2geo::priv::phi<N,M>(rho_inv, t2);
	T de = t2 * (T(1) - t2) * w * w;
	T si = priv::sigma<L>(de);  // Minimax versions.
	T ta = priv::tau<L>(w, de);  // Minimax versions.
	T inv_p_rho = (si - t2 * ta) * rho_inv;
	T t_eta = t * (si + (T(1) - t2) * ta);
	return {{x * inv_p_rho, y * inv_p_rho, t_eta}, h};
}

}  // namespace

#endif // ECEF2GEO_FOURIER_HPP_
