// Distributed under the terms of the BSD 2-Clause License.

#ifndef ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP
#define ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP

// Include before any header that includes mpfr.h directly.
#include <mpreal.h>

namespace multiprecision {

// MPFR C++ uses the MPFR defaults, which are thread-local on a thread-safe build.
inline void set_default_precision(mpfr_prec_t prec) {
	mpfr::mpreal::set_default_prec(prec);
	mpfr::mpreal::set_default_rnd(MPFR_RNDN);
}

inline mpfr_ptr data(mpfr::mpreal &value) {
	return value.mpfr_ptr();
}

} // namespace multiprecision

#endif // ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP
