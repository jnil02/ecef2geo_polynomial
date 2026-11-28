// Distributed under the terms of the BSD 2-Clause License.

#ifndef ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP
#define ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP

#include <mplapack/mpreal.h>

namespace multiprecision {

// The MPLAPACK 2.0.1 copy constructor and scalar assignments use this
// process-wide default. Set it before creating values or starting workers.
inline void set_default_precision(mpfr_prec_t prec) {
	mpfr::mpreal::default_prec = prec;
	mpfr::mpreal::default_rnd = MPFR_RNDN;
}

inline mpfr_ptr data(mpfr::mpreal &value) {
	return static_cast<mpfr_ptr>(value);
}

} // namespace multiprecision

#endif // ECEF2GEO_POLYNOMIAL_MULTIPRECISION_HPP
