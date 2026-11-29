// Distributed under the terms of the BSD 2-Clause License.

#ifndef ECEF2GEO_POLYNOMIAL_SOLVE_MP_HPP
#define ECEF2GEO_POLYNOMIAL_SOLVE_MP_HPP

#include "multiprecision.hpp"

namespace multiprecision {

// Solve a column-major n-by-n system with one right-hand side.
// All entries of a and b must be initialized at prec bits.
// The matrix is used as workspace. On success b holds the solution.
// Return zero on success or the one-based index of a zero pivot.
inline int solve_linear_system(mpfr::mpreal *a, mpfr::mpreal *b, int n, mpfr_prec_t prec) {
	auto entry = [a, n](int row, int col) { return data(a[row + n * col]); };
	mpfr::mpreal factor(0, prec);
	mpfr_ptr work = data(factor);

	for (int k = 0; k < n; ++k) {
		int pivot = k;
		for (int row = k + 1; row < n; ++row)
			if (mpfr_cmpabs(entry(row, k), entry(pivot, k)) > 0)
				pivot = row;
		if (mpfr_zero_p(entry(pivot, k)))
			return k + 1;

		// Earlier columns are no longer used after elimination.
		if (pivot != k) {
			for (int col = k; col < n; ++col)
				mpfr_swap(entry(k, col), entry(pivot, col));
			mpfr_swap(data(b[k]), data(b[pivot]));
		}

		for (int row = k + 1; row < n; ++row) {
			mpfr_div(work, entry(row, k), entry(k, k), MPFR_RNDN);
			mpfr_neg(work, work, MPFR_RNDN);
			for (int col = k + 1; col < n; ++col)
				mpfr_fma(entry(row, col), work, entry(k, col), entry(row, col), MPFR_RNDN);
			mpfr_fma(data(b[row]), work, data(b[k]), data(b[row]), MPFR_RNDN);
		}
	}

	// Back substitution updates the unsolved part of the right-hand side.
	for (int k = n - 1; k >= 0; --k) {
		mpfr_div(data(b[k]), data(b[k]), entry(k, k), MPFR_RNDN);
		mpfr_neg(work, data(b[k]), MPFR_RNDN);
		for (int row = 0; row < k; ++row)
			mpfr_fma(data(b[row]), work, entry(row, k), data(b[row]), MPFR_RNDN);
	}
	return 0;
}

}  // namespace multiprecision

#endif // ECEF2GEO_POLYNOMIAL_SOLVE_MP_HPP
