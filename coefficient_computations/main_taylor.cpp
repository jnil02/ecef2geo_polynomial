// Copyright (c) 2024, John-Olof Nilsson
// Distributed under the terms of the BSD 2-Clause License.
/*
 * Computes and generates code for minimax multiplicative correction for ECEF
 * to geodetic coordinate transformations. Minimax approximations are computed
 * with Sollya and exported to header files.
 */

#include "multiprecision.hpp"
#include "settings.hpp"
#include "util_eval.hpp"

#include <vector>  // std::vector.
#include <string>  // std::basic_string

using mpfr::mpreal;

// Just to make the code more compact.
using str_vec = std::vector<std::string>;

// Bits of precision for Sollya amd mpfr computations.
constexpr mp_prec_t prec = 200;

static const char *sigma_preamble =
		"/*\n"
		" * Generated. DO NOT EDIT.\n"
		" */\n\n"
		"#ifndef ECEF2GEO_SIGMA2_HPP\n"
		"#define ECEF2GEO_SIGMA2_HPP\n\n"
		ECEF2GEO_TYPED_COEFFICIENTS
		"namespace pteseries {\n\n";
static const char *sigma_proto =
		"namespace priv {\n\n"
		"/** Point-to-ellipse Fourier series expansions.\n"
		" *\n"
		" * Nilsson, J.-O. Point-to-ellipse Fourier series. doi:\n"
		" * https://doi.org/10.48550/arXiv.2507.08807\n"
		" *\n"
		" * @paramt L Total degree of the multiplicative polynomial correction.\n"
		" * @param d (phi-phi_c)^2.\n"
		" * @return Minimax approximation of sigma.\n"
		" */\n";
static const char *sigma_postamble =
		"\n}  // namespace pteseries\n"
		"}  // namespace priv\n"
		"\n#undef POLY_C\n"
		"\n#endif // ECEF2GEO_SIGMA2_HPP\n";

static const char *tau_preamble =
		"/*\n"
		" * Generated. DO NOT EDIT.\n"
		" */\n\n"
		"#ifndef ECEF2GEO_TAU2_HPP\n"
		"#define ECEF2GEO_TAU2_HPP\n\n"
		ECEF2GEO_TYPED_COEFFICIENTS
		"namespace pteseries {\n\n";
static const char *tau_proto =
		"namespace priv {\n\n"
		"/** Point-to-ellipse Fourier series expansions.\n"
		" *\n"
		" * Nilsson, J.-O. Point-to-ellipse Fourier series. doi:\n"
		" * https://doi.org/10.48550/arXiv.2507.08807\n"
		" *\n"
		" * @paramt L Total degree of the multiplicative polynomial correction.\n"
		" * @param d (phi-phi_c)^2.\n"
		" * @return Minimax approximation of tau.\n"
		" */\n";
static const char *tau_postamble =
		"\n}  // namespace pteseries\n"
		"}  // namespace priv\n"
		"\n#undef POLY_C\n"
		"\n#endif // ECEF2GEO_TAU2_HPP\n";

/** Divide one integer by another, rounding towards minus infinity.
 *
 * http://www.microhowto.info/howto/round_towards_minus_infinity_when_dividing_integers_in_c_or_c++.html
 *
 * @param x the dividend
 * @param y the divisor
 * @return the quotient, rounded towards minus infinity
 */
int div_floor(int x, int y) {
	int q = x / y;
	int r = x % y;
	if ((r != 0) && ((r < 0) != (y < 0))) --q;
	return q;
}

/** (-1)^n
 *
 * See
 * https://stackoverflow.com/questions/29110752/what-is-the-correct-way-to-obtain-1n
 *
 * @param n
 * @return
 */
inline long powm1(long n) {
	return 1L - ((n & 1L) << 1);
}

int main(int argc, char** argv) {
	set_codegen_folder_from_args(argc, argv);
	multiprecision::set_default_precision(prec);

	// Open files and write preamble, ranges and protos for the approximations.
	FILE *fp_sig = fopen((CODEGEN_FOLDER + "ptepoly_sigma.hpp").c_str(), "w");
	fprintf(fp_sig, "%s", sigma_preamble);
	fprintf(fp_sig, "%s", sigma_proto);
	print_prototype(fp_sig, "sigma", "int L", "L", "T d", "d");
	FILE *fp_tau = fopen((CODEGEN_FOLDER + "ptepoly_tau.hpp").c_str(), "w");
	fprintf(fp_tau, "%s", tau_preamble);
	fprintf(fp_tau, "%s", tau_proto);
	print_prototype(fp_tau, "tau", "int L", "L", "T w, T d", "w, d");

	// Order of the polynomial approximation, i.e. how many of the terms to use.
	for (int L = 0; L < L_MAX; ++L) {
		// Polynomial terms of the sigma approximation.
		int nr_terms_sigma = L / 2 + 1;
		int nr_terms_tau = div_floor(L - 1, 2) + 1;

		// Generate coefficients.
		str_vec coefs_sigma, coefs_tau;
		for (int l = 0; l < nr_terms_sigma; ++l) {
			mpreal tmp = mpfr::mpreal(powm1(l)) / mpfr::fac_ui(2 * l);
			coefs_sigma.emplace_back(coefficient_literal(multiprecision::data(tmp)));
		}
		for (int l = 0; l < nr_terms_tau; ++l) {
			mpreal tmp = mpfr::mpreal(powm1(l)) / mpfr::fac_ui(2 * l + 1);
			coefs_tau.emplace_back(coefficient_literal(multiprecision::data(tmp)));
		}

		print_evaluator(fp_sig, "sigma", std::to_string(L), "T d",
							  polynomial_body(coefs_sigma, "d"));
		print_evaluator(fp_tau, "tau", std::to_string(L), "T w, T d",
							  nr_terms_tau == 0 ? " return T(0)" : polynomial_body(coefs_tau, "d", "", "w"));

	}
	// Print postamble and close files.
	fprintf(fp_sig, "%s", sigma_postamble);
	fclose(fp_sig);
	fprintf(fp_tau, "%s", tau_postamble);
	fclose(fp_tau);
}