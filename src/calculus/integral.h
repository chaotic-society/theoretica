
///
/// @file integral.h Integral approximation
///

#ifndef THEORETICA_INTEGRATION_H
#define THEORETICA_INTEGRATION_H

#include "../core/constants.h"
#include "../core/function.h"
#include "../polynomial/polynomial.h"
#include "../polynomial/orthogonal.h"
#include "./gauss.h"


namespace theoretica {


	/// Compute the indefinite integral of a polynomial.
	///
	/// @param p The polynomial to integrate
	/// @return The indefinite polynomial integral, with zero constant term.
	template<typename Field = real>
	inline polynomial<Field> integral(const polynomial<Field>& p) {

		if (p.size() == 0)
			return polynomial<Field>({});

		polynomial<Field> P;
		P.resize(p.size() + 1);

		if (P.size() != p.size() + 1) {
			TH_MATH_ERROR("integral(polynomial)", P.size(), MathError::ImpossibleOperation);
			return polynomial<Field>(nan());
		}

		P[0] = Field(0.0);
		for (unsigned int i = 0; i < p.size(); ++i)
			P[i + 1] = p[i] / Field(i + 1);

		return P;
	}


	/// Compute the definite integral of a polynomial over an interval.
	/// In-place calculation with Horner's evaluation scheme is used,
	/// with linear complexity in the coefficients \f$O(n)\f$.
	///
	/// @param p The polynomial to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @return The definite polynomial integral
	inline real integral(const polynomial<real>& p, real a, real b) {

		real P_a = 0.0;
		real P_b = 0.0;

		for (unsigned int i = 0; i < p.size(); ++i) {

			const unsigned int pos = p.size() - i - 1;
			P_a = a * (p[pos] / (pos + 1) + P_a);
			P_b = b * (p[pos] / (pos + 1) + P_b);
		}

		return P_b - P_a;
	}


	/// Approximate the definite integral of an arbitrary function
	/// using the midpoint method.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param steps The number of steps
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral_midpoint(RealFunction f, real a, real b,
		unsigned int steps = CALCULUS_INTEGRAL_STEPS) {

		if(steps == 0) {
			TH_MATH_ERROR("integral_midpoint", steps, MathError::DivByZero);
			return nan();
		}
		
		const real dx = (b - a) / steps;
		real res = 0;

		for (unsigned int i = 0; i < steps; ++i)
			res += f(a + (i + 0.5) * dx);

		return res * dx;
	}


	/// Approximate the definite integral of an arbitrary function
	/// using the trapezoid method.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param steps The number of steps
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral_trapezoid(RealFunction f, real a, real b,
		unsigned int steps = CALCULUS_INTEGRAL_STEPS) {

		if(steps == 0) {
			TH_MATH_ERROR("integral_trapezoid", steps, MathError::DivByZero);
			return nan();
		}
		
		const real dx = (b - a) / steps;
		real res = 0;

		res += 0.5 * (f(a) + f(b));

		for (unsigned int i = 1; i < steps; ++i)
			res += f(a + i * dx);

		return res * dx;
	}


	/// Approximate the definite integral of an arbitrary function
	/// using Simpson's method
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param steps The number of steps (must be even)
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral_simpson(RealFunction f, real a, real b,
		unsigned int steps = CALCULUS_INTEGRAL_STEPS) {

		if (steps == 0) {
			TH_MATH_ERROR("integral_simpson", steps, MathError::DivByZero);
			return nan();
		}

		if (steps % 2 != 0) {
			TH_MATH_ERROR("integral_simpson", steps, MathError::InvalidArgument);
			return nan();
		}
	
		// Sum terms by order of magnitude supposing that
		// f stays at the same order inside the interval,
		// to alleviate truncation errors

		real res = f(a) + f(b);
		const real dx = (b - a) / (real) steps;

		for (unsigned int i = 2; i < steps; i += 2)
			res += 2 * f(a + i * dx);

		for (unsigned int i = 1; i < steps; i += 2)
			res += 4 * f(a + i * dx);

		return res * dx / 3.0;
	}


	/// Approximate the definite integral of an arbitrary function
	/// using Romberg's method to the given tolerance.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param tolerance Convergence tolerance for the algorithm
	/// @param max_iter Maximum number of iterations to perform (defaults to 16)
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral_romberg(
		RealFunction f,
		real a, real b,
		real tolerance = CALCULUS_INTEGRAL_TOL,
		size_t max_iter = 16
	) {

		real T[max_iter][max_iter];

		real h = (b - a);
		T[0][0] = (f(a) + f(b)) * (b - a) / 2.0;

		for (unsigned int j = 1; j < max_iter; ++j) {
			
			h /= 2.0;
			
			// Reuse previous calculations
			T[j][0] = T[j - 1][0] / 2.0;

			for (unsigned int i = 0; i < (uint32_t(1) << (j - 1)); i++) {
				const real x = a + (2 * i + 1) * h;
				T[j][0] += f(x) * h;
			}

			// Richardson extrapolation
			for (unsigned int k = 1; k <= j; ++k) {
				const uint64_t coeff = uint64_t(1) << (2 * k);
				T[j][k] = (coeff * T[j][k - 1] - T[j - 1][k - 1]) / (coeff - 1);
			}

			// Stop the algorithm when the desired precision has been reached
			if(abs(T[j][j] - T[j - 1][j - 1]) < tolerance)
				return T[j][j];
		}

		// Return the best approximation
		return T[max_iter - 1][max_iter - 1];
	}


	/// Use Gaussian quadrature using the given points and weights.
	///
	/// @param f The function to integrate
	/// @param x The points of evaluation
	/// @param w The weights of the linear combination
	template<typename RealFunction>
	inline real integral_gauss(
		RealFunction f, const std::vector<real>& x, const std::vector<real>& w) {

		if(x.size() != w.size()) {
			TH_MATH_ERROR("integral_gauss", x.size(), MathError::InvalidArgument);
			return nan();
		}

		real res = 0;

		for (int i = 0; i < x.size(); ++i)
			res += w[i] * f(x[i]);

		return res;
	}


	/// Use Gaussian quadrature using the given points and weights.
	///
	/// @param f The function to integrate
	/// @param x The points of evaluation
	/// @param w The weights of the linear combination
	/// @param n The number of points used
	template<typename RealFunction>
	inline real integral_gauss(
		RealFunction f, real* x, real* w, unsigned int n) {

		real res = 0;

		for (unsigned int i = 0; i < n; ++i)
			res += w[i] * f(x[i]);

		return res;
	}


	/// Use Gaussian quadrature using the given points and weights.
	///
	/// @param f The function to integrate
	/// @param x The points of evaluation
	/// @param w The weights of the linear combination
	/// @param n The number of points used
	/// @param Winv The inverse of the weight function
	template<typename RealFunction>
	inline real integral_gauss(
		RealFunction f, real* x, real* w, unsigned int n,
		real_function Winv) {

		real res = 0;

		for (unsigned int i = 0; i < n; ++i)
			res += w[i] * f(x[i]) * Winv(x[i]);

		return res;
	}


	/// Use Gauss-Legendre quadrature of arbitrary degree to approximate
	/// a definite integral providing the roots of the n degree Legendre polynomial.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param x The roots of the n degree Legendre polynomial
	/// @param w The weights computed for the n-th order quadrature
	/// @return The Gauss-Legendre quadrature of the given function
	template<typename RealFunction>
	inline real integral_legendre(
		RealFunction f, real a, real b, real* x, real* w, unsigned int n) {

		const real mean = (b + a) / 2.0;
		const real halfdiff = (b - a) / 2.0;

		real res = 0;

		for (int i = n - 1; i >= 0; --i)
			res += w[i] * f(halfdiff * x[i] + mean);

		return res * halfdiff;
	}


	/// Use Gauss-Legendre quadrature of arbitrary degree to approximate
	/// a definite integral providing the roots of the n degree Legendre polynomial.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param x The roots of the n degree Legendre polynomial
	/// @param w The weights computed for the n-th order quadrature
	/// @return The Gauss-Legendre quadrature of the given function
	template<typename RealFunction>
	inline real integral_legendre(
		RealFunction f, real a, real b,
		const std::vector<real>& x, const std::vector<real>& w) {

		const real mean = (b + a) / 2.0;
		const real halfdiff = (b - a) / 2.0;

		real res = 0;

		for (int i = x.size() - 1; i >= 0; --i)
			res += w[i] * f(halfdiff * x[i] + mean);

		return res * halfdiff;
	}


	/// Use Gauss-Legendre quadrature of arbitrary degree to approximate
	/// a definite integral providing the roots of the n degree Legendre polynomial.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param x The roots of the n degree Legendre polynomial
	/// @return The Gauss-Legendre quadrature of the given function
	template<typename RealFunction>
	inline real integral_legendre(
		RealFunction f, real a, real b, const std::vector<real>& x) {
		
		return integral_legendre(f, a, b, x, legendre_weights(x));
	}


	/// Use Gauss-Legendre quadrature of degree 2, 4, 8 or 16,
	/// using pre-computed values, to approximate
	/// an integral over [a, b]. If the given degree is not tabulated,
	/// the roots will be computed automatically (expensive).
	/// For degrees higher than 32, the computation may not be numerically stable.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param n The order of the polynomial (available values are
	/// 2, 4, 8, 16 or 32).
	/// @return The Gauss-Legendre quadrature of the given function
	template<typename RealFunction>
	inline real integral_legendre(RealFunction f, real a, real b, unsigned int n = 16) {
		
		switch(n) {
			case 2: return integral_legendre(f, a, b,
				tables::legendre_roots_2, tables::legendre_weights_2, 2); break;
			case 4: return integral_legendre(f, a, b,
				tables::legendre_roots_4, tables::legendre_weights_4, 4); break;
			case 8: return integral_legendre(f, a, b,
				tables::legendre_roots_8, tables::legendre_weights_8, 8); break;
			case 16: return integral_legendre(f, a, b,
				tables::legendre_roots_16, tables::legendre_weights_16, 16); break;
			// case 32: return integral_legendre(f, a, b,
			// 	tables::legendre_roots_32, tables::legendre_weights_32, 32); break;
			default: return integral_legendre(f, a, b, legendre_roots(n)); break;
		}
	}


	/// Use Gauss-Laguerre quadrature of arbitrary degree to approximate
	/// an integral over [0, +inf) providing the roots of the n degree Legendre polynomial
	///
	/// @param f The function to integrate
	/// @param x The roots of the n degree Laguerre polynomial
	/// @return The Gauss-Laguerre quadrature of the given function
	template<typename RealFunction>
	inline real integral_laguerre(RealFunction f, const std::vector<real>& x) {		

		return integral_gauss(f, x, laguerre_weights(x));
	}


	/// Use Gauss-Laguerre quadrature of arbitrary degree to approximate
	/// an integral over [a, b] providing the roots of the n degree Legendre polynomial
	///
	/// @param f The function to integrate
	/// @param x The roots of the n degree Laguerre polynomial
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @return The Gauss-Laguerre quadrature of the given function
	template<typename RealFunction>
	inline real integral_laguerre(
		RealFunction f, real a, real b, const std::vector<real>& x) {
		
		const std::vector<real> weights = laguerre_weights(x);

		const real exp_a = exp(-a);
		const real exp_b = exp(-b);

		real res = 0;

		for (int i = x.size() - 1; i >= 0; --i)
			res += weights[i] * (exp_a * f(x[i] + a) - exp_b * f(x[i] + b));

		return res;
	}


	/// Use Gauss-Laguerre quadrature of degree 2, 4, 8 or 16,
	/// using pre-computed values, to approximate
	/// an integral over [0, +inf).
	///
	/// @param f The function to integrate
	/// @param n The order of the polynomial (available values are
	/// 2, 4, 8 or 16).
	/// @return The Gauss-Legendre quadrature of the given function
	template<typename RealFunction>
	inline real integral_laguerre(RealFunction f, unsigned int n = 16) {
		
		switch(n) {
			case 2: return integral_gauss(f,
				tables::laguerre_roots_2, tables::laguerre_weights_2, 2); break;
			case 4: return integral_gauss(f,
				tables::laguerre_roots_4, tables::laguerre_weights_4, 4); break;
			case 8: return integral_gauss(f,
				tables::laguerre_roots_8, tables::laguerre_weights_8, 8); break;
			case 16: return integral_gauss(f,
				tables::laguerre_roots_16, tables::laguerre_weights_16, 16); break;
			// case 32: return integral_gauss(f,
			// 	tables::laguerre_roots_32, tables::laguerre_weights_32, 32); break;
			default: {
				TH_MATH_ERROR("integral_laguerre", n, MathError::InvalidArgument);
				return nan(); break;
			}
		}
	}


	/// Use Gauss-Hermite quadrature of arbitrary degree to approximate
	/// an integral over (-inf, +inf) providing the roots of the n degree Hermite polynomial
	///
	/// @param f The function to integrate
	/// @param x The roots of the n degree Hermite polynomial
	/// @return The Gauss-Hermite quadrature of the given function
	template<typename RealFunction>
	inline real integral_hermite(RealFunction f, const std::vector<real>& x) {
		
		return integral_gauss(f, x, hermite_weights(x));
	}


	/// Use Gauss-Hermite quadrature of degree 2, 4, 8 or 16,
	/// using pre-computed values, to approximate
	/// an integral over (-inf, +inf).
	///
	/// @param f The function to integrate
	/// @param n The order of the polynomial (available values are
	/// 2, 4, 8 or 16).
	/// @return The Gauss-Hermite quadrature of the given function
	template<typename RealFunction>
	inline real integral_hermite(RealFunction f, unsigned int n = 16) {
		
		switch(n) {
			case 2: return integral_gauss(f,
				tables::hermite_roots_2, tables::hermite_weights_2, 2); break;
			case 4: return integral_gauss(f,
				tables::hermite_roots_4, tables::hermite_weights_4, 4); break;
			case 8: return integral_gauss(f,
				tables::hermite_roots_8, tables::hermite_weights_8, 8); break;
			case 16: return integral_gauss(f,
				tables::hermite_roots_16, tables::hermite_weights_16, 16); break;
			default: {
				TH_MATH_ERROR("integral_hermite", n, MathError::InvalidArgument);
				return nan(); break;
			}
		}
	}


	/// Approximate the definite integral of a real function
	/// by using an adaptive method built on Gauss-Kronrod quadrature.
	///
	/// On each sub-interval, the integral is approximated using a Gauss-Kronrod
	/// rule with 7 and 15 points, using the latter to estimate error.
	/// If the error is larger than the absolute and relative tolerances,
	/// the interval is divided in half and the process is repeated recursively.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param abs_tol Absolute tolerance
	/// @param rel_tol Relative tolerance
	/// @param max_recur Maximum number of interval bisections (defaults to 16,
	/// corresponding to a minimum sub-interval length \f$|b - a| * 2^{-16}\f$).
	/// @return The approximate integral as an iter_result object,
	/// containing the estimated value, the total number of function evaluations
	/// (as the iterations field) and an estimated total error.
	template<typename RealFunction>
	inline iter_result<real> integral_adaptive(
		RealFunction f, real a, real b,
		real abs_tol = CALCULUS_INTEGRAL_TOL,
		real rel_tol = CALCULUS_INTEGRAL_TOL,
		unsigned int max_recur = 16) {

		if (max_recur == 0)
			return iter_result<real>(ConvergenceStatus::MaxIterations, 0);

		// Compute integral over the current domain
		real I_15 = 0.0, I_7 = 0.0;
		size_t j = 0;

		const real mid = (a + b) / 2.0;
		const real x_mul = (b - a) / 2.0;
		const real w_mul = (b - a) / 2.0;

		for (size_t i = 0; i < 15; i++) {

			const real f_eval = f(mid + x_mul * tables::gausskronrod_roots_15[i]);

			I_15 += f_eval * tables::gausskronrod_kweights_15[i] * w_mul;

			if (i % 2 == 1) {
				I_7 += f_eval * tables::gausskronrod_gweights_7[j] * w_mul;
				j++;
			}
		}

		// Estimate error and choose whether to bisect the interval
		const real err = th::abs(I_15 - I_7);
		
		if (err < abs_tol || err < rel_tol * th::abs(I_15)) {

			return iter_result<real>(I_15, 15, err);

		} else {

			const auto I_left  = integral_adaptive(f, a, mid, abs_tol, rel_tol, max_recur - 1);
			const auto I_right = integral_adaptive(f, mid, b, abs_tol, rel_tol, max_recur - 1);

			// Propagate error codes
			ConvergenceStatus status = ConvergenceStatus::Success;
			if (I_left.status != ConvergenceStatus::Success)
				status = I_left.status;

			if (I_right.status != ConvergenceStatus::Success)
				status = I_right.status;

			// Combine results
			return iter_result<real>(
				I_left.value + I_right.value,
				status,
				// The iteration count is the total number of function evaluations
				15 + I_left.iterations + I_right.iterations,
				I_left.residual + I_right.residual
			);
		}
	}


	/// Approximate the definite integral of a real function over
	/// an infinite domain [a, +inf) using a map to a finite domain
	/// and adaptive quadrature.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param abs_tol The absolute tolerance for the integration
	/// @param rel_tol The relative tolerance for the integration
	/// @param max_iter The maximum number of iterations
	/// @return The approximate integral of f over [a, +inf)
	inline real integral_inf(
		real_function f, real a,
		real abs_tol = CALCULUS_INTEGRAL_TOL,
		real rel_tol = CALCULUS_INTEGRAL_TOL,
		unsigned int max_recur = 32) {
		
		return integral_adaptive(
			[&f, a](real x) {
				const real d = 1 - x;
				return f(a + x / d) / (d * d);
			},
			0.0, 1.0, abs_tol, rel_tol, max_recur
		);
	}


	/// Use the best available algorithm to approximate
	/// the definite integral of a real function.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral(RealFunction f, real a, real b) {
		return integral_adaptive(f, a, b);
	}


	/// Use the best available algorithm to approximate
	/// the definite integral of a real function to
	/// a given tolerance.
	///
	/// @param f The function to integrate
	/// @param a The lower extreme of integration
	/// @param b The upper extreme of integration
	/// @param tol Tolerance
	/// @return An approximation of the integral of f
	template<typename RealFunction>
	inline real integral(RealFunction f, real a, real b, real tol) {
		return integral_adaptive(f, a, b, tol, tol);
	}

}


#endif
