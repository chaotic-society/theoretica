
#include "theoretica.h"
#include "chebyshev.h"

#include <algorithm>
#include <cmath>
#include <ctime>

using namespace chebyshev;
using namespace theoretica;
using namespace th::random;

// Tolerance multiplier for statistical tests
const real SIGMAS = 3.0;


// TO-DO: Stronger testing of statistical properties of PRNGs,
// e.g. following the Diehard or TestU01 test suites.


// Test a pseudorandom number generator with convergence
// of the mean and variance when sampling a uniform distribution.
template<typename PRNG>
void test_prng(const std::string& name, prec::prec_context& ctx, PRNG& g, size_t samples = 1E+06) {

	prec_t sum = 0.0;
	prec_t sum2 = 0.0;
	bool out_of_bounds = !(g() >= PRNG::min() && g() <= PRNG::max());

	for (size_t i = 0; i < samples; ++i) {

		const real val = th::random::uniform(g, 0, 1);
		sum += val;
		sum2 += val * val;

		const auto rand_int = g();
		if (rand_int < PRNG::min() || rand_int > PRNG::max())
			out_of_bounds = true;
	}

	const real mean = sum / samples;
	const real variance = sum2 / samples - mean * mean;

	// Square-root scaling of the standard deviation of the mean and variance
	const real tol = 1.0 / std::sqrt(samples);

	ctx.equals(name + " (mean)", mean, 0.5, tol);
	ctx.equals(name + " (variance)", variance, 1.0 / 12.0, tol);
	ctx.equals(name + " (bounds)", out_of_bounds, false);
}


// Check the moments of a sample against theoretical values.
template<typename Vector>
void check_moments(
	const std::string& name, prec::prec_context& ctx, const Vector& samples,
	real mean_th, real variance_th, real kurtosis_th) {

	prec_t sum = 0.0;
	prec_t sum2 = 0.0;

	for (const real value : samples) {
		sum += value;
		sum2 += value * value;
	}

	const real mean = sum / samples.size();
	const real mean_tol = SIGMAS * std::sqrt(variance_th / samples.size());

	const real variance = sum2 / samples.size() - mean * mean;
	const real variance_tol = SIGMAS * std::sqrt(
		(kurtosis_th - 1) * variance_th * variance_th / samples.size()
	);

	ctx.equals(name + " (mean)", mean, mean_th, mean_tol);
	ctx.equals(name + " (variance)", variance, variance_th, variance_tol);
}


// Test pdf sampling methods by checking convergence of their moments
// against the theoretical values.
template<typename PdfSampler>
void test_sampler(
	const std::string& name, prec::prec_context& ctx, PdfSampler sample,
	real mean_th, real variance_th, real kurtosis, size_t sample_sz = 1'000'000) {

	vec<real> samples (sample_sz);
	for (auto& value : samples)
		value = sample();

	check_moments(
		name, ctx, samples, mean_th, variance_th, kurtosis
	);
}


int main(int argc, char const *argv[]) {

	auto ctx = prec::make_context("random", argc, argv);
	ctx.settings.outputFiles = { "test/prec/prec_random.csv" };
	const uint64_t seed = time(nullptr);
	SplitmixPrng g (seed);


	// random.h
	{
		ctx.equals("BasePrng::min/max", BasePrng<uint64_t>::min() <= BasePrng<uint64_t>::max(), true);

		SplitmixPrng splitmix (seed);
		test_prng("SplitmixPrng", ctx, splitmix);

		XoshiroPrng xoshiro (seed);
		test_prng("XoshiroPrng", ctx, xoshiro);
		xoshiro.jump();
		test_prng("XoshiroPrng (jump)", ctx, xoshiro);

		XoshiroPrng xoshiro_state(std::array<uint64_t, 4>{1, 2, 3, 4});
		test_prng("XoshiroPrng (state)", ctx, xoshiro_state);

		WyrandPrng wyrand (seed);
		test_prng("WyrandPrng", ctx, wyrand);


		std::vector<int> shuffled = {1, 2, 3, 4};
		const std::vector<int> original = shuffled;
		shuffle(shuffled, g, 1'000);
		std::sort(shuffled.begin(), shuffled.end());
		ctx.equals("shuffle", shuffled == original, true);

		std::vector<int> trivial = {1, 1, 1, 1, 1};
		ctx.equals("shuffle (trivial)", shuffle(trivial, g, 1'000) == trivial, true);
	}


    // sampling.h
    {

        const size_t samples = 1'000'000;

        const real unif_kurtosis = 9.0 / 5.0;
        vec<real> uniform_values (samples);
        uniform(g, uniform_values, 0, 1);
		
		test_sampler(
            "stats::Uniform", ctx, [&]() { return stats::Uniform(0, 1).random(g); },
            0.5, 1.0 / 12.0, unif_kurtosis, samples
        );
        
        check_moments(
            "uniform (vector)", ctx, uniform_values, 0.5, 1.0 / 12.0, unif_kurtosis
        );

        test_sampler(
            "uniform", ctx, [&]() { return uniform(g, 0, 1); },
            0.5, 1.0 / 12.0, unif_kurtosis, samples
        );


        auto const_pdf = [](real, const vec<real>&) { return 1.0; };
        vec<real> theta;
        test_sampler(
            "trycatch", ctx,
            [&]() { return trycatch(const_pdf, theta, 0.0, 1.0, 0.0, 1.0, g); },
            0.5, 1.0 / 12.0, unif_kurtosis, samples
        );


        auto unit_proposal = [](real) { return 1.0; };
        auto linear_cdf = [](real x) { return x; };
        test_sampler(
            "rejectsamp", ctx,
            [&]() { return rejectsamp(const_pdf, theta, unit_proposal, linear_cdf, g); },
            0.5, 1.0 / 12.0, unif_kurtosis, samples
        );


		const real gauss_mean = ctx.random->get_rnd().gaussian(0, 1E+06);
		const real gauss_sigma = std::abs(ctx.random->get_rnd().gaussian(0, 1E+03));
		ctx.output->info(
			"Sampled Gaussian parameters mean=" + std::to_string(gauss_mean) + ", sigma=" + std::to_string(gauss_sigma)
		);

		test_sampler(
			"stats::Gaussian", ctx, [&]() { return stats::Gaussian(gauss_mean, gauss_sigma).random(g); },
			gauss_mean, gauss_sigma*gauss_sigma, 3, samples
		);

        test_sampler(
            "gaussian_polar", ctx, [&]() { return gaussian_polar(g, gauss_mean, gauss_sigma); },
            gauss_mean, gauss_sigma*gauss_sigma, 3, samples
        );

        test_sampler(
            "gaussian_boxmuller", ctx, [&]() { return gaussian_boxmuller(g, gauss_mean, gauss_sigma); },
            gauss_mean, gauss_sigma*gauss_sigma, 3, samples
        );

        test_sampler(
            "gaussian_clt (fixed n)", ctx, [&]() { return gaussian_clt(g, gauss_mean, gauss_sigma); },
            gauss_mean, gauss_sigma*gauss_sigma, 3, samples
        );

        test_sampler(
            "gaussian_clt", ctx, [&]() { return gaussian_clt(g, gauss_mean, gauss_sigma, 12); },
            gauss_mean, gauss_sigma*gauss_sigma, 3, samples
        );

        test_sampler(
            "gaussian", ctx, [&]() { return gaussian(g, gauss_mean, gauss_sigma); },
            gauss_mean, gauss_sigma*gauss_sigma, 3, samples
        );


		const real exp_mean = std::abs(ctx.random->get_rnd().gaussian(0, 100));
		ctx.output->info("Sampled exponential parameter tau=" + std::to_string(exp_mean));
        test_sampler(
            "exponential", ctx, [&]() { return exponential(g, 1 / exp_mean); },
            exp_mean, exp_mean * exp_mean, 9, samples
        );


		const real rayleigh_sigma = std::abs(ctx.random->get_rnd().gaussian(0, 100));
		ctx.output->info("Sampled Rayleigh parameter sigma=" + std::to_string(rayleigh_sigma));
		
		const real rayleigh_mean = rayleigh_sigma * std::sqrt(PI / 2);
		const real rayleigh_variance = (4 - PI) / 2 * rayleigh_sigma * rayleigh_sigma;
        const real rayleigh_kurtosis = (32 - 3 * PI * PI) / (4 - PI) / (4 - PI);
        test_sampler(
            "rayleigh", ctx, [&]() { return rayleigh(rayleigh_sigma, g); },
            rayleigh_mean, rayleigh_variance, rayleigh_kurtosis, samples
        );


		// The Cauchy distribution has undefined mean and variance,
		// so we can only check that the samples are finite.
		const real cauchy_mu = ctx.random->get_rnd().gaussian(0, 1E+03);
		const real cauchy_alpha = std::abs(ctx.random->get_rnd().gaussian(0, 1E+03));
        ctx.equals("cauchy (finite)", std::isfinite(cauchy(g, cauchy_mu, cauchy_alpha)), true);


		const real laplace_mu = ctx.random->get_rnd().gaussian(0, 1E+03);
		const real laplace_b = std::abs(ctx.random->get_rnd().gaussian(0, 1E+03));
        test_sampler(
            "laplace", ctx, [&]() { return laplace(g, laplace_mu, laplace_b); },
            laplace_mu, 2 * laplace_b * laplace_b, 6, samples
        );



		const real pareto_alpha = std::abs(ctx.random->get_rnd().gaussian(0, 10) + 4);
		const real pareto_xm = std::abs(ctx.random->get_rnd().gaussian(0, 10));
		const real pareto_mean = pareto_alpha * pareto_xm / (pareto_alpha - 1);
		const real pareto_variance = pareto_alpha * pareto_xm * pareto_xm
			/ ((pareto_alpha - 1) * (pareto_alpha - 1) * (pareto_alpha - 2));
		const real pareto_kurtosis = 3 + 6 * (
			pareto_alpha * pareto_alpha * pareto_alpha + pareto_alpha * pareto_alpha - 6 * pareto_alpha - 2
		) / (pareto_alpha * (pareto_alpha - 3) * (pareto_alpha - 4));

		test_sampler(
			"pareto", ctx, [&]() { return pareto(g, pareto_xm, pareto_alpha); },
			pareto_mean, pareto_variance, pareto_kurtosis, samples
		);


		test_sampler(
			"metropolis", ctx,
			[&]() { return metropolis(stats::Uniform(0, 1), stats::Uniform(-0.5, 0.5), 0.5, g, 100); },
			0.5, 1.0 / 12.0, unif_kurtosis, 100'000
		);
    }
	

	// quasirandom.h
	{
		ctx.equals("weyl(0)", weyl(0), 0.0);
		ctx.equals("weyl(1)", weyl(1), INVPHI);

		WeylSequencer sequence (2, 0.5);

		const vec<real> shifts = {0.1, 0.2};
		auto prev_alpha = sequence.alphas;
		sequence.shift(shifts);
		ctx.equals("WeylSequencer (shift)", (sequence.alphas - prev_alpha - shifts).norm(), 0.0, 1E-14);
		
		const vec<real> point = sequence();
		ctx.equals(
			"WeylSequencer (first)",
			(point - vec<real>({0.1, 0.7})).norm(), 0.0, 1E-14
		);

		const vec<real> next = sequence();
		ctx.equals(
			"WeylSequencer (next)",
			(next - vec<real>({0.7, 0.15})).norm(), 0.0, 1E-14
		);
	}


    // stoch_result.h
	{
		stoch_result<real> scalar_result {1, 0.1, 4};
		ctx.equals("stoch_result (real)", (real) scalar_result, 1.0);
		ctx.equals("stoch_result (value)", scalar_result.value, 1.0);
		ctx.equals("stoch_result (stdev)", scalar_result.stdev, 0.1);
		ctx.equals("stoch_result (size)", scalar_result.size, 4);
		ctx.equals(
			"stoch_result.to_string()",
			scalar_result.to_string() == "1 ± 0.1 (n = 4)", true
		);

		stoch_result<vec<real>> vector_result {{1, 2}, {0.1, 0.2}, 4};
		ctx.equals(
			"stoch_result (vec)",
			static_cast<vec<real>>(vector_result).size(), 2.0
		);

		ctx.equals(
			"stoch_result (vec value)",
			(vector_result.value - vec<real>({1, 2})).norm(), 0.0
		);

		ctx.equals(
			"stoch_result (vec stdev)",
			(vector_result.stdev - vec<real>({0.1, 0.2})).norm(), 0.0
		);

		ctx.equals("stoch_result (vec size)", vector_result.size, size_t(4));
		ctx.equals(
			"stoch_result.to_string() (vec)",
			vector_result.to_string() == "(1 ± 0.1, 2 ± 0.2)  (n = 4)", true
		);
	}
}
