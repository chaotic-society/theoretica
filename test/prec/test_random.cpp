
#include "theoretica.h"
#include "chebyshev.h"

#include <algorithm>
#include <cmath>
#include <ctime>

using namespace chebyshev;
using namespace theoretica;
using namespace th::random;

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


        WeylSequencer sequence(2, 0.5);

        const vec<real> shifts = {0.1, 0.2};
        auto prev_alpha = sequence.alphas;
        sequence.shift(shifts);
        ctx.equals("WeylSequencer (shift)", (sequence.alphas - prev_alpha - vec<real>({0.1, 0.2})).norm(), 0.0, 1E-14);
        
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
