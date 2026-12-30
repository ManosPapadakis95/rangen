#ifndef RANGEN2_RANDOM_H

#define RANGEN2_RANDOM_H
#include <cmath>
#include <limits>
#include <type_traits>
#include <stdexcept>
#include <chrono>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <numeric> // std::iota - pulled in transitively by RcppArmadillo, so the
                   // header did not compile on its own without it

//[[Rcpp::depends(zigg, RcppArmadillo)]]

#include <zigg/header>

namespace rangen2
{
	constexpr double PI = 3.14159265358979323846;
	using std::numeric_limits;
	using real = std::false_type;
	using integer = std::true_type;
	using std::iota;
	using std::vector;

	inline uint64_t get_cur_nano()
	{
		return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
	}

	namespace internal
	{
		// Generic 64-bit mixer, used to spread one seed value into many. Kept a
		// free function and not a member of Seed: it knows nothing about PCG or
		// about a seed, it just scrambles a uint64_t. Declared before Seed
		// because a member function body cannot see namespace-scope names
		// declared after its class.
		inline uint64_t splitmix64(uint64_t x)
		{
			x += 0x9E3779B97F4A7C15ULL;
			x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
			x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
			return x ^ (x >> 31);
		}
	}

	// *Really* minimal PCG32 code / (c) 2014 M.E. O'Neill / pcg-random.org
	// Licensed under Apache License 2.0 (NO WARRANTY, etc. see website)
	inline constexpr uint64_t pcg32_multiplier = 6364136223846793005ULL;

	struct pcg32_random_t
	{
		using type = uint64_t;
		type initialState;
		type state;

		// Explicit state: no warm-up, so a recorded state can be restored exactly.
		pcg32_random_t(type initialState, type state) : initialState(initialState), state(state) {}

		// Seeding from a single value runs PCG's standard warm-up
		// (pcg32_srandom_r). Setting state = initialState instead left the
		// first output a near-constant function of the seed: the generator
		// computes ((state >> 18) ^ state) >> 27 and rotates by state >> 59,
		// and for any state below 2^27 both collapse to zero. Every seed under
		// ~134 million therefore produced the same first word, which is also
		// the only word the Ziggurat is re-keyed from.
		pcg32_random_t(type initialState = get_cur_nano()) : initialState(initialState), state(0)
		{
			state = state * pcg32_multiplier + (this->initialState | 1);
			state += this->initialState;
			state = state * pcg32_multiplier + (this->initialState | 1);
		}

		// One PCG32 step: advances the state and returns the output word.
		// A member because two unrelated consumers need it -- Integer_Core, and
		// Norm, which derives from zigg::Ziggurat rather than from
		// Integer_Core -- so the operation belongs to the state itself instead
		// of to either of them.
		uint32_t next()
		{
			const type oldstate = state;
			// Advance internal state
			state = oldstate * pcg32_multiplier + (initialState | 1);
			// Calculate output function (XSH RR), uses old state for max ILP
			const uint32_t xorshifted = ((oldstate >> 18u) ^ oldstate) >> 27u;
			const uint32_t rot = oldstate >> 59u;
			return (xorshifted >> rot) | (xorshifted << ((-rot) & 31));
		}

		// One independent child Seed per parallel worker. Consumes a draw, so
		// repeated calls on the same object do not repeat themselves. Child i
		// depends only on that draw and on i, never on scheduling, so the
		// result is the same for any thread count and for parallel = false.
		std::vector<pcg32_random_t> derive(size_t n)
		{
			const uint64_t base = static_cast<uint64_t>(next()) ^ (state << 32);

			std::vector<pcg32_random_t> out;
			out.reserve(n);
			for (size_t i = 0; i < n; ++i)
			{
				out.emplace_back(internal::splitmix64(base + internal::splitmix64(i)));
			}
			return out;
		}
	};

	using Seed = pcg32_random_t;


	namespace internal
	{

		class Integer_Core
		{
		public:
			// The next 3 lines are the requirements for UniformRandomBitGenerator.
			using result_type = uint32_t;
			static constexpr result_type min() { return std::numeric_limits<result_type>::min(); }
			static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }

			inline void setSeed(Seed *rng, bool owns_rng = false) const {
				if(this->owns_rng && this->rng && this->rng != rng) { // owned, not null, and different from the new pointer
					delete this->rng;
				}
				this->rng = rng;
				this->owns_rng = owns_rng;
			}

			Integer_Core(const Integer_Core&) = delete;
			Integer_Core& operator=(const Integer_Core&) = delete;
			
		protected:
		
			mutable Seed *rng = nullptr;
			mutable bool owns_rng = false;
		
			Integer_Core(){};
			~Integer_Core() {
				if(owns_rng && rng) {
					delete rng;
				}
			}

			result_type pcg32_random_r() const
			{
				if(rng){
					return rng->next();
				}
				throw std::logic_error("Random number generator not initialized. Please set the seed before generating random numbers.");
			}
		};
	}

	

	// Standard normal only. Holding mean/sd here made them shared state: the
	// Gamma family (and so Beta, Exp, Chisq, StudentT) draws from the global
	// `norm` and requires N(0, 1), so a leftover mean/sd from a previous
	// Rnorm call silently corrupted those distributions. Callers that want
	// N(mean, sd) scale the draw themselves.
	class Norm : public zigg::Ziggurat {
		// The Ziggurat tables are the same for every object, but its constructor
		// recomputes them (~14 us). Compute them once and copy (~0.1 us), so an
		// object can own its Norm without paying for it on every call.
		static const zigg::Ziggurat &tables() {
			static const zigg::Ziggurat z;
			return z;
		}

		public:
		// The copy also copies the state, so seed it from the clock, as
		// zigg::Ziggurat's own constructor does.
		Norm() : zigg::Ziggurat(tables()) {
			zigg::Ziggurat::setSeed(static_cast<uint32_t>(get_cur_nano()));
		}

		inline double operator()(){
			return zigg::Ziggurat::rnorm();
		}
		
		inline void setSeed(Seed *s, bool owns_rng = false){
			// Take the Ziggurat's seed FROM the PCG stream rather than from
			// initialState. Using initialState made `state` irrelevant to the
			// normals, so every call with the same seed object restarted the
			// same normal stream (identical colRnorm columns, correlated
			// Rnorm.mat / Rchisq draws in rmvt). Drawing here advances the
			// shared state, so each reseed continues the stream instead.
			zigg::Ziggurat::setSeed(s->next());
		}
	};
	
	inline Norm norm;

	template <typename T, bool replace = false>
	class uniform : public internal::Integer_Core
	{

		mutable vector<size_t> indices;

		void remove_index(result_type i) const
		{
			this->indices[(size_t)i] = this->indices.back();
			this->indices.pop_back();
		}

	public:

		uniform(int32_t min_bound = 0, int32_t max_bound = 0)
		{
			this->set_bounds(min_bound, max_bound);
			this->indices.resize(std::abs(max_bound - min_bound + 1));
			iota(this->indices.begin(), this->indices.end(), min_bound);
		}

		void set_bounds(int32_t min_bound, int32_t max_bound){
			this->indices.resize(std::abs(max_bound - min_bound + 1));
			iota(this->indices.begin(), this->indices.end(), min_bound);
		}

		// result_type operator()() const
		// {
		// 	auto index = (size_t)this->pcg32_random_r() % this->indices.size();
		// 	auto res = this->indices[index];
		// 	this->remove_index(index);
		// 	return res;
		// }

		result_type operator()() const
		{
			const uint64_t r = this->indices.size(); // values still available (>= 1, guaranteed by sample())
			const uint64_t threshold = (uint64_t(1) << 32) % r;
			uint64_t x = this->pcg32_random_r();
			while (x < threshold)
			{
				x = this->pcg32_random_r();
			}
			const size_t index = static_cast<size_t>(x % r);
			auto res = this->indices[index];
			this->remove_index(index);
			return res;
		}
	};

	template <typename T>
	class uniform<T, true> : public internal::Integer_Core
	{
		int32_t min_bound;
		uint64_t range;     // number of possible values: max - min + 1 (>= 1, guaranteed by sample())
		uint64_t threshold; // raw draws below this are redrawn, to remove the bias of %

		void compute(int32_t min_b, int32_t max_b)
		{
			min_bound = min_b;
			range = static_cast<uint64_t>(static_cast<int64_t>(max_b) - min_b + 1);
			threshold = (uint64_t(1) << 32) % range;
		}

	public:
		uniform(int32_t min_bound = 0, int32_t max_bound = 0)
		{
			compute(min_bound, max_bound);
		}

		void set_bounds(int32_t min_bound, int32_t max_bound)
		{
			compute(min_bound, max_bound);
		}

		// int32_t operator()() const
		// {
		// 	return this->pcg32_random_r() % this->max_bound + this->min_bound;
		// }

		int32_t operator()() const
		{
			uint64_t x = this->pcg32_random_r();
			while (x < threshold)
			{
				x = this->pcg32_random_r();
			}
			return static_cast<int32_t>(min_bound + static_cast<int64_t>(x % range));
		}
	};

	namespace internal
	{
		// Defined further down, next to the distribution classes that use it.
		[[noreturn]] void bad_param(const char *dist, const char *param,
		                            const char *requirement, double got);
	}

	template <>
	class uniform<real, false> : public internal::Integer_Core
	{

		double min, max;

		static double check_min(double v) { if (!std::isfinite(v)) internal::bad_param("Unif", "min", "a finite number", v); return v; }
		// min > max silently produced draws in a reversed range; min == max is a
		// valid degenerate case and returns that constant, as base R's runif does.
		static double check_max(double lo, double hi) { if (!std::isfinite(hi) || hi < lo) internal::bad_param("Unif", "max", "not less than min", hi); return hi; }

	public:
		uniform(double min = 0.0, double max = 1.0) : min(check_min(min)), max(check_max(min, max)) {
		}

		void set_bounds(double min, double max){
			this->min = check_min(min);
			this->max = check_max(min, max);
		}

		inline double operator()() const
		{
			// Bin midpoints, so the result stays in the OPEN interval. Dividing
			// the raw draw by UINT32_MAX hits both endpoints exactly, and the
			// inverse-CDF transforms built on this are undefined at 0 and 1.
			// Still 2^32 equally spaced values, symmetric about the midpoint;
			// (raw + 0.5) needs 33 bits and 2^-32 is a power of two, so both
			// steps are exact in double.
			return min + (max - min) * ((static_cast<double>(this->pcg32_random_r()) + 0.5) * 0x1p-32);
		}
	};

	using rUniform = uniform<real>;
	using iUniform = uniform<integer>;

	inline iUniform irng;
	inline uniform<integer, true> irng_rep;
	inline const rUniform sunif(0, 1);
	inline rUniform unif;

	// ------------------------------------------------------------------
	// Where a distribution takes its uniform and normal draws from.
	//
	// own_rng = false: the namespace-scope rangen2::sunif / rangen2::norm, exactly
	//   as before. These structs hold no data, so the Itanium C++ ABI's empty
	//   base optimisation leaves every distribution the same sizeof it had
	//   before this template existed, and the generated code is unchanged.
	//
	// own_rng = true: generators of its own, so two threads never share
	//   generator state. Pointing the one global rUniform at a different Seed
	//   from each thread was an unsynchronised write to the same Seed* (both
	//   threads then drew from the same stream), and the global Norm is worse:
	//   its state is the Ziggurat's own counters, written by every draw.
	//
	// Every r*, r*_mat and fill:: function uses own_rng = true, so a call leaves
	// the globals alone. own_rng = false remains for code that uses the classes
	// directly and wants the shared stream: its setSeed() reseeds the globals and
	// keeps the Seed pointer, so that Seed must outlive every later global draw.
	//
	// Both variants expose the same accessors, so the shared bodies below reach
	// their generators through `this->` and work either way.
	// ------------------------------------------------------------------
	namespace internal
	{
		// Where the R and C++ APIs disagree on a parameter's name -
		// Rfrechet(n, lambda, mu, sigma) in R against rfrechet(n, shape, mean,
		// scale) in C++ - the message names both, so it matches whichever
		// signature the caller was reading.
		// Builds and throws the message. The checks themselves are static members of
		// each distribution, so each one reports its own parameter names and the
		// value the caller actually passed - a check only in GammaT would report
		// "shape = -0.5" for Rchisq(n, -1), which transforms df before delegating.
		[[noreturn]] inline void bad_param(const char *dist, const char *param,
		                                   const char *requirement, double got)
		{
			throw std::invalid_argument(std::string(dist) + ": " + param + " must be " +
			                            requirement + " (got " + std::to_string(got) + ")");
		}

		struct SharedUniform
		{
			static const rUniform &unif_src() { return rangen2::sunif; }
			static void seed_gens(Seed *s, bool owns_rng) { rangen2::sunif.setSeed(s, owns_rng); }
		};

		struct OwnUniform
		{
			mutable rUniform own_unif{0, 1};
			const rUniform &unif_src() const { return own_unif; }
			void seed_gens(Seed *s, bool owns_rng) const { own_unif.setSeed(s, owns_rng); }
		};

		struct SharedGenerators : SharedUniform
		{
			static Norm &norm_src() { return rangen2::norm; }
			static void seed_gens(Seed *s, bool owns_rng)
			{
				rangen2::norm.setSeed(s, owns_rng);
				SharedUniform::seed_gens(s, owns_rng);
			}
		};

		struct OwnGenerators : OwnUniform
		{
			mutable Norm own_norm;
			Norm &norm_src() const { return own_norm; }
			void seed_gens(Seed *s, bool owns_rng) const
			{
				own_norm.setSeed(s, owns_rng);
				OwnUniform::seed_gens(s, owns_rng);
			}
		};

		template <bool own_rng>
		using UniformSource = std::conditional_t<own_rng, OwnUniform, SharedUniform>;

		template <bool own_rng>
		using GeneratorSource = std::conditional_t<own_rng, OwnGenerators, SharedGenerators>;
	}

	template <bool own_rng = false>
	// protected, not private: BetaOneT, BetaT, ExpT, ChisqT and StudentTT derive
	// from this and reach the generators through it.
	class GammaT : protected internal::GeneratorSource<own_rng>
	{
	protected:
		// Everything the draw needs that depends on the parameters. Kept apart so
		// one Gamma object can draw for a second parameter set: BetaT needs a
		// second gamma variate, and used to hold a whole second GammaT for it -
		// which, once each Gamma owned a Norm, meant two Ziggurats and 15624
		// bytes per Beta_parallel. It now holds one of these, 40 bytes.
		struct params
		{
			double rate, d, c, inv_init_shape;
			bool boosted;

			params(double shape, double rate_in) : rate(1.0 / rate_in)
			{
				double boosted_shape;
				if (shape < 1.0)
				{
					boosted_shape = shape + 1.0;
					boosted = true;
					inv_init_shape = 1.0 / shape; // Precompute to avoid division
				}
				else
				{
					boosted_shape = shape;
					boosted = false;
					// Only read when boosted, which is this branch's negation, so
					// the value is never used. Set anyway: a conditionally
					// initialised member is a trap for the next reader, and for
					// static analysis.
					inv_init_shape = 0.0;
				}
				d = boosted_shape - 1.0 / 3.0;
				c = 1.0 / std::sqrt(9.0 * d);
			}
		};

		using gens = internal::GeneratorSource<own_rng>;

	private:
		params p_;

	private:
		static double check_shape(double v) { if (!std::isfinite(v) || v <  0.0) internal::bad_param("Gamma", "shape", ">= 0", v); return v; }
		static double check_rate (double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Gamma", "rate",  "> 0",  v); return v; }

	public:
		GammaT(double shape, double rate) : p_(check_shape(shape), check_rate(rate)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const { return draw(p_); }

	protected:
		// The Marsaglia-Tsang loop, over a given parameter set rather than the
		// object's own. Written once; operator() passes p_, BetaT passes its own.
		inline double draw(const params &q) const
		{
			const double rate = q.rate, d = q.d, c = q.c, inv_init_shape = q.inv_init_shape;
			const bool boosted = q.boosted;
			while (true)
			{
				double x = this->norm_src()();
				double v = 1.0 + c * x;
				v = v * v * v;
				if (v > 0)
				{
					double u = this->unif_src()();
					double x2 = x * x;
					if (u < 1.0 - 0.0331 * x2 * x2 || std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v)))
					{
						double res = d * v * rate;
						if (boosted)
						{
							// Needs a fresh uniform: the accepted u is not
							// Uniform(0, 1) and is correlated with x.
							const double u2 = this->unif_src()();
							return res * std::exp(std::log(u2) * inv_init_shape); // Faster than pow()
						}
						else
						{
							return res;
						}
					}
				}
			}
		}
	};

	template <bool own_rng = false>
	class BetaOneT : public GammaT<own_rng>
	{

		static double check_alpha(double v) { if (!std::isfinite(v) || v < 0.0) internal::bad_param("Beta", "alpha", ">= 0", v); return v; }

	public:
		BetaOneT(double alpha) : GammaT<own_rng>(check_alpha(alpha), 1.0) {}

		inline double operator()() const
		{
			double x = GammaT<own_rng>::operator()();
			return x / (x + GammaT<own_rng>::operator()());
		}
	};

	template <bool own_rng = false>
	class BetaT : public BetaOneT<own_rng>
	{
		// The second gamma's parameters, not a second gamma. Holding a whole
		// GammaT here meant a second Norm once each Gamma owned one: 15624 bytes
		// and two Ziggurat builds per Beta_parallel. Both draws come from the
		// inherited generators, which is what they shared anyway.
		typename GammaT<own_rng>::params beta_p;

		static double check_beta(double v) { if (!std::isfinite(v) || v < 0.0) internal::bad_param("Beta", "beta", ">= 0", v); return v; }

	public:
		BetaT(double alpha, double beta) : BetaOneT<own_rng>(alpha), beta_p(check_beta(beta), 1.0) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			BetaOneT<own_rng>::setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			double x = GammaT<own_rng>::operator()();
			return x / (x + this->draw(beta_p));
		}
	};

	template <bool own_rng = false>
	class ExpT : public GammaT<own_rng>
	{
		static double check_rate(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Exp", "rate", "> 0", v); return v; }

	public:
		ExpT(double rate = 1.0) : GammaT<own_rng>(1.0, check_rate(rate)) {}
	};

	template <bool own_rng = false>
	class ChisqT : public GammaT<own_rng>
	{
		static double check_df(double v) { if (!std::isfinite(v) || v < 0.0) internal::bad_param("Chisq", "df", ">= 0", v); return v; }

	public:
		// rate must be 2 but Gamma divides with 1. So to undo it we need to divided first with 1 and pass it.
		ChisqT(double df) : GammaT<own_rng>(check_df(df) * 0.5, 0.5) {}
	};

	template <bool own_rng = false>
	class GeomT : private internal::UniformSource<own_rng>
	{
		double lambda;
		using gens = internal::UniformSource<own_rng>;

		static double check_prob(double v) { if (!std::isfinite(v) || v <= 0.0 || v > 1.0) internal::bad_param("Geom", "prob", "in (0, 1]", v); return v; }

	public:
		// log1p(-prob), not log(1 - prob): for prob below about 1e-16 the
		// subtraction rounds to exactly 1, log(1) is 0, and log(U) / 0 is -Inf.
		// floor(-Inf) is -Inf, which is not even in the support. At prob = 1e-300
		// this returned -Inf where base R returns about 2e299.
		GeomT(double prob) : lambda(std::log1p(-check_prob(prob))) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const
		{
			return std::floor(std::log(this->unif_src()()) / lambda);
		}
	};

	template <bool own_rng = false>
	class CauchyT : private internal::UniformSource<own_rng>
	{
		double location, scale;
		using gens = internal::UniformSource<own_rng>;

		static double check_location(double v) { if (!std::isfinite(v)) internal::bad_param("Cauchy", "location", "a finite number", v); return v; }
		static double check_scale   (double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Cauchy", "scale", "> 0", v); return v; }

	public:
		CauchyT(double location = 0.0, double scale = 1.0) : location(check_location(location)), scale(check_scale(scale)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const
		{
			return location + scale * std::tan(PI * (this->unif_src()() - 0.5));
		}
	};

	template <bool own_rng = false>
	class StudentTT : public ChisqT<own_rng>
	{
		double sqrt_df, ncp_sqrt_df;

		static double check_df (double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("StudentT", "df", "> 0", v); return v; }
		static double check_ncp(double v) { if (!std::isfinite(v)) internal::bad_param("StudentT", "ncp", "a finite number", v); return v; }

	public:
		StudentTT(double df, double ncp) : ChisqT<own_rng>(check_df(df)), sqrt_df(std::sqrt(df)), ncp_sqrt_df(check_ncp(ncp) * sqrt_df) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			ChisqT<own_rng>::setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			// return (norm() + ncp) / std::sqrt(Chisq::operator()() / df);
			return (this->norm_src()() * sqrt_df + ncp_sqrt_df) / std::sqrt(ChisqT<own_rng>::operator()());
		}
	};

	template <bool own_rng = false>
	class ParetoT : private internal::UniformSource<own_rng>
	{
		double shape, scale;
		using gens = internal::UniformSource<own_rng>;

		static double check_shape(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Pareto", "shape", "> 0", v); return v; }
		static double check_scale(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Pareto", "scale", "> 0", v); return v; }

	public:
		ParetoT(double shape = 1.0, double scale = 1.0) : shape(check_shape(shape)), scale(check_scale(scale)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const
		{
			return scale*std::pow(1-this->unif_src()(), -1/shape);
		}
	};

	template <bool own_rng = false>
	class FrechetT : private internal::UniformSource<own_rng>
	{
		double shape, mean, scale;
		using gens = internal::UniformSource<own_rng>;

		static double check_shape(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Frechet", "lambda (shape)", "> 0", v); return v; }
		static double check_mean (double v) { if (!std::isfinite(v)) internal::bad_param("Frechet", "mu (mean)", "a finite number", v); return v; }
		static double check_scale(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Frechet", "sigma (scale)", "> 0", v); return v; }

	public:
		FrechetT(double shape = 1.0, double mean = 0.0, double scale = 1.0) : shape(check_shape(shape)), mean(check_mean(mean)), scale(check_scale(scale)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const {
			// Frechet quantile: m + s * (-log u)^(-1/shape). The exponent is
			// negative; with +1/shape this returned Weibull(shape, scale).
			return mean + scale * std::pow(-std::log(this->unif_src()()), -1.0 / shape);
		}
	};

	template <bool own_rng = false>
	class LaplaceT : private internal::UniformSource<own_rng>
	{
		double mean, sigma;
		using gens = internal::UniformSource<own_rng>;

		static double check_mean (double v) { if (!std::isfinite(v)) internal::bad_param("Laplace", "mu (mean)", "a finite number", v); return v; }
		static double check_sigma(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Laplace", "sigma", "> 0", v); return v; }

	public:
		LaplaceT(double mean = 0.0, double sigma = 1.0) : mean(check_mean(mean)), sigma(check_sigma(sigma)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const {
			double u = this->unif_src()() - 0.5;
			return mean - sigma * ((u > 0) - (u < 0)) * std::log(1 - 2 * std::abs(u));
		}
	};

	template <bool own_rng = false>
	class GumbelT : private internal::UniformSource<own_rng>
	{
		double mean, sigma;
		using gens = internal::UniformSource<own_rng>;

		static double check_mean (double v) { if (!std::isfinite(v)) internal::bad_param("Gumbel", "mu (mean)", "a finite number", v); return v; }
		static double check_sigma(double v) { if (!std::isfinite(v) || v <= 0.0) internal::bad_param("Gumbel", "sigma", "> 0", v); return v; }

	public:
		GumbelT(double mean = 0.0, double sigma =  1.0) : mean(check_mean(mean)), sigma(check_sigma(sigma)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const {
			return mean - sigma * std::log(-std::log(this->unif_src()()));
		}
	};

	template <bool own_rng = false>
	class ArcsineT : private internal::UniformSource<own_rng>
	{
		double min, max;
		using gens = internal::UniformSource<own_rng>;

		static double check_min(double v) { if (!std::isfinite(v)) internal::bad_param("Arcsine", "min", "a finite number", v); return v; }
		static double check_max(double lo, double hi) { if (!std::isfinite(hi) || hi <= lo) internal::bad_param("Arcsine", "max", "greater than min", hi); return hi; }

	public:
		ArcsineT(double min = 0.0, double max = 1.0) : min(check_min(min)), max(check_max(min, max)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			gens::seed_gens(s, owns_rng);
		}

		inline double operator()() const {
			constexpr double P = PI / 2.0;
			double k = std::sin(this->unif_src()() * P);
			return min + (max - min) * k * k;
		}
	};

	// Shared generators (the namespace globals). Not used by the r* functions.
	using Gamma    = GammaT<false>;
	using BetaOne  = BetaOneT<false>;
	using Beta     = BetaT<false>;
	using Exp      = ExpT<false>;
	using Chisq    = ChisqT<false>;
	using Geom     = GeomT<false>;
	using Cauchy   = CauchyT<false>;
	using StudentT = StudentTT<false>;
	using Pareto   = ParetoT<false>;
	using Frechet  = FrechetT<false>;
	using Laplace  = LaplaceT<false>;
	using Gumbel   = GumbelT<false>;
	using Arcsine  = ArcsineT<false>;

	// Own generators: safe to use from several threads at once, one object per
	// thread. Gamma_parallel keeps its old name; it is now the <true> instance
	// of the same template instead of a second copy of the same 40 lines.
	using Gamma_parallel    = GammaT<true>;
	using BetaOne_parallel  = BetaOneT<true>;
	using Beta_parallel     = BetaT<true>;
	using Exp_parallel      = ExpT<true>;
	using Chisq_parallel    = ChisqT<true>;
	using Geom_parallel     = GeomT<true>;
	using Cauchy_parallel   = CauchyT<true>;
	using StudentT_parallel = StudentTT<true>;
	using Pareto_parallel   = ParetoT<true>;
	using Frechet_parallel  = FrechetT<true>;
	using Laplace_parallel  = LaplaceT<true>;
	using Gumbel_parallel   = GumbelT<true>;
	using Arcsine_parallel  = ArcsineT<true>;

}

#endif