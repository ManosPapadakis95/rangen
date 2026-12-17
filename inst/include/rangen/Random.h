#ifndef RANDOM_GENERATORS_H

#define RANDOM_GENERATORS_H
#include <cmath>
#include <limits>
#include <type_traits>
#include <stdexcept>
#include <chrono>
#include <vector>
#include <algorithm>
#include <cstdint>

//[[Rcpp::depends(zigg, RcppArmadillo)]]

#include <zigg/header>

namespace rangen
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
	struct pcg32_random_t
	{
		using type = uint64_t;
		type initialState;
		type state;
		pcg32_random_t(type initialState, type state) : initialState(initialState), state(state) {}
		pcg32_random_t(type initialState = get_cur_nano()) : initialState(initialState), state(initialState) {}

		// One PCG32 step: advances the state and returns the output word.
		// A member because two unrelated consumers need it -- Integer_Core, and
		// Norm, which derives from zigg::Ziggurat rather than from
		// Integer_Core -- so the operation belongs to the state itself instead
		// of to either of them.
		uint32_t next()
		{
			const type oldstate = state;
			// Advance internal state
			state = oldstate * 6364136223846793005ULL + (initialState | 1);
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

	

	class Norm : public zigg::Ziggurat {
		double mean, sd;
		public:
		Norm(double mean = 0, double sd = 1) : mean(mean), sd(sd) {}

		void set(double mean = 0, double sd = 1) {
			this->mean = mean;
			this->sd = sd;
		}
		
		inline double operator()(){
			return mean + sd * zigg::Ziggurat::rnorm();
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

	template <>
	class uniform<real, false> : public internal::Integer_Core
	{

		double min, max;

	public:
		uniform(double min = 0.0, double max = 1.0) : min(min), max(max) {
		}

		void set_bounds(double min, double max){
			this->min = min; 
			this->max = max;
		}

		inline double operator()() const
		{
			return min + (this->pcg32_random_r() * (max - min) / internal::Integer_Core::max());
		}
	};

	using rUniform = uniform<real>;
	using iUniform = uniform<integer>;

	inline iUniform irng;
	inline uniform<integer, true> irng_rep;
	inline const rUniform sunif(0, 1);
	inline rUniform unif;

	class Gamma
	{
		double init_shape, shape, rate, d, c, boosted_shape, inv_init_shape;
		bool boosted;

	public:
		Gamma(double shape, double rate) : shape(shape), rate(1.0 / rate)
		{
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
			}
			d = boosted_shape - 1.0 / 3.0;
			c = 1.0 / std::sqrt(9.0 * d);
		}
		
		inline void setSeed(Seed *s, bool owns_rng = false) const {
			norm.setSeed(s, owns_rng);
			sunif.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			while (true)
			{
				double x = norm();
				double v = 1.0 + c * x;
				v = v * v * v;
				if (v > 0)
				{
					double u = sunif();
					double x2 = x * x;
					if (u < 1.0 - 0.0331 * x2 * x2 || std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v)))
					{
						double res = d * v * rate;
						if (boosted)
						{
							return res * std::exp(std::log(u) * inv_init_shape); // Faster than pow()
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

	class Gamma_parallel
	{
		double init_shape, shape, rate, d, c, boosted_shape, inv_init_shape;
		bool boosted;
		mutable rUniform sunif{0, 1};
		mutable Norm norm;

	public:
		Gamma_parallel(double shape, double rate) : shape(shape), rate(1.0 / rate)
		{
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
			}
			d = boosted_shape - 1.0 / 3.0;
			c = 1.0 / std::sqrt(9.0 * d);
		}
		
		inline void setSeed(Seed *s, bool owns_rng = false) const {
			norm.setSeed(s, owns_rng);
			sunif.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			while (true)
			{
				double x = norm();
				double v = 1.0 + c * x;
				v = v * v * v;
				if (v > 0)
				{
					double u = sunif();
					double x2 = x * x;
					if (u < 1.0 - 0.0331 * x2 * x2 || std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v)))
					{
						double res = d * v * rate;
						if (boosted)
						{
							return res * std::exp(std::log(u) * inv_init_shape); // Faster than pow()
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

	class BetaOne : public Gamma
	{

	public:
		BetaOne(double alpha) : Gamma(alpha, 1.0) {}

		inline double operator()() const
		{
			double x = Gamma::operator()();
			return x / (x + Gamma::operator()());
		}
	};

	class Beta : public BetaOne
	{
		double beta;
		Gamma beta_d;

	public:
		Beta(double alpha, double beta) : BetaOne(alpha), beta(beta), beta_d(Gamma(beta, 1.0)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			BetaOne::setSeed(s, owns_rng);
			beta_d.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			double x = Gamma::operator()();
			return x / (x + beta_d());
		}
	};

	class Exp : public Gamma
	{
	public:
		Exp(double rate = 1.0) : Gamma(1.0, rate) {}
	};

	class Chisq : public Gamma
	{
	public:
		// rate must be 2 but Gamma divides with 1. So to undo it we need to divided first with 1 and pass it.
		Chisq(double df) : Gamma(df * 0.5, 0.5) {}
	};

	class Geom
	{
		double lambda;

	public:
		Geom(double prob) : lambda(std::log(1 - prob)) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			return std::floor(std::log(sunif()) / lambda);
		}
	};

	class Cauchy
	{
		double location, scale;

	public:
		Cauchy(double location = 0.0, double scale = 1.0) : location(location), scale(scale) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			return location + scale * std::tan(PI * sunif() - 0.5);
		}
	};

	class StudentT : public Chisq
	{
		double sqrt_df, ncp_sqrt_df;

	public:
		StudentT(double df, double ncp) : Chisq(df), sqrt_df(std::sqrt(df)), ncp_sqrt_df(ncp * sqrt_df) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			Chisq::setSeed(s, owns_rng);
			norm.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			// return (norm() + ncp) / std::sqrt(Chisq::operator()() / df);
			return (norm() * sqrt_df + ncp_sqrt_df) / std::sqrt(Chisq::operator()());
		}
	};
	
	class Pareto
	{
		double shape, scale;

	public:
		Pareto(double shape = 1.0, double scale = 1.0) : shape(shape), scale(scale) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}

		inline double operator()() const
		{
			return scale*std::pow(1-sunif(), -1/shape);
		}
	};

	class Frechet {
		double shape, mean, scale;
	
	public:
		Frechet(double shape = 1.0, double mean = 0.0, double scale = 1.0) : shape(shape), mean(mean), scale(scale) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}
	
		inline double operator()() const {
			return mean + scale * std::pow(-std::log(sunif()), 1.0 / shape);
		}
	};
	
	class Laplace {
		double mean, sigma;
	
	public:
		Laplace(double mean = 0.0, double sigma = 1.0) : mean(mean), sigma(sigma) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}
	
		inline double operator()() const {
			double u = sunif() - 0.5;
			return mean - sigma * ((u > 0) - (u < 0)) * std::log(1 - 2 * std::abs(u));
		}
	};
	
	class Gumbel {
		double mean, sigma;
	
	public:
		Gumbel(double mean = 0.0, double sigma =  1.0) : mean(mean), sigma(sigma) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}
	
		inline double operator()() const {
			return mean - sigma * std::log(-std::log(sunif()));
		}
	};
	
	class Arcsine {
		double min, max;
	
	public:
		Arcsine(double min = 0.0, double max = 1.0) : min(min), max(max) {}

		inline void setSeed(Seed *s, bool owns_rng = false) const {
			sunif.setSeed(s, owns_rng);
		}
	
		inline double operator()() const {
			constexpr double P = PI / 2.0;
			double k = std::sin(sunif() * P);
			return min + (max - min) * k * k;
		}
	};

}

#endif