#pragma once

#include <stdexcept>
#include <exception>
#include <atomic>
#include <unordered_set>
#include "Random.h"
#include "assertions.hpp"
#include "distributions_extensions.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace rangen2
{

	namespace internal
	{

		template <typename T>
		inline constexpr bool is_arma_mat =
#ifdef ARMA_VERSION_MAJOR
			std::is_base_of<arma::Mat<typename T::elem_type>, T>::value ||
			std::is_base_of<arma::subview<typename T::elem_type>, T>::value
#else
			false
#endif
			;

		template <typename T>
		inline constexpr bool is_arma_vec =
#ifdef ARMA_VERSION_MAJOR
			std::is_base_of<arma::Col<typename T::elem_type>, T>::value ||
			std::is_base_of<arma::Row<typename T::elem_type>, T>::value ||
			std::is_base_of<arma::subview_col<typename T::elem_type>, T>::value ||
			std::is_base_of<arma::subview_row<typename T::elem_type>, T>::value
#else
			false
#endif
			;

		template <typename T>
		inline constexpr bool is_arma = is_arma_mat<T> || is_arma_vec<T>;

		template <typename T>
		inline constexpr bool is_rcpp_mat =
#ifdef ARMA_VERSION_MAJOR
			std::is_same<Rcpp::NumericMatrix, T>::value ||
			std::is_same<Rcpp::IntegerMatrix, T>::value ||
			std::is_same<Rcpp::CharacterMatrix, T>::value ||
			std::is_same<Rcpp::StringMatrix, T>::value
#else
			false
#endif
			;

		template <typename T>
		inline constexpr bool is_rcpp_proxy =
#ifdef ARMA_VERSION_MAJOR
			std::is_same<Rcpp::MatrixColumn<REALSXP>, T>::value ||
			std::is_same<Rcpp::MatrixColumn<INTSXP>, T>::value ||
			// MatrixColumn<STRSXP> was listed twice. Harmless, but the second
			// one was probably meant to be another SEXP type - LGLSXP is the
			// likely candidate, and adding it would be a behaviour change, so it
			// is left out rather than guessed at.
			std::is_same<Rcpp::MatrixColumn<STRSXP>, T>::value ||
			std::is_same<Rcpp::MatrixRow<REALSXP>, T>::value ||
			std::is_same<Rcpp::MatrixRow<INTSXP>, T>::value ||
			std::is_same<Rcpp::MatrixRow<STRSXP>, T>::value ||
			// Indexing a *const* Rcpp matrix yields the Const* proxies, so
			// taking the matrix by const reference makes these reachable.
			// Without them is_rcpp_vec is false and internal::size() falls
			// through to the `x.size` member branch, which they do not have.
			std::is_same<Rcpp::ConstMatrixColumn<REALSXP>, T>::value ||
			std::is_same<Rcpp::ConstMatrixColumn<INTSXP>, T>::value ||
			std::is_same<Rcpp::ConstMatrixColumn<STRSXP>, T>::value ||
			std::is_same<Rcpp::ConstMatrixRow<REALSXP>, T>::value ||
			std::is_same<Rcpp::ConstMatrixRow<INTSXP>, T>::value ||
			std::is_same<Rcpp::ConstMatrixRow<STRSXP>, T>::value
#else
			false
#endif
			;

		template <typename T>
		inline constexpr bool is_rcpp_vec =
#ifdef ARMA_VERSION_MAJOR
			std::is_same<Rcpp::NumericVector, T>::value ||
			std::is_same<Rcpp::IntegerVector, T>::value ||
			std::is_same<Rcpp::CharacterVector, T>::value ||
			std::is_same<Rcpp::StringVector, T>::value ||
			is_rcpp_proxy<T>
#else
			false
#endif
			;

		template <typename T>
		inline constexpr bool is_rcpp = is_rcpp_mat<T> || is_rcpp_vec<T>;

		template <typename T, typename = void>
		struct col
		{
			using type = typename T::col_type; // fallback
		};

		template <typename T>
		struct col<T, std::enable_if_t<is_arma_mat<T>>>
		{
			using type = arma::Col<typename T::elem_type>;
		};

		#ifdef ARMA_VERSION_MAJOR
		template <int RTYPE>
		struct col<Rcpp::Matrix<RTYPE>, void>
		{
			using type = Rcpp::Vector<RTYPE>;
		};
		#endif


		template <class T>
		size_t nrow(T x)
		{
			size_t res;

			if constexpr (is_arma_mat<T>)
			{
				res = x.n_rows;
			}
			else if constexpr (is_rcpp_mat<T>)
			{
				res = x.nrow();
			}
			else if constexpr (!is_arma_mat<T> && !is_rcpp_mat<T>)
			{
				res = x.nrow;
			}
			return res;
		}

		template <class T>
		size_t ncol(T x)
		{
			size_t res;

			if constexpr (is_arma_mat<T>)
			{
				res = x.n_cols;
			}
			else if constexpr (is_rcpp_mat<T>)
			{
				res = x.ncol();
			}
			else if constexpr (!is_arma_mat<T> && !is_rcpp_mat<T>)
			{
				res = x.ncol;
			}
			return res;
		}

		template <class T>
		// By const reference, not by value: copying an Rcpp vector touches R's
		// preserve list, and size() is called from inside the parallel loop
		// (getArg uses it to decide whether to recycle a single value), which
		// corrupted R's PROTECT stack - "stack imbalance in '.Call'".
		size_t size(const T &x)
		{
			size_t res;

			if constexpr (is_arma_vec<T>)
			{
				res = x.n_elem;
			}
			else if constexpr (is_rcpp_vec<T>)
			{
				res = x.size();
			}
			else if constexpr (!is_arma_vec<T> && !is_rcpp_vec<T>)
			{
				res = x.size;
			}
			return res;
		}

		template <class T, bool init_zero = false>
		T getVector(size_t size)
		{

			Assertion::has_subscript_operator<T>::check_concept();
			Assertion::has_size<T>::check_concept();

			T res;

			if constexpr (is_arma_vec<T>)
			{
				if constexpr (init_zero)
				{
					res = T(size, arma::fill::zeros);
				}
				else
				{
					res = T(size, arma::fill::none);
				}
			}
			else
			{
				// Rcpp vectors and anything else: both construct from the size,
				// and this branch already implies !is_arma_vec<T>, so the two
				// cases it used to be split into were exhaustive and identical.
				res = T(size);
			}
			return res;
		}

		template <class T, bool init_zero = false>
		T getMatrix(size_t nrow, size_t ncol)
		{

			Assertion::has_subscript_operator<T>::check_concept();
			Assertion::has_size<T>::check_concept();

			T res;

			if constexpr (is_arma_mat<T>)
			{
				if constexpr (init_zero)
				{
					res = T(nrow, ncol, arma::fill::zeros);
				}
				else
				{
					res = T(nrow, ncol, arma::fill::none);
				}
			}
			else
			{
				// As in getVector: Rcpp matrices and anything else construct the
				// same way, and this branch already implies !is_arma_mat<T>.
				res = T(nrow, ncol);
			}
			return res;
		}

		template <class T, class Generator>
		T generate(size_t size, Generator &rng)
		{
			T res = internal::getVector<T>(size);

			for (size_t i = 0; i < size; ++i)
			{
				res[i] = rng();
			}
			return res;
		}

		template <class T, class Generator>
		void generate(T &x, Generator &rng)
		{
			for (auto &elem : x)
			{
				elem = rng();
			}
		}

		template <class T, class Generator>
		T generate(size_t nrow, size_t ncol, Generator &rng)
		{
			const size_t size = nrow * ncol;
			T res = internal::getMatrix<T>(nrow, ncol);

			for (size_t i = 0; i < size; ++i)
			{
				res[i] = rng();
			}
			return res;
		}

		template <class Generator>
		void set_seed(Seed *s, Generator &rng)
		{
			if (s) {
				rng.setSeed(s);
			}else{
				rng.setSeed(new Seed, true);
			}
			return;
		}

		template <class T, class Generator, class... Args>
		T generate(size_t size, Seed *seed, Args... args)
		{
			Generator rng(std::forward<Args>(args)...);
			internal::set_seed(seed, rng);
			return generate<T>(size, rng);
		}
		
		template <class T, class Generator, class... Args>
		T generate(size_t nrow, size_t ncol, Seed *seed, Args... args)
		{
			Generator rng(std::forward<Args>(args)...);
			internal::set_seed(seed, rng);
			return generate<T>(nrow, ncol, rng);
		}
		
		template <class T, class Generator, class... Args>
		void generate(T &x, Seed *seed, Args... args)
		{
			Generator rng(std::forward<Args>(args)...);
			internal::set_seed(seed, rng);
			generate<T>(x, rng);
		}

		template<class Ret, class RngFunction, class... Args>
		Ret colRng_helper(size_t nrow, RngFunction rngF, Seed *seed, Args &&...args){
			if constexpr (sizeof...(Args) == 0)
			{
				return rngF(nrow, seed);
			}
			else
			{
				return rngF(nrow, args..., seed);
			}
		}

		template <typename T>
		decltype(auto) getArg(T &&arg, size_t i)
		{
			if constexpr (std::is_scalar_v<std::decay_t<T>>)
				return std::forward<T>(arg); // scalar: return as-is
			else
				// A single value is recycled across all columns, the way the R
				// layer's rep_len(x, ncol) defaults already do it. Without this,
				// colRunif(4, 3, 0, 1) read min[1] and min[2] out of bounds and
				// filled the other columns with whatever was in that memory.
				return arg[internal::size(arg) == 1 ? 0 : i];
		}

		// A thread count that cannot be real. The R exports take cores as a signed
		// int and reject negatives, but a C++ caller can still hand us a wrapped
		// size_t, and libgomp answers num_threads(1.8e19) by aborting the process:
		// "libgomp: Out of memory allocating 996432413784 bytes", which no
		// tryCatch can intercept because the whole session is gone.
		inline void checkCores(size_t cores)
		{
			constexpr size_t ceiling = 4096;
			if (cores > ceiling)
				throw std::invalid_argument(
					"colRng: cores must be at most " + std::to_string(ceiling) +
					" (got " + std::to_string(cores) + "); 0 means the runtime default.");
		}

		// Rejects a per-column argument that is neither a single value to recycle
		// nor long enough to index: that is a caller mistake, and indexing it
		// would be an out-of-bounds read.
		template <typename T>
		void checkArgLength(T &&arg, size_t ncol, const char *what)
		{
			if constexpr (!std::is_scalar_v<std::decay_t<T>>)
			{
				const size_t n = internal::size(arg);
				if (n != 1 && n < ncol)
					throw std::invalid_argument(
						std::string(what) + ": each parameter must hold one value per column (" +
						std::to_string(ncol) + ") or a single value to recycle, but one holds " +
						std::to_string(n) + ".");
			}
		}

				// Runs body(i) for i in [0, n) with OpenMP.
		// An exception must not leave an OpenMP region (it calls std::terminate and kills R),
		// so each iteration catches it, the first one is stored, the remaining iterations are
		// skipped, and it is rethrown after the loop, where Rcpp turns it into an R error.
		template <class Body>
		void parallel_for(size_t n, size_t cores, Body &&body)
		{
#ifndef _OPENMP
			// Built without OpenMP, so this loop would run on one thread anyway.
			// Say so rather than pretending: a caller who asked for parallel work
			// should know it is not happening. Every parallel path goes through
			// here, so this one check covers colRng, colSample and rowSample.
			throw std::invalid_argument(
				"parallel = TRUE requires OpenMP, which this build of rangen2 does not have. "
				"Use parallel = FALSE.");
#endif
			std::exception_ptr eptr = nullptr;
			std::atomic<bool> failed{false};

#ifdef _OPENMP
#pragma omp parallel for num_threads(cores)
#endif
			for (size_t i = 0; i < n; ++i)
			{
				if (failed.load(std::memory_order_relaxed))
				{
					continue; // an error already happened, skip the remaining work
				}
				try
				{
					body(i);
				}
				catch (...)
				{
#ifdef _OPENMP
#pragma omp critical(rangen2_parallel_exception)
#endif
					{
						if (!eptr)
						{
							eptr = std::current_exception();
						}
					}
					failed.store(true, std::memory_order_relaxed);
				}
			}

			if (eptr)
			{
				std::rethrow_exception(eptr);
			}
		}

	}

	inline unsigned int max_threads()
	{
#ifdef _OPENMP
		return omp_get_max_threads();
#else
		return 0;
#endif
	}

	// Population size above which sampling without replacement switches from a
	// shuffled index buffer to rejection sampling with a hash set. Mirrors the
	// default of R's sample.int(useHash = n > 1e7 && !replace && size <= n/2):
	// below this the buffer is only a few MB and shuffling is faster.
	inline constexpr size_t hash_sample_min_n = 10000000;

		template <class Ret, class T = Ret>
	Ret sample(const T &x, size_t size, const bool replace = false, const bool thread_safe = false, Seed *seed = nullptr)
	{
		const size_t n = internal::size(x);

		// R: sample(numeric(0)) returns an empty vector, but sample(numeric(0), k) with k > 0 is an error.
		// The early return also avoids n - 1 underflowing below.
		if (n == 0)
		{
			if (size > 0)
			{
				throw std::invalid_argument("invalid first argument");
			}
			return internal::getVector<Ret>(0);
		}

		// The index generator below is uniform<integer>, whose bounds are int32_t,
		// so a population at or above 2^31 narrows and the bounds come out wrong.
		// Sample.int guards this at the R boundary; sample(), colSample() and
		// rowSample() take their size from the data, so they need it here. A
		// column of that length needs ~17 GB, but R vectors can be that long.
		if (n > 2147483647u)
		{
			throw std::invalid_argument(
				"sample: the population must be at most 2147483647 (.Machine$integer.max); got " +
				std::to_string(n));
		}

		// R: without replacement the sample cannot be larger than the population.
		// Without this check, the generator runs out of indices and divides by zero.
		if (!replace && size > n)
		{
			throw std::invalid_argument("cannot take a sample larger than the population when 'replace = FALSE'");
		}

		Ret res = internal::getVector<Ret>(size);

		if (replace)
		{
			if (thread_safe)
			{
				uniform<integer, true> rng(0, n - 1);
				internal::set_seed(seed, rng);
				for (size_t i = 0; i < size; ++i)
				{
					res[i] = x[rng()];
				}
			}
			else
			{
				irng_rep.set_bounds(0, n - 1);
				internal::set_seed(seed, irng_rep);
				for (size_t i = 0; i < size; ++i)
				{
					res[i] = x[irng_rep()];
				}
			}
		}
		else if (n > hash_sample_min_n && size <= n / 2)
		{
			// Rejection sampling: draw uniformly and skip indices already used.
			// O(size) memory instead of O(n), and the expected number of draws
			// is sum_{i<size} n/(n-i), which is at most 2*size while
			// size <= n/2. Drawing sequentially and skipping repeats leaves
			// every ordered tuple of distinct values equally likely, so the
			// ordering matches sample() without needing a shuffle afterwards.
			uniform<integer, true> rng(0, n - 1);
			internal::set_seed(seed, rng);
			std::unordered_set<size_t> taken;
			taken.reserve(size);
			for (size_t i = 0; i < size; ++i)
			{
				size_t idx;
				do
				{
					idx = static_cast<size_t>(rng());
				} while (!taken.insert(idx).second);
				res[i] = x[idx];
			}
		}
		else
		{
			// Partial Fisher-Yates over an index buffer. Always a local
			// generator, never the global irng: that one kept its buffer for
			// the life of the session, and vector::resize() to a smaller size
			// does not release capacity, so a single large call reserved the
			// memory permanently. 'thread_safe' no longer selects anything here
			// because the local object is already the safe choice.
			iUniform rng(0, n - 1);
			internal::set_seed(seed, rng);
			for (size_t i = 0; i < size; ++i)
			{
				res[i] = x[rng()];
			}
		}
		return res;
	}

		template <class Ret>
	Ret sample(size_t start, size_t end, size_t size, const bool replace = false, const bool thread_safe = false, Seed *seed = nullptr)
	{
		// The range [start, end] is inclusive. end == start - 1 means an empty population (R: sample.int(0)).
		if (end + 1 < start)
		{
			throw std::invalid_argument("invalid first argument");
		}
		const size_t n = end + 1 - start;

		// uniform<integer>'s bounds are int32_t. Narrow once, here, after checking
		// that the range fits - the four call sites below were doing it
		// implicitly, so a population at or above 2^31 silently produced wrong
		// bounds instead of an error.
		if (end > 2147483647u)
		{
			throw std::invalid_argument(
				"sample: the population must be at most 2147483647 (.Machine$integer.max); got " +
				std::to_string(end));
		}
		const int32_t lo = static_cast<int32_t>(start), hi = static_cast<int32_t>(end);

		// R: sample.int(0) returns integer(0), but sample.int(0, k) with k > 0 is an error.
		if (n == 0)
		{
			if (size > 0)
			{
				throw std::invalid_argument("invalid first argument");
			}
			return internal::getVector<Ret>(0);
		}

		// R: sample.int(5, 6) is an error. The old guard silently returned a vector of zeros instead.
		if (!replace && size > n)
		{
			throw std::invalid_argument("cannot take a sample larger than the population when 'replace = FALSE'");
		}

		Ret res = internal::getVector<Ret>(size);

		if (replace)
		{
			if (thread_safe)
			{
				uniform<integer, true> rng(lo, hi);
				internal::set_seed(seed, rng);
				for (size_t i = 0; i < size; ++i)
				{
					res[i] = rng();
				}
			}
			else
			{
				irng_rep.set_bounds(lo, hi);
				internal::set_seed(seed, irng_rep);
				for (size_t i = 0; i < size; ++i)
				{
					res[i] = irng_rep();
				}
			}
		}
		else if (n > hash_sample_min_n && size <= n / 2)
		{
			// Rejection sampling; see the comment in the vector overload above.
			uniform<integer, true> rng(lo, hi);
			internal::set_seed(seed, rng);
			std::unordered_set<size_t> taken;
			taken.reserve(size);
			for (size_t i = 0; i < size; ++i)
			{
				size_t v;
				do
				{
					v = static_cast<size_t>(rng());
				} while (!taken.insert(v).second);
				res[i] = v;
			}
		}
		else
		{
			// Partial Fisher-Yates over a LOCAL index buffer; see above for why
			// the global irng is no longer used.
			iUniform rng(lo, hi);
			internal::set_seed(seed, rng);
			for (size_t i = 0; i < size; ++i)
			{
				res[i] = rng();
			}
		}
		return res;
	}

	// Fills `res` in place instead of returning a fresh matrix.
	// `res` may be a non-owning view over memory somebody else owns - typically an
	// arma::mat aliasing an Rcpp::NumericMatrix - which is the point: the caller's
	// buffer is written directly, so there is no second buffer and no copy after.
    template <typename Ret, class RngFunction, class... Args>
    void colRng_into(Ret &res, size_t nrow, size_t ncol, RngFunction rngF, const bool parallel, const size_t cores, Seed *seed, Args &&...args)
    {
		// Validate before the loop: a short parameter vector would otherwise be
		// indexed past its end, once per column, silently.
		(internal::checkArgLength(args, ncol, "colRng"), ...);
		internal::checkCores(cores);


		// One Seed per column. Sharing the parent across threads was an
		// unsynchronised read-modify-write on Seed::state: threads read the
		// same state and returned the same value, so a parallel draw came out
		// both non-reproducible and riddled with duplicates. Used in the
		// sequential path too, so `parallel` changes only the speed.
		// Seed() when the caller gave none: a temporary, time-seeded parent.
		std::vector<Seed> seeds = seed ? seed->derive(ncol) : Seed().derive(ncol);

		if(parallel){
			if constexpr (internal::is_rcpp_mat<Ret>)
			{
				throw std::invalid_argument("Rcpp matrices are not thread safe. Please use `parallel = false`.");
			}
			internal::parallel_for(ncol, cores, [&](size_t i) {
				if constexpr (internal::is_arma_mat<Ret>)
				{
					res.col(i) = internal::colRng_helper<arma::Col<typename Ret::value_type>>(nrow, rngF, &seeds[i], internal::getArg(args, i)...);
				}
				else if constexpr (!internal::is_arma_mat<Ret> && !internal::is_rcpp_mat<Ret>)
				{
					res.column(i) = internal::colRng_helper<typename Ret::col_type>(nrow, rngF, &seeds[i], internal::getArg(args, i)...);
				}
			});
		}
		else
		{
			for (size_t i = 0; i < ncol; ++i)
			{
				if constexpr (internal::is_arma_mat<Ret>)
				{
					res.col(i) = internal::colRng_helper<arma::Col<typename Ret::value_type>>(nrow, rngF, &seeds[i], internal::getArg(args, i)...);
				}
				else if constexpr (internal::is_rcpp_mat<Ret>)
				{
					res.column(i) = internal::colRng_helper<typename internal::col<Ret>::type>(nrow, rngF, &seeds[i], internal::getArg(args, i)...);
				}
				else if constexpr (!internal::is_arma_mat<Ret> && !internal::is_rcpp_mat<Ret>)
				{
					res.column(i) = internal::colRng_helper<typename Ret::col_type>(nrow, rngF, &seeds[i], internal::getArg(args, i)...);
				}
			}
		}
	}

	// Allocating wrapper, for callers that want the matrix back.
	template <typename Ret, class RngFunction, class... Args>
	Ret colRng(size_t nrow, size_t ncol, RngFunction rngF, const bool parallel, const size_t cores, Seed *seed, Args &&...args)
	{
		Ret res = internal::getMatrix<Ret>(nrow, ncol);
		colRng_into(res, nrow, ncol, rngF, parallel, cores, seed, std::forward<Args>(args)...);
		return res;
	}

	template <class Ret, class T, class S, class L>
	Ret colSample(const T &x, const S &size, const L &replace, const bool parallel = false, const size_t cores = rangen2::max_threads(), Seed *seed = nullptr)
	{
		const size_t n = internal::ncol(x);
		const size_t m = *std::max_element(size.begin(), size.end());
		Ret res = internal::getMatrix<Ret>(m, n);

		if (parallel)
		{
			if constexpr (internal::is_rcpp_mat<T>)
			{
				throw std::invalid_argument("Rcpp matrices are not thread safe. Please use `parallel = false`.");
			}

			internal::parallel_for(n, cores, [&](size_t i) {
				// The result is a matrix, so every column has m rows. A shorter sample would be copied
				// into a longer column and read out of bounds. sample() cannot see this, so check it here.
				if (static_cast<size_t>(size[i]) != m)
				{
					throw std::invalid_argument("invalid 'size' argument: all sizes must be equal");
				}

				if constexpr (internal::is_arma_mat<T>)
				{
					res.col(i) = sample<arma::Col<typename T::value_type>>(x.col(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (!internal::is_arma_mat<T> && !internal::is_rcpp_mat<T>)
				{
					res.column(i) = sample<typename T::col_type>(x.column(i), size[i], replace[i], parallel, seed);
				}
			});
		}
		else
		{
			for (size_t i = 0; i < n; ++i)
			{
				// Same reason as above. Outside OpenMP the exception propagates normally.
				if (static_cast<size_t>(size[i]) != m)
				{
					throw std::invalid_argument("invalid 'size' argument: all sizes must be equal");
				}

				if constexpr (internal::is_arma_mat<T>)
				{
					res.col(i) = sample<arma::Col<typename T::value_type>>(x.col(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (internal::is_rcpp_mat<T>)
				{
					res.column(i) = sample<typename internal::col<Ret>::type>(x.column(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (!internal::is_arma_mat<T> && !internal::is_rcpp_mat<T>)
				{
					res.column(i) = sample<typename T::col_type>(x.column(i), size[i], replace[i], parallel, seed);
				}
			}
		}
		return res;
	}

		template <class Ret, class T, class S, class L>
	Ret rowSample(const T &x, const S &size, const L &replace, const bool parallel = false, const size_t cores = rangen2::max_threads(), Seed *seed = nullptr)
	{
		const size_t m = internal::nrow(x);
		const size_t n = *std::max_element(size.begin(), size.end());
		Ret res = internal::getMatrix<Ret>(m, n);

		if (parallel)
		{
			if constexpr (internal::is_rcpp_mat<T>)
			{
				throw std::invalid_argument("Rcpp matrices are not thread safe. Please use `parallel = false`.");
			}

			internal::parallel_for(m, cores, [&](size_t i) {
				// The result is a matrix, so every row has n columns. A shorter sample would be copied
				// into a longer row and read out of bounds. sample() cannot see this, so check it here.
				if (static_cast<size_t>(size[i]) != n)
				{
					throw std::invalid_argument("invalid 'size' argument: all sizes must be equal");
				}

				if constexpr (internal::is_arma_mat<T>)
				{
					res.row(i) = sample<arma::Row<typename T::value_type>>(x.row(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (!internal::is_arma_mat<T> && !internal::is_rcpp_mat<T>)
				{
					res.row(i) = sample<typename T::row_type>(x.row(i), size[i], replace[i], parallel, seed);
				}
			});
		}
		else
		{
			for (size_t i = 0; i < m; ++i)
			{
				// Same reason as above. Outside OpenMP the exception propagates normally.
				if (static_cast<size_t>(size[i]) != n)
				{
					throw std::invalid_argument("invalid 'size' argument: all sizes must be equal");
				}

				if constexpr (internal::is_arma_mat<T>)
				{
					res.row(i) = sample<arma::Row<typename T::value_type>>(x.row(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (internal::is_rcpp_mat<T>)
				{
					res.row(i) = sample<typename internal::col<Ret>::type>(x.row(i), size[i], replace[i], parallel, seed);
				}
				else if constexpr (!internal::is_arma_mat<T> && !internal::is_rcpp_mat<T>)
				{
					res.row(i) = sample<typename T::row_type>(x.row(i), size[i], replace[i], parallel, seed);
				}
			}
		}
		return res;
	}

	namespace fill {
		template <class T>
		void runif(T &x, double min = 0.0, double max = 1.0, Seed *seed = nullptr)
		{
			// A local generator. This used to run
			// on the global `unif`, overwriting its bounds and leaving it pointing
			// at the caller's Seed, which may be gone by the next global draw.
			return internal::generate<T, rUniform>(x, seed, min, max);
		}

		template <class T>
		void rbeta(T &x, double alpha, double beta, Seed *seed = nullptr)
		{
			return internal::generate<T, Beta>(x, seed, alpha, beta);
		}

		template <class T>
		void rexp(T &x, double rate = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Exp>(x, seed, rate);
		}

		template <class T>
		void rchisq(T &x, double df, Seed *seed = nullptr)
		{
			return internal::generate<T, Chisq>(x, seed, df);
		}

		template <class T>
		void rgamma(T &x, double shape, double rate = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Gamma>(x, seed, shape, rate);
		}

		template <class T>
		void rgeom(T &x, double prob, Seed *seed = nullptr)
		{
			return internal::generate<T, Geom>(x, seed, prob);
		}

		template <class T>
		void rcauchy(T &x, double location = 0.0, double scale = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Cauchy>(x, seed, location, scale);
		}

		template <class T>
		void rt(T &x, double df, double ncp, Seed *seed = nullptr)
		{
			return internal::generate<T, StudentT>(x, seed, df, ncp);
		}

		template <class T>
		void rpareto(T &x, double shape = 1.0, double scale = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Pareto>(x, seed, shape, scale);
		}

		template <class T>
		void rfrechet(T &x, double shape = 1.0, double mean = 0.0, double scale = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Frechet>(x, seed, shape, mean, scale);
		}

		template <class T>
		void rlaplace(T &x, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Laplace>(x, seed, mean, sigma);
		}

		template <class T>
		void rgumbel(T &x, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Gumbel>(x, seed, mean, sigma);
		}

		template <class T>
		void rarcsine(T &x, double min = 0.0, double max = 1.0, Seed *seed = nullptr)
		{
			return internal::generate<T, Arcsine>(x, seed, min, max);
		}

		template <class T>
		void rnorm(T &x, double mean = 0.0, double sd = 1.0, Seed *seed = nullptr)
		{
			// With a seed, draw from a local Norm: reseeding the global one changed
			// what every later unseeded draw returned. It is seeded the same way,
			// so the values are the same. Without a seed the global stream is what
			// the caller asked for.
			if(seed){
				Norm local;
				local.setSeed(seed);
				auto rng = [mean, sd, &local]() { return mean + sd * local(); };
				internal::generate<T>(x, rng);
			}else{
				auto rng = [mean, sd]() { return mean + sd * norm(); };
				internal::generate<T>(x, rng);
			}
		}
	}

	template <class T>
	T runif(size_t n, double min = 0.0, double max = 1.0, const bool thread_safe = false, Seed *seed = nullptr)
	{
		if(thread_safe){
			return internal::generate<T, rUniform>(n, seed, min, max);
		}else{
			unif.set_bounds(min, max);
			if(seed) unif.setSeed(seed);
			return internal::generate<T>(n, unif);
		}
	}

	template <class T, bool thread_safe = false>
	T rbeta(size_t n, double alpha, double beta, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Beta_parallel, Beta>;
		return internal::generate<T, Dist>(n, seed, alpha, beta);
	}

	template <class T, bool thread_safe = false>
	T rexp(size_t n, double rate = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Exp_parallel, Exp>;
		return internal::generate<T, Dist>(n, seed, rate);
	}

	template <class T, bool thread_safe = false>
	T rchisq(size_t n, double df, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Chisq_parallel, Chisq>;
		return internal::generate<T, Dist>(n, seed, df);
	}

	template <class T, bool thread_safe = false>
	T rgamma(size_t n, double shape, double rate = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Gamma_parallel, Gamma>;
		return internal::generate<T, Dist>(n, seed, shape, rate);
	}
	
	template <class T>
	T rgamma2(size_t n, double shape, double rate = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Gamma_parallel>(n, seed, shape, rate);
	}

	template <class T, bool thread_safe = false>
	T rgeom(size_t n, double prob, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Geom_parallel, Geom>;
		return internal::generate<T, Dist>(n, seed, prob);
	}

	template <class T, bool thread_safe = false>
	T rcauchy(size_t n, double location = 0.0, double scale = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Cauchy_parallel, Cauchy>;
		return internal::generate<T, Dist>(n, seed, location, scale);
	}

	template <class T, bool thread_safe = false>
	T rt(size_t n, double df, double ncp, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, StudentT_parallel, StudentT>;
		return internal::generate<T, Dist>(n, seed, df, ncp);
	}

	template <class T, bool thread_safe = false>
	T rpareto(size_t n, double shape = 1.0, double scale = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Pareto_parallel, Pareto>;
		return internal::generate<T, Dist>(n, seed, shape, scale);
	}

	template <class T, bool thread_safe = false>
	T rfrechet(size_t n, double shape = 1.0, double mean = 0.0, double scale = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Frechet_parallel, Frechet>;
		return internal::generate<T, Dist>(n, seed, shape, mean, scale);
	}

	template <class T, bool thread_safe = false>
	T rlaplace(size_t n, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Laplace_parallel, Laplace>;
		return internal::generate<T, Dist>(n, seed, mean, sigma);
	}

	template <class T, bool thread_safe = false>
	T rgumbel(size_t n, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Gumbel_parallel, Gumbel>;
		return internal::generate<T, Dist>(n, seed, mean, sigma);
	}

	template <class T, bool thread_safe = false>
	T rarcsine(size_t n, double min = 0.0, double max = 1.0, Seed *seed = nullptr)
	{
		// thread_safe = true picks the variant that owns its generators
		// instead of sharing the namespace-scope ones. See Random.h.
		using Dist = std::conditional_t<thread_safe, Arcsine_parallel, Arcsine>;
		return internal::generate<T, Dist>(n, seed, min, max);
	}

	template <class T, bool thread_safe = false>
	T rnorm(size_t n, double mean = 0.0, double sd = 1.0, Seed *seed = nullptr)
	{
		// Norm has no parameters of its own - it draws N(0, 1) and the scaling
		// happens here - so there is no constructor to validate in, and this was
		// the only generator with no parameter check at all: Rnorm(n, NA, 1)
		// returned NaN and Rnorm(n, 0, Inf) returned Inf, silently.
		if (!std::isfinite(mean)) internal::bad_param("Norm", "mean", "a finite number", mean);
		if (!std::isfinite(sd) || sd < 0.0) internal::bad_param("Norm", "sd", ">= 0 and finite", sd);

		if constexpr (thread_safe)
		{
			// Its own Ziggurat, so threads share no state. Norm never became one
			// of the templated distribution classes because it holds no
			// parameters - the scaling is here, not in the class - so it was the
			// one generator with no thread-safe path at all, and colRnorm could
			// not have been given parallel = TRUE without racing on the tables
			// that ThreadSanitizer named (zigg/header:95,97,98,99).
			//
			// Not free: zigg::Ziggurat keeps its 768 table entries per object, so
			// this costs about 13 us to construct. Measured against the shared
			// path at ncol = 8, that makes the parallel version slower below
			// about 10000 rows and faster above it.
			Norm z;
			if (seed) z.setSeed(seed);
			auto rng = [mean, sd, &z]() { return mean + sd * z(); };
			return internal::generate<T>(n, rng);
		}
		else
		{
			if(seed) norm.setSeed(seed);
			// Scale here instead of storing mean/sd on the shared global `norm`.
			auto rng = [mean, sd]() { return mean + sd * norm(); };
			return internal::generate<T>(n, rng);
		}
	}

	template <class T>
	T runif_mat(size_t nrow, size_t ncol, double min = 0.0, double max = 1.0, Seed *seed = nullptr)
	{
		unif.set_bounds(min, max);
		if(seed) unif.setSeed(seed);
		return internal::generate<T>(nrow, ncol, unif);
	}

	template <class T>
	T rbeta_mat(size_t nrow, size_t ncol, double alpha, double beta, Seed *seed = nullptr)
	{
		return internal::generate<T, Beta>(nrow, ncol, seed, alpha, beta);
	}

	template <class T>
	T rexp_mat(size_t nrow, size_t ncol, double rate = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Exp>(nrow, ncol, seed, rate);
	}

	template <class T>
	T rchisq_mat(size_t nrow, size_t ncol, double df, Seed *seed = nullptr)
	{
		return internal::generate<T, Chisq>(nrow, ncol, seed, df);
	}

	template <class T>
	T rgamma_mat(size_t nrow, size_t ncol, double shape, double rate = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Gamma>(nrow, ncol, seed, shape, rate);
	}

	template <class T>
	T rgeom_mat(size_t nrow, size_t ncol, double prob, Seed *seed = nullptr)
	{
		return internal::generate<T, Geom>(nrow, ncol, seed, prob);
	}

	template <class T>
	T rcauchy_mat(size_t nrow, size_t ncol, double location = 0.0, double scale = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Cauchy>(nrow, ncol, seed, location, scale);
	}

	template <class T>
	T rt_mat(size_t nrow, size_t ncol, double df, double ncp, Seed *seed = nullptr)
	{
		return internal::generate<T, StudentT>(nrow, ncol, seed, df, ncp);
	}

	template <class T>
	T rpareto_mat(size_t nrow, size_t ncol, double shape = 1.0, double scale = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Pareto>(nrow, ncol, seed, shape, scale);
	}

	template <class T>
	T rfrechet_mat(size_t nrow, size_t ncol, double shape = 1.0, double mean = 0.0, double scale = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Frechet>(nrow, ncol, seed, shape, mean, scale);
	}

	template <class T>
	T rlaplace_mat(size_t nrow, size_t ncol, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Laplace>(nrow, ncol, seed, mean, sigma);
	}

	template <class T>
	T rgumbel_mat(size_t nrow, size_t ncol, double mean = 0.0, double sigma = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Gumbel>(nrow, ncol, seed, mean, sigma);
	}

	template <class T>
	T rarcsine_mat(size_t nrow, size_t ncol, double min = 0.0, double max = 1.0, Seed *seed = nullptr)
	{
		return internal::generate<T, Arcsine>(nrow, ncol, seed, min, max);
	}

	template <class T>
	T rnorm_mat(size_t nrow, size_t ncol, double mean = 0.0, double sd = 1.0, Seed *seed = nullptr)
	{
		if(seed) norm.setSeed(seed);
		// Scale here instead of storing mean/sd on the shared global `norm`.
		auto rng = [mean, sd]() { return mean + sd * norm(); };
		return internal::generate<T>(nrow, ncol, rng);
	}

	
	// Fills `res` in place; see colRng_into.
	template <class Ret, class T>
	void rdiri_into(Ret &res, size_t n, T a, T b, Seed *seed = nullptr){
		typename internal::col<Ret>::type s_res = internal::getVector<typename internal::col<Ret>::type>(n);
		// getVector() does not initialise Armadillo storage (arma::fill::none),
		// so the running row sums must be zeroed before anything accumulates
		// into them. Subscripting works for every supported vector type.
		for (size_t j = 0; j < n; ++j)
		{
			s_res[j] = 0.0;
		}

		colRng_into(res, n, internal::size(a), [&](size_t nc, double shape, double rate, Seed *s){
			typename internal::col<Ret>::type r = rangen2::rgamma<typename internal::col<Ret>::type>(nc, shape, rate, s);
			if constexpr (internal::is_arma_mat<Ret>)
			{
				s_res += r;
			}
			else if constexpr (!internal::is_arma_mat<Ret>)
			{
				s_res = s_res + r;
			}
			return r;
		}, false, 0, seed, a, b);

		if constexpr (internal::is_arma_mat<Ret> )
		{
			res.each_col() /= s_res;
		}
		else if constexpr (internal::is_rcpp_mat<Ret>)
		{
            arma::mat Res = internal::getArmaFrom(res, false);
			arma::vec s_Res = internal::getArmaColFrom(s_res, false);
			Res.each_col() /= s_Res;
		}
		else if constexpr (!internal::is_arma_mat<Ret> && !internal::is_rcpp_mat<Ret>)
		{
			// Each ROW must be divided by its own sum. Column-major linear
			// indexing, as internal::generate already assumes for matrices:
			// res[i * n + j] is row j of column i.
			const size_t nc = internal::ncol<Ret>(res);
			for (size_t i = 0; i < nc; ++i)
			{
				for (size_t j = 0; j < n; ++j)
				{
					res[i * n + j] /= s_res[j];
				}
			}
		}
	}

	// Allocating wrapper, for callers that want the matrix back.
	template <class Ret, class T>
	Ret rdiri(size_t n, T a, T b, Seed *seed = nullptr){
		Ret res = internal::getMatrix<Ret>(n, internal::size(a));
		rdiri_into(res, n, a, b, seed);
		return res;
	}

	// template <class Ret, class T>
	// Ret rdiri_special(size_t n, T a, T b, Seed *seed = nullptr){
	// 	Ret res = internal::getMatrix<Ret>(internal::size(a), n);
	// 	std::vector<Gamma> gammas;
	// 	gammas.reserve(internal::size(a));

	// 	for (size_t i=0; i<internal::size(a); ++i)
	// 	{
	// 		gammas[i] = Gamma(a[i], b[i]);
	// 		if(seed) gammas[i].setSeed(seed);
	// 	}

    //     for (size_t i = 0; i < internal::size(a); ++i)
    //     {
	// 		double s = 0.0;
	// 		arma::colvec r(res.colptr(i), n, false, true);
    //         for(size_t i=0; i< n; ++i){
	// 			double val = gammas[i]();
	// 			r[i] = val;
	// 			s += val;
	// 		}
	// 		r /= s;
    //     }
	// 	return res.t();
	// }
}