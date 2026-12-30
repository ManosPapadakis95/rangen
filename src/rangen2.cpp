#include "rangen2.h"
#include <RcppArmadillo.h>
#include <cmath>
#include <stdexcept>
#include <string>
#include <sstream>
#include <iomanip>

namespace
{
    // R has no 64-bit integer type, so seed values arrive as double. Converting
    // a double to an integer type is undefined behaviour unless the truncated
    // value fits in the target, so negatives, NaN (which NA_real_ is) and
    // out-of-range values have to be rejected BEFORE the cast, not after.
    rangen2::Seed::type seed_from_double(double value, const char *what)
    {
        const std::string field(what);

        if (!std::isfinite(value))
        {
            throw std::invalid_argument(field + " must be a finite number");
        }
        if (value < 0.0)
        {
            throw std::invalid_argument(field + " must not be negative");
        }
        // The cast is defined only while the truncated value fits in the
        // target, i.e. below 2^64. Note this is deliberately the full 64-bit
        // range and not 2^53: the default seed is nanoTime(), roughly 1.8e18
        // today, so a 2^53 ceiling here would reject every call that relies on
        // the default. Values above 2^53 are not exact in a double, which is a
        // separate problem and not one this check should solve.
        if (value >= 18446744073709551616.0)
        {
            throw std::invalid_argument(field + " must be below 2^64");
        }

        return static_cast<rangen2::Seed::type>(value);
    }
    // A seed field is a full-width 64-bit value -- `state` especially, since the
    // LCG drives it across the whole range -- and a double carries only 53 bits
    // of mantissa. Hex text is therefore the only exact way to move these
    // values across the R boundary. This is a transport format only: both
    // fields stay uint64_t in rangen2::Seed, and no draw passes through here.
    std::string seed_to_hex(rangen2::Seed::type value)
    {
        std::ostringstream os;
        os << "0x" << std::hex << std::setw(16) << std::setfill('0') << value;
        return os.str();
    }

    rangen2::Seed::type seed_from_hex(const std::string &text, const std::string &field)
    {
        const std::string bad = field + " is not a valid hexadecimal seed: " + text;

        // stoull would happily wrap a negative value around 2^64.
        if (text.empty() || text.find('-') != std::string::npos)
        {
            throw std::invalid_argument(bad);
        }

        std::size_t used = 0;
        rangen2::Seed::type out = 0;
        try
        {
            out = std::stoull(text, &used, 16); // base 16 accepts an optional 0x prefix
        }
        catch (const std::exception &)
        {
            throw std::invalid_argument(bad); // not a number, or above 2^64
        }
        if (used != text.size())
        {
            throw std::invalid_argument(bad); // trailing characters
        }

        return out;
    }
    // Accepts either the hex text that `$` hands back, or a plain number for
    // convenience. Numbers keep the 2^53 ceiling, since that is the point past
    // which R cannot represent them exactly anyway.
    rangen2::Seed::type seed_from_sexp(SEXP value, const char *what)
    {
        const std::string field(what);

        if (Rf_length(value) != 1)
        {
            throw std::invalid_argument(field + " must be a single value");
        }
        if (TYPEOF(value) == STRSXP)
        {
            return seed_from_hex(Rcpp::as<std::string>(value), field);
        }

        const double number = Rcpp::as<double>(value);

        // Tighter than seed_from_double's 2^64: above 2^53 a double cannot hold
        // consecutive integers, so a number given here would silently become a
        // different seed. Hex has no such limit and is what `$` hands back, so
        // there is now an exact route for large values. Only this path is
        // restricted -- the default seed no longer travels through a double.
        if (number > 9007199254740992.0)
        {
            throw std::invalid_argument(field + " must be at most 2^53 (9007199254740992) when given as a number; pass a hexadecimal string for larger values");
        }

        return seed_from_double(number, what);
    }
}

//[[Rcpp::export(name = "Runif", signature = {n, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericVector runif(size_t n, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    // The fourth parameter of rangen2::runif is 'thread_safe', not 'seed'.
    // Passing rng.get() here converted the pointer to true and left seed null,
    // so Runif ignored its seed entirely and drew from a clock-based one.
    return rangen2::runif<Rcpp::NumericVector>(n, min, max, true, rng.get());
}

//[[Rcpp::export(name = "Rbeta", signature = {n, alpha, beta, seed = new.seed()})]]
Rcpp::NumericVector rbeta(size_t n, double alpha, double beta, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rbeta<Rcpp::NumericVector>(n, alpha, beta, rng.get());
}

//[[Rcpp::export(name = "Rexp", signature = {n, rate = 1, seed = new.seed()})]]
Rcpp::NumericVector rexp(size_t n, double rate, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rexp<Rcpp::NumericVector>(n, rate, rng.get());
}

//[[Rcpp::export(name = "Rchisq", signature = {n, df, seed = new.seed()})]]
Rcpp::NumericVector rchisq(size_t n, double df, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rchisq<Rcpp::NumericVector>(n, df, rng.get());
}

//[[Rcpp::export(name = "Rgamma", signature = {n, shape, rate = 1, seed = new.seed()})]]
Rcpp::NumericVector rgamma(size_t n, double shape, double rate, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgamma<Rcpp::NumericVector>(n, shape, rate, rng.get());
}

//[[Rcpp::export(name = "Rgeom", signature = {n, prob, seed = new.seed()})]]
Rcpp::NumericVector rgeom(size_t n, double prob, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgeom<Rcpp::NumericVector>(n, prob, rng.get());
}

//[[Rcpp::export(name = "Rcauchy", signature = {n, location = 0, scale = 1, seed = new.seed()})]]
Rcpp::NumericVector rcauchy(size_t n, double location, double scale, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rcauchy<Rcpp::NumericVector>(n, location, scale, rng.get());
}

//[[Rcpp::export(name = "Rt", signature = {n, df, ncp, seed = new.seed()})]]
Rcpp::NumericVector rt(size_t n, double df, double ncp, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rt<Rcpp::NumericVector>(n, df, ncp, rng.get());
}

//[[Rcpp::export(name = "Rpareto", signature = {n, shape = 1, scale = 1, seed = new.seed()})]]
Rcpp::NumericVector rpareto(size_t n, double shape, double scale, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rpareto<Rcpp::NumericVector>(n, shape, scale, rng.get());
}

//[[Rcpp::export(name = "Rfrechet", signature = {n, lambda = 1, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rfrechet(size_t n, double lambda, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rfrechet<Rcpp::NumericVector>(n, lambda, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rlaplace", signature = {n, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rlaplace(size_t n, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rlaplace<Rcpp::NumericVector>(n, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rgumbel", signature = {n, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rgumbel(size_t n, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgumbel<Rcpp::NumericVector>(n, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rarcsine", signature = {n, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericVector rarcsine(size_t n, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rarcsine<Rcpp::NumericVector>(n, min, max, rng.get());
}

//[[Rcpp::export(name = "Rnorm", signature = {n, mean = 0, sd = 1, seed = new.seed()})]]
Rcpp::NumericVector rnorm(size_t n, double mean, double sd, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rnorm<Rcpp::NumericVector>(n, mean, sd, rng.get());
}


// cores arrives as a signed int so a negative value can be named in the error.
// Converted to size_t it wraps to ~1.8e19, and num_threads() of that makes
// libgomp abort the whole R session, which no tryCatch can intercept.
static inline size_t checked_cores(const int cores)
{
    if (cores < 0)
        throw std::invalid_argument("cores must be >= 0 (got " + std::to_string(cores) +
                                    "); 0 means the runtime default.");
    return static_cast<size_t>(cores);
}

//[[Rcpp::export(signature = {nrow, ncol, min = rep_len(0, ncol), max = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRunif(size_t nrow, size_t ncol, Rcpp::NumericVector min, Rcpp::NumericVector max, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    rangen2::colRng_into(Res, nrow, ncol, rangen2::runif<arma::colvec>, parallel, checked_cores(cores), rng.get(), min, max, parallel);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, alpha, beta, seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRbeta(size_t nrow, size_t ncol, Rcpp::NumericVector alpha, Rcpp::NumericVector beta, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rbeta<arma::colvec, true>, true, checked_cores(cores), rng.get(), alpha, beta);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rbeta<arma::colvec, false>, false, 0, rng.get(), alpha, beta);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, rate = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRexp(size_t nrow, size_t ncol, Rcpp::NumericVector rate, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rexp<arma::colvec, true>, true, checked_cores(cores), rng.get(), rate);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rexp<arma::colvec, false>, false, 0, rng.get(), rate);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, df, seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRchisq(size_t nrow, size_t ncol, Rcpp::NumericVector df, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rchisq<arma::colvec, true>, true, checked_cores(cores), rng.get(), df);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rchisq<arma::colvec, false>, false, 0, rng.get(), df);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, shape, rate = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRgamma(size_t nrow, size_t ncol, Rcpp::NumericVector shape, Rcpp::NumericVector rate, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgamma<arma::colvec, true>, true, checked_cores(cores), rng.get(), shape, rate);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgamma<arma::colvec, false>, false, 0, rng.get(), shape, rate);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, prob, seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRgeom(size_t nrow, size_t ncol, Rcpp::NumericVector prob, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgeom<arma::colvec, true>, true, checked_cores(cores), rng.get(), prob);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgeom<arma::colvec, false>, false, 0, rng.get(), prob);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, location = rep_len(0, ncol), scale = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRcauchy(size_t nrow, size_t ncol, Rcpp::NumericVector location, Rcpp::NumericVector scale, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rcauchy<arma::colvec, true>, true, checked_cores(cores), rng.get(), location, scale);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rcauchy<arma::colvec, false>, false, 0, rng.get(), location, scale);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, df, ncp, seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRt(size_t nrow, size_t ncol, Rcpp::NumericVector df, Rcpp::NumericVector ncp, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rt<arma::colvec, true>, true, checked_cores(cores), rng.get(), df, ncp);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rt<arma::colvec, false>, false, 0, rng.get(), df, ncp);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, shape = rep_len(1, ncol), scale = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRpareto(size_t nrow, size_t ncol, Rcpp::NumericVector shape, Rcpp::NumericVector scale, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rpareto<arma::colvec, true>, true, checked_cores(cores), rng.get(), shape, scale);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rpareto<arma::colvec, false>, false, 0, rng.get(), shape, scale);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, lambda = rep_len(1, ncol), mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRfrechet(size_t nrow, size_t ncol, Rcpp::NumericVector lambda, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rfrechet<arma::colvec, true>, true, checked_cores(cores), rng.get(), lambda, mu, sigma);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rfrechet<arma::colvec, false>, false, 0, rng.get(), lambda, mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRlaplace(size_t nrow, size_t ncol, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rlaplace<arma::colvec, true>, true, checked_cores(cores), rng.get(), mu, sigma);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rlaplace<arma::colvec, false>, false, 0, rng.get(), mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRgumbel(size_t nrow, size_t ncol, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgumbel<arma::colvec, true>, true, checked_cores(cores), rng.get(), mu, sigma);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rgumbel<arma::colvec, false>, false, 0, rng.get(), mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, min = rep_len(0, ncol), max = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRarcsine(size_t nrow, size_t ncol, Rcpp::NumericVector min, Rcpp::NumericVector max, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rarcsine<arma::colvec, true>, true, checked_cores(cores), rng.get(), min, max);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rarcsine<arma::colvec, false>, false, 0, rng.get(), min, max);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mean = rep_len(0, ncol), sd = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRnorm(size_t nrow, size_t ncol, Rcpp::NumericVector mean, Rcpp::NumericVector sd, SEXP seed, const bool parallel, const int cores)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    // The generator has to be chosen at run time, so both instantiations
    // are named: <true> owns its generators, <false> shares the globals.
    if (parallel)
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rnorm<arma::colvec, true>, true, checked_cores(cores), rng.get(), mean, sd);
    else
        rangen2::colRng_into(Res, nrow, ncol, rangen2::rnorm<arma::colvec, false>, false, 0, rng.get(), mean, sd);
    return RRes;
}

//[[Rcpp::export(name = "rdiri", signature = {n, a, b = rep(1, length(a)), seed = new.seed()})]]
Rcpp::NumericMatrix rdiri(size_t n, Rcpp::NumericVector  a, Rcpp::NumericVector b, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(n, a.size());
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen2::internal::getArmaFrom(RRes, false);
    rangen2::rdiri_into(Res, n, a, b, rng.get());
    return RRes;
}

//[[Rcpp::export(name = "Runif.mat", signature = {nrow, ncol, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericMatrix runif_mat(size_t nrow, size_t ncol, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::runif_mat<Rcpp::NumericMatrix>(nrow, ncol, min, max, rng.get());
}

//[[Rcpp::export(name = "Rbeta.mat", signature = {nrow, ncol, alpha, beta, seed = new.seed()})]]
Rcpp::NumericMatrix rbeta_mat(size_t nrow, size_t ncol, double alpha, double beta, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rbeta_mat<Rcpp::NumericMatrix>(nrow, ncol, alpha, beta, rng.get());
}

//[[Rcpp::export(name = "Rexp.mat", signature = {nrow, ncol, rate = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rexp_mat(size_t nrow, size_t ncol, double rate, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rexp_mat<Rcpp::NumericMatrix>(nrow, ncol, rate, rng.get());
}

//[[Rcpp::export(name = "Rchisq.mat", signature = {nrow, ncol, df, seed = new.seed()})]]
Rcpp::NumericMatrix rchisq_mat(size_t nrow, size_t ncol, double df, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rchisq_mat<Rcpp::NumericMatrix>(nrow, ncol, df, rng.get());
}

//[[Rcpp::export(name = "Rgamma.mat", signature = {nrow, ncol, shape, rate = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rgamma_mat(size_t nrow, size_t ncol, double shape, double rate, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgamma_mat<Rcpp::NumericMatrix>(nrow, ncol, shape, rate, rng.get());
}

//[[Rcpp::export(name = "Rgeom.mat", signature = {nrow, ncol, prob, seed = new.seed()})]]
Rcpp::NumericMatrix rgeom_mat(size_t nrow, size_t ncol, double prob, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgeom_mat<Rcpp::NumericMatrix>(nrow, ncol, prob, rng.get());
}

//[[Rcpp::export(name = "Rcauchy.mat", signature = {nrow, ncol, location = 0, scale = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rcauchy_mat(size_t nrow, size_t ncol, double location, double scale, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rcauchy_mat<Rcpp::NumericMatrix>(nrow, ncol, location, scale, rng.get());
}

//[[Rcpp::export(name = "Rt.mat", signature = {nrow, ncol, df, ncp, seed = new.seed()})]]
Rcpp::NumericMatrix rt_mat(size_t nrow, size_t ncol, double df, double ncp, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rt_mat<Rcpp::NumericMatrix>(nrow, ncol, df, ncp, rng.get());
}

//[[Rcpp::export(name = "Rpareto.mat", signature = {nrow, ncol, shape = 1, scale = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rpareto_mat(size_t nrow, size_t ncol, double shape, double scale, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rpareto_mat<Rcpp::NumericMatrix>(nrow, ncol, shape, scale, rng.get());
}

//[[Rcpp::export(name = "Rfrechet.mat", signature = {nrow, ncol, lambda = 1, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rfrechet_mat(size_t nrow, size_t ncol, double lambda, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rfrechet_mat<Rcpp::NumericMatrix>(nrow, ncol, lambda, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rlaplace.mat", signature = {nrow, ncol, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rlaplace_mat(size_t nrow, size_t ncol, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rlaplace_mat<Rcpp::NumericMatrix>(nrow, ncol, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rgumbel.mat", signature = {nrow, ncol, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rgumbel_mat(size_t nrow, size_t ncol, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rgumbel_mat<Rcpp::NumericMatrix>(nrow, ncol, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rarcsine.mat", signature = {nrow, ncol, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rarcsine_mat(size_t nrow, size_t ncol, double min, double max, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rarcsine_mat<Rcpp::NumericMatrix>(nrow, ncol, min, max, rng.get());
}

//[[Rcpp::export(name = "Rnorm.mat", signature = {nrow, ncol, mean = 0, sd = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rnorm_mat(size_t nrow, size_t ncol, double mean, double sd, SEXP seed){
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rnorm_mat<Rcpp::NumericMatrix>(nrow, ncol, mean, sd, rng.get());
}

//[[Rcpp::export(name = "Sample.int", signature = {n, size = n, replace = FALSE, seed = new.seed()})]]
Rcpp::IntegerVector sample_int(size_t n, size_t size, const bool replace, SEXP seed)
{
    // The result is an IntegerVector and R integers are 32-bit signed, so a
    // population above INT32_MAX cannot be represented in the return type at
    // all. Previously n wrapped negative in the int32_t bounds conversion and
    // the function returned garbage.
    if (n > 2147483647u)
    {
        throw std::invalid_argument("'n' must be at most 2147483647 (.Machine$integer.max)");
    }

    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::sample<Rcpp::IntegerVector>(1, n, size, replace, false, rng.get());
}

//[[Rcpp::export(name = "Sample", signature = {x, size = length(x), replace = FALSE, seed = new.seed()})]]
Rcpp::NumericVector sample(Rcpp::NumericVector x, size_t size, const bool replace, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::sample<Rcpp::NumericVector>(x, size, replace, false, rng.get());
}

//[[Rcpp::export(name = "colSample", signature = {x, size = rep_len(nrow(x), ncol(x)), replace = rep_len(FALSE, ncol(x)), parallel = FALSE, cores = 0, seed = new.seed()})]]
Rcpp::NumericMatrix colSample(Rcpp::NumericMatrix x, Rcpp::NumericVector size, Rcpp::LogicalVector replace, const bool parallel, const int cores, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::colSample<Rcpp::NumericMatrix>(x, size, replace, parallel, checked_cores(cores), rng.get());
}

//[[Rcpp::export(name = "rowSample", signature = {x, size = rep_len(ncol(x), nrow(x)), replace = rep_len(FALSE, nrow(x)), parallel = FALSE, cores = 0, seed = new.seed()})]]
Rcpp::NumericMatrix rowSample(Rcpp::NumericMatrix x, Rcpp::NumericVector size, Rcpp::LogicalVector replace, const bool parallel, const int cores, SEXP seed)
{
    Rcpp::XPtr<rangen2::Seed> rng(seed);
    return rangen2::rowSample<Rcpp::NumericMatrix>(x, size, replace, parallel, checked_cores(cores), rng.get());
}

//[[Rcpp::export]]
double nanoTime()
{
    return rangen2::get_cur_nano();
}

// [[Rcpp::export(name = "new.seed", signature = {seed = NULL})]]
SEXP new_seed(SEXP seed) {
    // NULL means "seed from the clock", taken here rather than through R's
    // nanoTime(): at the current epoch the gap between adjacent doubles is 256,
    // so routing nanoseconds through R discards the low 8 bits -- precisely the
    // jitter that makes two successive default seeds differ.
    const rangen2::Seed::type value = (seed == R_NilValue)
        ? rangen2::get_cur_nano()
        : seed_from_sexp(seed, "seed");

    auto s = Rcpp::XPtr<rangen2::Seed>(new rangen2::Seed(value), true);
    s.attr("class") = "seed";
    return s;
}

// [[Rcpp::export(name = "`$.seed`")]]
std::string rangen_get_field_from_seed(SEXP seed, std::string name) {
    Rcpp::XPtr<rangen2::Seed> s(seed);
    if (name == "state") {
        return seed_to_hex(s->state);
    }
    if (name == "initialState") {
        return seed_to_hex(s->initialState);
    }
    throw std::invalid_argument("Invalid field name. Supported fields are: 'state' and 'initialState'.");
}

// [[Rcpp::export(name = "`$<-.seed`")]]
SEXP rangen_set_field_in_seed(SEXP seed, std::string name, SEXP value) {
    Rcpp::XPtr<rangen2::Seed> s(seed);
    if (name == "state") {
        s->state = seed_from_sexp(value, "state");
    }else if (name == "initialState") {
        s->initialState = seed_from_sexp(value, "initialState");
    }else {
        throw std::invalid_argument("Invalid field name. Supported fields are: 'state' and 'initialState'.");
    }
    return s;
}