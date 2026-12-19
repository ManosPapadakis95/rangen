#include "rangen.h"
#include <RcppArmadillo.h>

//[[Rcpp::export(name = "Runif", signature = {n, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericVector runif(size_t n, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::runif<Rcpp::NumericVector>(n, min, max, rng.get());
}

//[[Rcpp::export(name = "Rbeta", signature = {n, alpha, beta, seed = new.seed()})]]
Rcpp::NumericVector rbeta(size_t n, double alpha, double beta, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rbeta<Rcpp::NumericVector>(n, alpha, beta, rng.get());
}

//[[Rcpp::export(name = "Rexp", signature = {n, rate = 1, seed = new.seed()})]]
Rcpp::NumericVector rexp(size_t n, double rate, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rexp<Rcpp::NumericVector>(n, rate, rng.get());
}

//[[Rcpp::export(name = "Rchisq", signature = {n, df, seed = new.seed()})]]
Rcpp::NumericVector rchisq(size_t n, double df, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rchisq<Rcpp::NumericVector>(n, df, rng.get());
}

//[[Rcpp::export(name = "Rgamma", signature = {n, shape, rate = 1, seed = new.seed()})]]
Rcpp::NumericVector rgamma(size_t n, double shape, double rate, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgamma<Rcpp::NumericVector>(n, shape, rate, rng.get());
}

//[[Rcpp::export(name = "Rgeom", signature = {n, prob, seed = new.seed()})]]
Rcpp::NumericVector rgeom(size_t n, double prob, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgeom<Rcpp::NumericVector>(n, prob, rng.get());
}

//[[Rcpp::export(name = "Rcauchy", signature = {n, location = 0, scale = 1, seed = new.seed()})]]
Rcpp::NumericVector rcauchy(size_t n, double location, double scale, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rcauchy<Rcpp::NumericVector>(n, location, scale, rng.get());
}

//[[Rcpp::export(name = "Rt", signature = {n, df, ncp, seed = new.seed()})]]
Rcpp::NumericVector rt(size_t n, double df, double ncp, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rt<Rcpp::NumericVector>(n, df, ncp, rng.get());
}

//[[Rcpp::export(name = "Rpareto", signature = {n, shape = 1, scale = 1, seed = new.seed()})]]
Rcpp::NumericVector rpareto(size_t n, double shape, double scale, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rpareto<Rcpp::NumericVector>(n, shape, scale, rng.get());
}

//[[Rcpp::export(name = "Rfrechet", signature = {n, lambda = 1, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rfrechet(size_t n, double lambda, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rfrechet<Rcpp::NumericVector>(n, lambda, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rlaplace", signature = {n, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rlaplace(size_t n, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rlaplace<Rcpp::NumericVector>(n, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rgumbel", signature = {n, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericVector rgumbel(size_t n, double mu, double sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgumbel<Rcpp::NumericVector>(n, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rarcsine", signature = {n, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericVector rarcsine(size_t n, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rarcsine<Rcpp::NumericVector>(n, min, max, rng.get());
}

//[[Rcpp::export(name = "Rnorm", signature = {n, mean = 0, sd = 1, seed = new.seed()})]]
Rcpp::NumericVector rnorm(size_t n, double mean, double sd, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rnorm<Rcpp::NumericVector>(n, mean, sd, rng.get());
}

//[[Rcpp::export(signature = {nrow, ncol, min = rep_len(0, ncol), max = rep_len(1, ncol), seed = new.seed(), parallel = FALSE, cores = 0})]]
Rcpp::NumericMatrix colRunif(size_t nrow, size_t ncol, Rcpp::NumericVector min, Rcpp::NumericVector max, SEXP seed, const bool parallel, const size_t cores)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::runif<arma::colvec>, parallel, cores, rng.get(), min, max, parallel);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, alpha, beta, seed = new.seed()})]]
Rcpp::NumericMatrix colRbeta(size_t nrow, size_t ncol, Rcpp::NumericVector alpha, Rcpp::NumericVector beta, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rbeta<arma::colvec>, false, 0, rng.get(), alpha, beta);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, rate = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRexp(size_t nrow, size_t ncol, Rcpp::NumericVector rate, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rexp<arma::colvec>, false, 0, rng.get(), rate);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, df, seed = new.seed()})]]
Rcpp::NumericMatrix colRchisq(size_t nrow, size_t ncol, Rcpp::NumericVector df, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rchisq<arma::colvec>, false, 0, rng.get(), df);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, shape, rate = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRgamma(size_t nrow, size_t ncol, Rcpp::NumericVector shape, Rcpp::NumericVector rate, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rgamma<arma::colvec>, false, 0, rng.get(), shape, rate);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, prob, seed = new.seed()})]]
Rcpp::NumericMatrix colRgeom(size_t nrow, size_t ncol, Rcpp::NumericVector prob, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rgeom<arma::colvec>, false, 0, rng.get(), prob);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, location = rep_len(0, ncol), scale = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRcauchy(size_t nrow, size_t ncol, Rcpp::NumericVector location, Rcpp::NumericVector scale, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rcauchy<arma::colvec>, false, 0, rng.get(), location, scale);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, df, ncp, seed = new.seed()})]]
Rcpp::NumericMatrix colRt(size_t nrow, size_t ncol, Rcpp::NumericVector df, Rcpp::NumericVector ncp, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rt<arma::colvec>, false, 0, rng.get(), df, ncp);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, shape = rep_len(1, ncol), scale = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRpareto(size_t nrow, size_t ncol, Rcpp::NumericVector shape, Rcpp::NumericVector scale, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rpareto<arma::colvec>, false, 0, rng.get(), shape, scale);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, lambda = rep_len(1, ncol), mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRfrechet(size_t nrow, size_t ncol, Rcpp::NumericVector lambda, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rfrechet<arma::colvec>, false, 0, rng.get(), lambda, mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRlaplace(size_t nrow, size_t ncol, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rlaplace<arma::colvec>, false, 0, rng.get(), mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mu = rep_len(0, ncol), sigma = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRgumbel(size_t nrow, size_t ncol, Rcpp::NumericVector mu, Rcpp::NumericVector sigma, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rgumbel<arma::colvec>, false, 0, rng.get(), mu, sigma);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, min = rep_len(0, ncol), max = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRarcsine(size_t nrow, size_t ncol, Rcpp::NumericVector min, Rcpp::NumericVector max, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rarcsine<arma::colvec>, false, 0, rng.get(), min, max);
    return RRes;
}

//[[Rcpp::export(signature = {nrow, ncol, mean = rep_len(0, ncol), sd = rep_len(1, ncol), seed = new.seed()})]]
Rcpp::NumericMatrix colRnorm(size_t nrow, size_t ncol, Rcpp::NumericVector mean, Rcpp::NumericVector sd, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(nrow,ncol);
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::colRng_into(Res, nrow, ncol, rangen::rnorm<arma::colvec>, false, 0, rng.get(), mean, sd);
    return RRes;
}

//[[Rcpp::export(name = "rdiri", signature = {n, a, b = rep(1, length(a)), seed = new.seed()})]]
Rcpp::NumericMatrix rdiri(size_t n, Rcpp::NumericVector  a, Rcpp::NumericVector b, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    Rcpp::NumericMatrix RRes(n, a.size());
    // View over RRes's memory (copy_aux_mem = false). Relies on C++17 copy elision:
    // do NOT introduce an intermediate variable here or the alias breaks silently.
    arma::mat Res = rangen::internal::getArmaFrom(RRes, false);
    rangen::rdiri_into(Res, n, a, b, rng.get());
    return RRes;
}

//[[Rcpp::export(name = "Runif.mat", signature = {nrow, ncol, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericMatrix runif_mat(size_t nrow, size_t ncol, double min, double max, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::runif_mat<Rcpp::NumericMatrix>(nrow, ncol, min, max, rng.get());
}

//[[Rcpp::export(name = "Rbeta.mat", signature = {nrow, ncol, alpha, beta, seed = new.seed()})]]
Rcpp::NumericMatrix rbeta_mat(size_t nrow, size_t ncol, double alpha, double beta, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rbeta_mat<Rcpp::NumericMatrix>(nrow, ncol, alpha, beta, rng.get());
}

//[[Rcpp::export(name = "Rexp.mat", signature = {nrow, ncol, rate = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rexp_mat(size_t nrow, size_t ncol, double rate, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rexp_mat<Rcpp::NumericMatrix>(nrow, ncol, rate, rng.get());
}

//[[Rcpp::export(name = "Rchisq.mat", signature = {nrow, ncol, df, seed = new.seed()})]]
Rcpp::NumericMatrix rchisq_mat(size_t nrow, size_t ncol, double df, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rchisq_mat<Rcpp::NumericMatrix>(nrow, ncol, df, rng.get());
}

//[[Rcpp::export(name = "Rgamma.mat", signature = {nrow, ncol, shape, rate = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rgamma_mat(size_t nrow, size_t ncol, double shape, double rate, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgamma_mat<Rcpp::NumericMatrix>(nrow, ncol, shape, rate, rng.get());
}

//[[Rcpp::export(name = "Rgeom.mat", signature = {nrow, ncol, prob, seed = new.seed()})]]
Rcpp::NumericMatrix rgeom_mat(size_t nrow, size_t ncol, double prob, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgeom_mat<Rcpp::NumericMatrix>(nrow, ncol, prob, rng.get());
}

//[[Rcpp::export(name = "Rcauchy.mat", signature = {nrow, ncol, location = 0, scale = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rcauchy_mat(size_t nrow, size_t ncol, double location, double scale, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rcauchy_mat<Rcpp::NumericMatrix>(nrow, ncol, location, scale, rng.get());
}

//[[Rcpp::export(name = "Rt.mat", signature = {nrow, ncol, df, ncp, seed = new.seed()})]]
Rcpp::NumericMatrix rt_mat(size_t nrow, size_t ncol, double df, double ncp, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rt_mat<Rcpp::NumericMatrix>(nrow, ncol, df, ncp, rng.get());
}

//[[Rcpp::export(name = "Rpareto.mat", signature = {nrow, ncol, shape = 1, scale = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rpareto_mat(size_t nrow, size_t ncol, double shape, double scale, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rpareto_mat<Rcpp::NumericMatrix>(nrow, ncol, shape, scale, rng.get());
}

//[[Rcpp::export(name = "Rfrechet.mat", signature = {nrow, ncol, lambda = 1, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rfrechet_mat(size_t nrow, size_t ncol, double lambda, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rfrechet_mat<Rcpp::NumericMatrix>(nrow, ncol, lambda, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rlaplace.mat", signature = {nrow, ncol, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rlaplace_mat(size_t nrow, size_t ncol, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rlaplace_mat<Rcpp::NumericMatrix>(nrow, ncol, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rgumbel.mat", signature = {nrow, ncol, mu = 0, sigma = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rgumbel_mat(size_t nrow, size_t ncol, double mu, double sigma, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rgumbel_mat<Rcpp::NumericMatrix>(nrow, ncol, mu, sigma, rng.get());
}

//[[Rcpp::export(name = "Rarcsine.mat", signature = {nrow, ncol, min = 0, max = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rarcsine_mat(size_t nrow, size_t ncol, double min, double max, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rarcsine_mat<Rcpp::NumericMatrix>(nrow, ncol, min, max, rng.get());
}

//[[Rcpp::export(name = "Rnorm.mat", signature = {nrow, ncol, mean = 0, sd = 1, seed = new.seed()})]]
Rcpp::NumericMatrix rnorm_mat(size_t nrow, size_t ncol, double mean, double sd, SEXP seed){
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rnorm_mat<Rcpp::NumericMatrix>(nrow, ncol, mean, sd, rng.get());
}

//[[Rcpp::export(name = "Sample.int", signature = {n, size = n, replace = FALSE, seed = new.seed()})]]
Rcpp::IntegerVector sample_int(size_t n, size_t size, const bool replace, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::sample<Rcpp::IntegerVector>(1, n, size, replace, false, rng.get());
}

//[[Rcpp::export(name = "Sample", signature = {x, size = length(x), replace = FALSE, seed = new.seed()})]]
Rcpp::NumericVector sample(Rcpp::NumericVector x, size_t size, const bool replace, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::sample<Rcpp::NumericVector>(x, size, replace, false, rng.get());
}

//[[Rcpp::export(name = "colSample", signature = {x, size = rep_len(nrow(x), ncol(x)), replace = rep_len(FALSE, ncol(x)), parallel = FALSE, cores = 0, seed = new.seed()})]]
Rcpp::NumericMatrix colSample(Rcpp::NumericMatrix x, Rcpp::NumericVector size, Rcpp::LogicalVector replace, const bool parallel, const size_t cores, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::colSample<Rcpp::NumericMatrix>(x, size, replace, parallel, cores, rng.get());
}

//[[Rcpp::export(name = "rowSample", signature = {x, size = rep_len(ncol(x), nrow(x)), replace = rep_len(FALSE, nrow(x)), parallel = FALSE, cores = 0, seed = new.seed()})]]
Rcpp::NumericMatrix rowSample(Rcpp::NumericMatrix x, Rcpp::NumericVector size, Rcpp::LogicalVector replace, const bool parallel, const size_t cores, SEXP seed)
{
    Rcpp::XPtr<rangen::Seed> rng(seed);
    return rangen::rowSample<Rcpp::NumericMatrix>(x, size, replace, parallel, cores, rng.get());
}

//[[Rcpp::export]]
double nanoTime()
{
    return rangen::get_cur_nano();
}

// [[Rcpp::export(name = "new.seed", signature = {seed = nanoTime()})]]
SEXP new_seed(double seed) {
    auto s = Rcpp::XPtr<rangen::Seed>(new rangen::Seed(static_cast<size_t>(seed)), true);
    s.attr("class") = "seed";
    return s;
}

// [[Rcpp::export(name = "`$.seed`")]]
rangen::pcg32_random_t::type rangen_get_field_from_seed(SEXP seed, std::string name) {
    Rcpp::XPtr<rangen::Seed> s(seed);
    if (name == "state") {
        return s->state;
    }
    if (name == "initialState") {
        return s->initialState;
    }
    Rcpp::stop(
    "Invalid field name. Supported fields are: 'state' and 'initialState'."
    );
    return NA_REAL;
}

// [[Rcpp::export(name = "`$<-.seed`")]]
SEXP rangen_set_field_in_seed(SEXP seed, std::string name, double value) {
    Rcpp::XPtr<rangen::Seed> s(seed);
    if (name == "state") {
        s->state = static_cast<rangen::pcg32_random_t::type>(value);
    }else if (name == "initialState") {
        s->initialState = static_cast<rangen::pcg32_random_t::type>(value);
    }else {
        Rcpp::stop(
        "Invalid field name. Supported fields are: 'state' and 'initialState'."
        );
    }
    return s;
}