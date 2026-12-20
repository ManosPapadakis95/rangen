# Statistical agreement with each target distribution. Slower and inherently
# random, so it is kept off CRAN; run it locally with
#   testthat::test_local(filter = "distributions")
skip_on_cran()

N <- 50000
M <- 4000   # ks.test subsample

ks_ok <- function(x, cdf, ...) {
  p <- suppressWarnings(stats::ks.test(sample(as.vector(x), M), cdf, ...)$p.value)
  expect_gt(p, 1e-4)
}

test_that("univariate generators match their CDF", {
  ks_ok(Runif(N, 0, 1, seed = new.seed(1)),        "punif", 0, 1)
  ks_ok(Runif(N, -3, 7, seed = new.seed(1)),       "punif", -3, 7)
  ks_ok(Rnorm(N, 0, 1, seed = new.seed(1)),        "pnorm", 0, 1)
  ks_ok(Rnorm(N, 5, 2, seed = new.seed(1)),        "pnorm", 5, 2)
  ks_ok(Rbeta(N, 2, 3, seed = new.seed(1)),        "pbeta", 2, 3)
  ks_ok(Rbeta(N, 0.5, 0.5, seed = new.seed(1)),    "pbeta", 0.5, 0.5)
  ks_ok(Rexp(N, 2, seed = new.seed(1)),            "pexp", 2)
  ks_ok(Rchisq(N, 4, seed = new.seed(1)),          "pchisq", 4)
  ks_ok(Rchisq(N, 1, seed = new.seed(1)),          "pchisq", 1)
  ks_ok(Rgamma(N, 2, 3, seed = new.seed(1)),       "pgamma", 2, 3)
  ks_ok(Rgamma(N, 0.4, 1, seed = new.seed(1)),     "pgamma", 0.4, 1)  # shape < 1
  ks_ok(Rcauchy(N, 0, 1, seed = new.seed(1)),      "pcauchy", 0, 1)
  ks_ok(Rcauchy(N, 2, 3, seed = new.seed(1)),      "pcauchy", 2, 3)
  ks_ok(Rt(N, 5, 0, seed = new.seed(1)),           "pt", 5)
  ks_ok(Rt(N, 12, 0, seed = new.seed(1)),          "pt", 12)
})

test_that("generators without a base R CDF match their closed form", {
  ks_ok(Rpareto(N, 3, 2, seed = new.seed(1)),
        function(q) ifelse(q < 2, 0, 1 - (2 / q)^3))
  # Frechet: F(x) = exp(-((x-m)/s)^-a). The quantile exponent is negative;
  # with +1/shape this generator returned Weibull.
  ks_ok(Rfrechet(N, 2, 0, 1, seed = new.seed(1)),
        function(q) ifelse(q <= 0, 0, exp(-q^-2)))
  ks_ok(Rfrechet(N, 3, 1, 2, seed = new.seed(1)),
        function(q) ifelse(q <= 1, 0, exp(-((q - 1) / 2)^-3)))
  ks_ok(Rlaplace(N, 0, 1, seed = new.seed(1)),
        function(q) ifelse(q < 0, 0.5 * exp(q), 1 - 0.5 * exp(-q)))
  ks_ok(Rgumbel(N, 0, 1, seed = new.seed(1)), function(q) exp(-exp(-q)))
  ks_ok(Rarcsine(N, 0, 1, seed = new.seed(1)),
        function(q) ifelse(q <= 0, 0, ifelse(q >= 1, 1, 2 / pi * asin(sqrt(q)))))
})

test_that("Rgeom matches pgeom by chi-square", {
  for (p in c(0.3, 0.05)) {
    x <- Rgeom(N, p, seed = new.seed(1))
    k <- 0:max(10, stats::qgeom(0.999, p))
    o <- table(factor(pmin(x, max(k)), levels = k))
    e <- c(stats::dgeom(k[-length(k)], p), 1 - stats::pgeom(max(k) - 1, p)) * N
    keep <- e >= 5
    expect_gt(stats::chisq.test(o[keep], p = e[keep] / sum(e[keep]))$p.value, 1e-4)
  }
})

test_that("the matrix and column forms follow the same distribution", {
  for (nm in c("beta", "gamma", "cauchy", "exp", "chisq", "laplace",
               "gumbel", "arcsine", "pareto", "frechet", "norm", "unif")) {
    a <- switch(nm, beta = list(2, 3), gamma = list(2, 3), cauchy = list(0, 1),
                exp = list(2), chisq = list(4), laplace = list(0, 1),
                gumbel = list(0, 1), arcsine = list(0, 1), pareto = list(3, 2),
                frechet = list(2, 0, 1), norm = list(0, 1), unif = list(0, 1))
    v <- as.vector(do.call(get(paste0("R", nm)), c(list(40000), a, list(seed = new.seed(1)))))
    m <- as.vector(do.call(get(paste0("R", nm, ".mat")), c(list(5000, 8), a, list(seed = new.seed(1)))))
    cl <- as.vector(do.call(get(paste0("colR", nm)),
                            c(list(5000, 8), lapply(a, function(p) rep_len(p, 8)),
                              list(seed = new.seed(1)))))
    expect_gt(suppressWarnings(stats::ks.test(sample(v, M), sample(m, M))$p.value), 1e-4)
    expect_gt(suppressWarnings(stats::ks.test(sample(v, M), sample(cl, M))$p.value), 1e-4)
  }
})

test_that("rdiri marginals are Beta", {
  a <- c(2, 3, 5)
  m <- rdiri(N, a, seed = new.seed(1))
  for (i in seq_along(a)) ks_ok(m[, i], "pbeta", a[i], sum(a) - a[i])
})

test_that("multivariate samplers have the right moments", {
  mu <- c(1, -2); S <- matrix(c(4, 1.2, 1.2, 1), 2)

  x <- rmvnorm(N, mu, S, seed = new.seed(1))
  expect_equal(colMeans(x), mu, tolerance = 0.05)
  expect_equal(stats::cov(x), S, tolerance = 0.1)

  x <- rmvt(N, mu, S, 8, seed = new.seed(1))          # cov = S * df/(df-2)
  expect_equal(colMeans(x), mu, tolerance = 0.1)
  expect_equal(mean(diag(stats::cov(x)) / diag(S)), 8 / 6, tolerance = 0.1)

  # X = mu + sqrt(Z) * N(0, G), Z ~ Exp(lam): var = G/lam, kurtosis 6 not 3.
  x <- rmvlaplace(N, 1, mu, diag(2), seed = new.seed(1))
  expect_equal(colMeans(x), mu, tolerance = 0.1)
  expect_equal(unname(diag(stats::cov(x))), c(1, 1), tolerance = 0.15)
  kurt <- mean((x[, 1] - mean(x[, 1]))^4) / stats::var(x[, 1])^2
  expect_equal(kurt, 6, tolerance = 1)
  expect_equal(unname(diag(stats::cov(rmvlaplace(N, 4, c(0, 0), diag(2), seed = new.seed(1))))),
               c(0.25, 0.25), tolerance = 0.05)
})

test_that("sampling is uniform", {
  expect_gt(stats::chisq.test(table(Sample.int(10, 100000, replace = TRUE,
                                               seed = new.seed(1))))$p.value, 1e-4)
  expect_gt(stats::chisq.test(table(Sample(c(10, 20, 30, 40), 100000, replace = TRUE,
                                           seed = new.seed(1))))$p.value, 1e-4)
})
