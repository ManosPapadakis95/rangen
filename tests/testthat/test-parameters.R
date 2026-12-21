# Invalid parameters used to be accepted silently. Two of them looped forever:
# Gamma's rejection loop never accepts a negative shape, so R hung and the
# session had to be killed. Rchisq(n, -1) was worse in a quiet way - it returned
# values that looked like a perfectly ordinary sample.
#
# Each distribution validates its own parameters in static members of its own
# class, so the message names the parameter the caller passed, not the
# transformed one the base class received.

test_that("Gamma rejects an invalid shape or rate", {
  expect_error(Rgamma(10, -1, 1, seed = new.seed(1)),  "Gamma: shape must be >= 0")
  expect_error(Rgamma(10, 2, 0, seed = new.seed(1)),   "Gamma: rate must be > 0")
  expect_error(Rgamma(10, 2, -1, seed = new.seed(1)),  "Gamma: rate must be > 0")
  expect_error(Rgamma(10, NaN, 1, seed = new.seed(1)), "Gamma: shape")
  expect_error(Rgamma(10, NA, 1, seed = new.seed(1)),  "Gamma: shape")
  # shape == 0 is valid and returns zeros, as base R's rgamma does.
  expect_equal(Rgamma(5, 0, 1, seed = new.seed(1)), rep(0, 5))
})

test_that("Beta rejects a negative parameter", {
  expect_error(Rbeta(10, -1, 3, seed = new.seed(1)), "Beta: alpha must be >= 0")
  expect_error(Rbeta(10, 2, -3, seed = new.seed(1)), "Beta: beta must be >= 0")
  expect_equal(Rbeta(5, 0, 3, seed = new.seed(1)), rep(0, 5))
})

test_that("Chisq reports df, not the shape it passes on", {
  # GammaT receives df * 0.5, so a check only in GammaT would have said
  # "shape must be >= 0 (got -0.5)" for a caller who wrote df = -1.
  expect_error(Rchisq(10, -1, seed = new.seed(1)), "Chisq: df must be >= 0 \\(got -1")
  expect_equal(Rchisq(5, 0, seed = new.seed(1)), rep(0, 5))
})

test_that("the remaining distributions validate their own parameters", {
  expect_error(Rexp(10, 0, seed = new.seed(1)),          "Exp: rate must be > 0")
  expect_error(Rgeom(10, 0, seed = new.seed(1)),         "Geom: prob must be in \\(0, 1\\]")
  expect_error(Rgeom(10, 1.5, seed = new.seed(1)),       "Geom: prob")
  expect_error(Rt(10, 0, 0, seed = new.seed(1)),         "StudentT: df must be > 0")
  expect_error(Rcauchy(10, 0, -1, seed = new.seed(1)),   "Cauchy: scale must be > 0")
  expect_error(Rpareto(10, -3, 2, seed = new.seed(1)),   "Pareto: shape must be > 0")
  expect_error(Rpareto(10, 3, 0, seed = new.seed(1)),    "Pareto: scale must be > 0")
  expect_error(Rfrechet(10, 0, 0, 1, seed = new.seed(1)),"Frechet: lambda \\(shape\\) must be > 0")
  expect_error(Rfrechet(10, 2, 0, 0, seed = new.seed(1)),"Frechet: sigma \\(scale\\) must be > 0")
  expect_error(Rlaplace(10, 0, 0, seed = new.seed(1)),   "Laplace: sigma must be > 0")
  expect_error(Rgumbel(10, 0, -2, seed = new.seed(1)),   "Gumbel: sigma must be > 0")
  expect_error(Rarcsine(10, 5, 5, seed = new.seed(1)),   "Arcsine: max must be greater than min")
  expect_error(Rarcsine(10, 5, 1, seed = new.seed(1)),   "Arcsine: max")
})

test_that("Runif validates its bounds", {
  expect_error(Runif(3, 5, 3, seed = new.seed(1)),   "Unif: max must be not less than min")
  expect_error(Runif(3, NaN, 1, seed = new.seed(1)), "Unif: min must be a number")
  expect_error(Runif(3, 0, NaN, seed = new.seed(1)), "Unif: max")
  # min == max is a valid degenerate case, as in base R.
  expect_equal(Runif(3, 5, 5, seed = new.seed(1)), rep(5, 3))
})

test_that("every form validates, not just the vector one", {
  expect_error(Rgamma.mat(10, 3, -1, 1, seed = new.seed(1)), "Gamma: shape")
  expect_error(colRgamma(10, 3, rep(-1, 3), rep(1, 3), seed = new.seed(1)), "Gamma: shape")
  expect_error(colRchisq(10, 3, rep(-1, 3), seed = new.seed(1)), "Chisq: df")
  # one bad column out of three is enough
  expect_error(colRgamma(10, 3, c(2, -1, 2), rep(1, 3), seed = new.seed(1)), "Gamma: shape")
})

test_that("the parallel path surfaces the error instead of hanging", {
  expect_error(colRunif(10, 3, rep(NaN, 3), rep(1, 3), seed = new.seed(1),
                        parallel = TRUE, cores = 2), "Unif: min")
  expect_error(colRunif(10, 3, rep(5, 3), rep(3, 3), seed = new.seed(1),
                        parallel = TRUE, cores = 2), "Unif: max")
})

test_that("valid parameters still work after all the checks", {
  expect_length(Rgamma(10, 2, 3, seed = new.seed(1)), 10)
  expect_length(Rgamma(10, 0.4, 1, seed = new.seed(1)), 10)   # shape < 1 boost
  expect_length(Rgeom(10, 1, seed = new.seed(1)), 10)         # prob == 1 is valid
  expect_true(all(is.finite(Runif(100, -3, 7, seed = new.seed(1)))))
})

test_that("rbing rejects Lam that would make its rejection loop never accept", {
  # SigACG = sqrt(1 / (1 + 2 * Lam)). A non-positive entry makes it NaN, so
  # lratio is NaN, `log(sunif()) < NaN` is always false, and the loop never
  # increments i - the function spun forever.
  expect_error(rbing(20, c(-1, -2, -3), seed = new.seed(1)), "greater than -0.5")
  expect_error(rbing(20, c(1, -2, 3), seed = new.seed(1)),   "greater than -0.5")
  expect_error(rbing(20, c(-0.5, 0, 1), seed = new.seed(1)), "greater than -0.5")
  expect_error(rbing(20, c(Inf, 1, 1), seed = new.seed(1)),  "finite")
  expect_error(rbing(20, c(NaN, 1, 1), seed = new.seed(1)),  "finite")
  # just inside the boundary, and the degenerate all-zero case, still work
  expect_equal(dim(rbing(20, c(-0.4, 0, 1), seed = new.seed(1))), c(20L, 4L))
  expect_equal(dim(rbing(20, c(0, 0, 0), seed = new.seed(1))), c(20L, 4L))
})
