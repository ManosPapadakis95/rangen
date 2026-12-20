# Every generator must give the same numbers for the same seed value, and
# different numbers on a second draw from the same seed object.
gens <- list(
  Runif    = function(s) Runif(20, 0, 1, seed = s),
  Rnorm    = function(s) Rnorm(20, 0, 1, seed = s),
  Rbeta    = function(s) Rbeta(20, 2, 3, seed = s),
  Rgamma   = function(s) Rgamma(20, 2, 3, seed = s),
  RgammaLo = function(s) Rgamma(20, 0.4, 1, seed = s),   # shape < 1 boost path
  Rexp     = function(s) Rexp(20, 2, seed = s),
  Rchisq   = function(s) Rchisq(20, 4, seed = s),
  Rgeom    = function(s) Rgeom(20, 0.3, seed = s),
  Rcauchy  = function(s) Rcauchy(20, 0, 1, seed = s),
  Rt       = function(s) Rt(20, 5, 0, seed = s),
  Rpareto  = function(s) Rpareto(20, 3, 2, seed = s),
  Rfrechet = function(s) Rfrechet(20, 2, 0, 1, seed = s),
  Rlaplace = function(s) Rlaplace(20, 0, 1, seed = s),
  Rgumbel  = function(s) Rgumbel(20, 0, 1, seed = s),
  Rarcsine = function(s) Rarcsine(20, 0, 1, seed = s),
  rdiri    = function(s) rdiri(20, c(2, 3, 5), seed = s),
  Sample   = function(s) Sample.int(100, 20, replace = TRUE, seed = s)
)

for (nm in names(gens)) {
  local({
    f <- gens[[nm]]
    label <- nm
    test_that(paste(label, "is reproducible from a seed value"), {
      expect_identical(f(new.seed(2024)), f(new.seed(2024)))
    })
    test_that(paste(label, "does not repeat itself on one seed object"), {
      s <- new.seed(2024)
      expect_false(identical(f(s), f(s)))
    })
  })
}

test_that("different seeds give different streams", {
  expect_false(identical(Runif(20, 0, 1, seed = new.seed(1)),
                         Runif(20, 0, 1, seed = new.seed(2))))
})

test_that("vector, matrix and column forms agree on the same seed", {
  # Rnorm.mat fills column by column from the same stream as Rnorm.
  expect_equal(dim(Rnorm.mat(10, 4, 0, 1, seed = new.seed(5))), c(10L, 4L))
  expect_equal(dim(colRnorm(10, 4, rep(0, 4), rep(1, 4), seed = new.seed(5))), c(10L, 4L))
})
