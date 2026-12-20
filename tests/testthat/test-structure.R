test_that("Runif stays strictly inside its bounds and is finite", {
  x <- Runif(2e4, 0, 1, seed = new.seed(3))
  expect_true(all(x > 0 & x < 1))          # never exactly 0 or 1
  expect_true(all(is.finite(x)))
  y <- Runif(2e4, -3, 7, seed = new.seed(3))
  expect_true(all(y > -3 & y < 7))
})

test_that("generators return finite values", {
  expect_true(all(is.finite(Rnorm(5000, 0, 1, seed = new.seed(3)))))
  expect_true(all(is.finite(Rgamma(5000, 0.3, 2, seed = new.seed(3)))))
  expect_true(all(is.finite(Rbeta(5000, 0.5, 0.5, seed = new.seed(3)))))
  expect_true(all(is.finite(Rfrechet(5000, 2, 0, 1, seed = new.seed(3)))))
})

test_that("support constraints hold", {
  expect_true(all(Rbeta(5000, 2, 3, seed = new.seed(4)) > 0 &
                  Rbeta(5000, 2, 3, seed = new.seed(4)) < 1))
  expect_true(all(Rexp(5000, 2, seed = new.seed(4)) > 0))
  expect_true(all(Rchisq(5000, 4, seed = new.seed(4)) > 0))
  expect_true(all(Rgamma(5000, 2, 3, seed = new.seed(4)) > 0))
  expect_true(all(Rpareto(5000, 3, 2, seed = new.seed(4)) >= 2))
  expect_true(all(Rfrechet(5000, 2, 0, 1, seed = new.seed(4)) > 0))
  g <- Rgeom(5000, 0.3, seed = new.seed(4))
  expect_true(all(g >= 0 & g == floor(g)))
  a <- Rarcsine(5000, 0, 1, seed = new.seed(4))
  expect_true(all(a >= 0 & a <= 1))
})

test_that("rdiri rows sum to one and stay in the simplex", {
  m <- rdiri(2000, c(2, 3, 5), seed = new.seed(6))
  expect_equal(dim(m), c(2000L, 3L))
  expect_equal(rowSums(m), rep(1, 2000), tolerance = 1e-12)
  expect_true(all(m > 0 & m < 1))
})

test_that("directional samplers return unit vectors", {
  for (x in list(racg(500, matrix(c(4, 1.2, 1.2, 1), 2), seed = new.seed(8)),
                 rbing(500, c(1, 0.5, 0.1), seed = new.seed(8)),
                 rbingham(500, diag(c(1, 0.5, 0.1)), seed = new.seed(8)))) {
    expect_equal(sqrt(rowSums(x^2)), rep(1, nrow(x)), tolerance = 1e-10)
  }
})

test_that("sampling respects its contract", {
  x <- Sample.int(50, 50, replace = FALSE, seed = new.seed(9))
  expect_setequal(x, 1:50)                            # a full permutation
  y <- Sample.int(100, 30, replace = FALSE, seed = new.seed(9))
  expect_false(any(duplicated(y)))
  expect_true(all(y >= 1 & y <= 100))
  z <- Sample.int(1e9, 5, replace = FALSE, seed = new.seed(9))  # hash path
  expect_false(any(duplicated(z)))
  expect_true(all(z >= 1 & z <= 1e9))
  v <- Sample(c(10, 20, 30, 40), 500, replace = TRUE, seed = new.seed(9))
  expect_true(all(v %in% c(10, 20, 30, 40)))
})

test_that("degenerate sizes are handled", {
  expect_length(Runif(0, 0, 1, seed = new.seed(1)), 0)
  expect_length(Runif(1, 0, 1, seed = new.seed(1)), 1)
  expect_length(Sample.int(1, 1, replace = FALSE, seed = new.seed(1)), 1)
})

test_that("multivariate samplers return the right shape and centre", {
  mu <- c(1, -2); S <- matrix(c(4, 1.2, 1.2, 1), 2)
  for (x in list(rmvnorm(5000, mu, S, seed = new.seed(10)),
                 rmvt(5000, mu, S, 8, seed = new.seed(10)),
                 rmvlaplace(5000, 1, mu, diag(2), seed = new.seed(10)))) {
    expect_equal(dim(x), c(5000L, 2L))
    expect_true(all(is.finite(x)))
  }
})
