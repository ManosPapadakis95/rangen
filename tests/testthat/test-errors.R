test_that("colRng rejects a parameter vector that is neither length 1 nor ncol", {
  # Was an out-of-bounds read: colRunif(4, 3, 0, 1) filled column 1 and left the
  # rest holding uninitialised memory.
  expect_error(colRunif(4, 4, rep(0, 2), rep(1, 2), seed = new.seed(1)),
               "one value per column")
  expect_error(colRunif(4, 4, rep(0, 3), rep(1, 3), seed = new.seed(1)),
               "one value per column")
  expect_error(colRunif(4, 4, rep(0, 2), rep(1, 2), seed = new.seed(1),
                        parallel = TRUE, cores = 2),
               "one value per column")
})

test_that("a single colRng parameter is recycled across columns", {
  expect_identical(colRunif(4, 3, 0, 1, seed = new.seed(1)),
                   colRunif(4, 3, rep(0, 3), rep(1, 3), seed = new.seed(1)))
  m <- colRunif(20, 5, 2, 7, seed = new.seed(1))
  expect_true(all(m > 2 & m < 7))
})

test_that("a parameter vector longer than ncol is accepted", {
  expect_silent(colRunif(4, 2, rep(0, 5), rep(1, 5), seed = new.seed(1)))
})

test_that("colSample and rowSample refuse the parallel path", {
  x <- matrix(runif(100), 20, 5)
  expect_error(colSample(x, rep(5, 5), rep(TRUE, 5), seed = new.seed(1),
                         parallel = TRUE, cores = 2),
               "thread safe")
  expect_error(rowSample(x, rep(2, 20), rep(TRUE, 20), seed = new.seed(1),
                         parallel = TRUE, cores = 2),
               "thread safe")
})

test_that("sampling without replacement rejects an impossible size", {
  expect_error(Sample.int(5, 10, replace = FALSE, seed = new.seed(1)))
})

test_that("rmvlaplace requires determinant 1 and raises a condition", {
  # The test used to be inverted and returned a character string instead of
  # raising: det(G) == 1 errored and every invalid matrix was accepted.
  expect_error(rmvlaplace(5, 1, c(0, 0), diag(c(3, 3)), seed = new.seed(1)),
               "determinant")
  expect_true(is.matrix(rmvlaplace(5, 1, c(0, 0), diag(2), seed = new.seed(1))))
  expect_true(is.matrix(rmvlaplace(5, 1, c(0, 0), diag(c(2, 0.5)), seed = new.seed(1))))
  expect_true(is.matrix(rmvlaplace(5, 1, c(0, 0), matrix(c(2, 1, 1, 1), 2), seed = new.seed(1))))
})
