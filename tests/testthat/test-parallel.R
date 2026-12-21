# Every test here needs OpenMP. Without it, parallel = TRUE raises rather than
# falling back to one thread, so these would fail a check on a toolchain that has
# no OpenMP - Apple clang, for one. Detect it the only way R can: ask.
has_openmp <- tryCatch({
  rangen::colRunif(2, 2, c(0, 0), c(1, 1), seed = rangen::new.seed(1),
                   parallel = TRUE, cores = 2)
  TRUE
}, error = function(e) !grepl("requires OpenMP", conditionMessage(e)))

# colRunif is the only export that reaches the parallel path. With a per-column
# seed it must give exactly the sequential result, at any thread count.
test_that("parallel colRunif equals the sequential result", {
  skip_if_not(has_openmp, "built without OpenMP")
  seq1 <- colRunif(500, 8, rep(0, 8), rep(1, 8), seed = new.seed(77))
  for (cores in c(1, 2, 4)) {
    par1 <- colRunif(500, 8, rep(0, 8), rep(1, 8), seed = new.seed(77),
                     parallel = TRUE, cores = cores)
    expect_identical(par1, seq1)
  }
})

test_that("parallel colRunif is reproducible and free of repeated columns", {
  skip_if_not(has_openmp, "built without OpenMP")
  a <- colRunif(2000, 8, rep(0, 8), rep(1, 8), seed = new.seed(5),
                parallel = TRUE, cores = 2)
  b <- colRunif(2000, 8, rep(0, 8), rep(1, 8), seed = new.seed(5),
                parallel = TRUE, cores = 2)
  expect_identical(a, b)
  # Threads sharing one stream used to hand whole columns the same draws.
  expect_equal(sum(duplicated(as.vector(a))), 0)
  expect_true(all(a > 0 & a < 1))
})

test_that("columns of a parallel draw are not correlated", {
  skip_if_not(has_openmp, "built without OpenMP")
  m <- colRunif(4000, 6, rep(0, 6), rep(1, 6), seed = new.seed(13),
                parallel = TRUE, cores = 2)
  r <- cor(m)
  expect_lt(max(abs(r[upper.tri(r)])), 0.1)
})

test_that("cores = 0 means the runtime default, not zero threads", {
  skip_if_not(has_openmp, "built without OpenMP")
  expect_silent(colRunif(100, 4, rep(0, 4), rep(1, 4), seed = new.seed(1),
                         parallel = TRUE, cores = 0))
})

test_that("parallel = TRUE raises when the build has no OpenMP", {
  skip_if(has_openmp, "this build has OpenMP")
  # The decision is to fail loudly rather than run on one thread and let the
  # caller believe otherwise. colSample and rowSample already refused the
  # parallel path on every platform, so this keeps the three consistent.
  expect_error(colRunif(10, 2, c(0, 0), c(1, 1), seed = new.seed(1),
                        parallel = TRUE, cores = 2), "requires OpenMP")
})
