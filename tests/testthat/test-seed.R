test_that("new.seed accepts valid input and is reproducible", {
  s <- new.seed(12345)
  expect_s3_class(s, "seed")
  expect_identical(class(s), "seed")

  # A seed built from a value is reproducible; the default one is not.
  expect_identical(Runif(5, 0, 1, seed = new.seed(999)),
                   Runif(5, 0, 1, seed = new.seed(999)))
  expect_false(identical(Runif(5, 0, 1, seed = new.seed()),
                         Runif(5, 0, 1, seed = new.seed())))
})

test_that("new.seed rejects out-of-range and malformed input", {
  expect_error(new.seed(-1))
  expect_error(new.seed(2^64))
  expect_error(new.seed(NA_real_))
  expect_error(new.seed(1:2), "single value")
  expect_error(new.seed("zzz"), "hexadecimal")
  expect_error(new.seed("12g4"), "hexadecimal")
  expect_error(new.seed(""), "hexadecimal")
})

test_that("new.seed takes a hexadecimal string", {
  # The state is stored as hex so a 64-bit value survives R's doubles.
  expect_identical(Runif(5, 0, 1, seed = new.seed("abc")),
                   Runif(5, 0, 1, seed = new.seed(0xabc)))
  expect_identical(Runif(5, 0, 1, seed = new.seed("0xABC")),
                   Runif(5, 0, 1, seed = new.seed("abc")))
  # The top of the 64-bit range is reachable, which a double could not hold.
  expect_silent(new.seed("ffffffffffffffff"))
  expect_match(capture.output(print(new.seed("deadbeef")))[2], "deadbeef")
})

test_that("print.seed returns its argument invisibly", {
  s <- new.seed(7)
  expect_output(print(s))
  invisible(capture.output(vis <- withVisible(print(s))$visible))
  expect_false(vis)
})

test_that("drawing advances the seed state", {
  s <- new.seed(42)
  a <- Runif(5, 0, 1, seed = s)
  b <- Runif(5, 0, 1, seed = s)
  expect_false(identical(a, b))   # the same object must not repeat itself
})
