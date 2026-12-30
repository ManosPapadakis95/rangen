# Branch: fix/fill-local-generators
#
# WHAT WAS WRONG
#   rangen2::fill::runif and rangen2::fill::rnorm took a seed but drew from the
#   global rangen2::unif / rangen2::norm. So a seeded fill reseeded the generators
#   that every unseeded draw in the package shares; fill::runif also replaced
#   the global bounds, and left the global pointing at the caller's Seed, which
#   can be destroyed before the next draw.
#
# WHAT CHANGED
#   Both use a local generator when given a seed, seeded exactly as before, so
#   the values they return are the same. fill::runif is local without a seed too
#   (it already took a fresh one); fill::rnorm without a seed still continues
#   the global stream.
#
# These functions are C++ only, so the test compiles a small caller.

test_that("a seeded fill leaves the global generators alone", {
  skip_on_cran()
  skip_if_not_installed("RcppArmadillo")
  skip_if_not_installed("zigg")
  Rcpp::sourceCpp(code = '
    // [[Rcpp::depends(rangen2, RcppArmadillo, zigg)]]
    // [[Rcpp::plugins(cpp17)]]
    #include <RcppArmadillo.h>
    #include <rangen2.h>
    using namespace Rcpp;

    // Six global draws, with or without seeded fills half way through.
    // [[Rcpp::export]]
    List global_draws(bool fill_between) {
      rangen2::Seed g(11), h(12);
      rangen2::unif.set_bounds(0, 1);
      rangen2::unif.setSeed(&g);
      rangen2::norm.setSeed(&h);
      NumericVector u(6), z(6);
      for (int i = 0; i < 6; ++i) {
        if (i == 3 && fill_between) {
          rangen2::Seed s(99);
          NumericVector x(10);
          rangen2::fill::runif(x, 5.0, 9.0, &s);
          rangen2::fill::rnorm(x, 0.0, 1.0, &s);
        }
        u[i] = rangen2::unif();
        z[i] = rangen2::norm();
      }
      rangen2::unif.setSeed(new rangen2::Seed(1), true); // g dies here
      return List::create(u, z);
    }

    // The fill, and the same numbers drawn by hand.
    // [[Rcpp::export]]
    List fill_values() {
      rangen2::Seed a(7), b(7), c(7), d(7);
      NumericVector x(50), y(50), xr(50), yr(50);
      rangen2::fill::runif(x, 2.0, 3.0, &a);
      rangen2::rUniform u(2.0, 3.0); u.setSeed(&b);
      for (auto &e : xr) e = u();
      rangen2::fill::rnorm(y, 1.0, 2.0, &c);
      rangen2::Norm z; z.setSeed(&d);
      for (auto &e : yr) e = 1.0 + 2.0 * z();
      return List::create(x, xr, y, yr);
    }')
  expect_identical(global_draws(TRUE), global_draws(FALSE))
  v <- fill_values()
  expect_identical(v[[1]], v[[2]])
  expect_identical(v[[3]], v[[4]])
})
