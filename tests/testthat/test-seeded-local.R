# Branch: fix/seeded-draws-local
#
# WHAT WAS WRONG
#   Every seeded C++ call (rgamma, rcauchy, fill::rgamma, rnorm, sample, ...)
#   reseeded the global generators and left them pointing at the caller's Seed.
#   colSample / rowSample with parallel = true shared one Seed between threads.
#   rnorm_mat and fill::rnorm accepted a negative sd.
#
# These are C++ only, so the test compiles a small caller.

test_that("a seeded call leaves the global generators alone", {
  skip_on_cran()
  skip_if_not_installed("RcppArmadillo")
  skip_if_not_installed("zigg")
  Rcpp::sourceCpp(code = '
    // [[Rcpp::depends(rangen2, RcppArmadillo, zigg)]]
    // [[Rcpp::plugins(cpp17)]]
    // [[Rcpp::plugins(openmp)]]
    #include <RcppArmadillo.h>
    #include <rangen2.h>
    #include <functional>
    using namespace rangen2;
    using V = arma::colvec; using M = arma::mat;

    static std::vector<std::function<void(Seed*)>> calls() {
      return {
        [](Seed *s){ runif<V>(9, 5, 6, false, s); },   [](Seed *s){ rnorm<V>(9, 5, 6, s); },
        [](Seed *s){ rbeta<V>(9, 2, 3, s); },          [](Seed *s){ rexp<V>(9, 2, s); },
        [](Seed *s){ rchisq<V>(9, 2, s); },            [](Seed *s){ rgamma<V>(9, 2, 1, s); },
        [](Seed *s){ rgeom<V>(9, .3, s); },            [](Seed *s){ rcauchy<V>(9, 0, 1, s); },
        [](Seed *s){ rt<V>(9, 5, 0, s); },             [](Seed *s){ rpareto<V>(9, 1, 1, s); },
        [](Seed *s){ rfrechet<V>(9, 1, 0, 1, s); },    [](Seed *s){ rlaplace<V>(9, 0, 1, s); },
        [](Seed *s){ rgumbel<V>(9, 0, 1, s); },        [](Seed *s){ rarcsine<V>(9, 0, 1, s); },
        [](Seed *s){ runif_mat<M>(3, 3, 5, 6, s); },   [](Seed *s){ rnorm_mat<M>(3, 3, 5, 6, s); },
        [](Seed *s){ rgamma_mat<M>(3, 3, 2, 1, s); },  [](Seed *s){ rcauchy_mat<M>(3, 3, 0, 1, s); },
        [](Seed *s){ V x(9); fill::rgamma(x, 2, 1, s); }, [](Seed *s){ V x(9); fill::rcauchy(x, 0, 1, s); },
        [](Seed *s){ V x(9); fill::runif(x, 5, 6, s); },  [](Seed *s){ V x(9); fill::rnorm(x, 5, 6, s); },
        [](Seed *s){ sample<V>(1, 9, 4, true, false, s); }, [](Seed *s){ sample<V>(1, 9, 4, false, false, s); }
      };
    }
    // Global draws after call number k (0 = no call).
    // [[Rcpp::export]]
    Rcpp::NumericVector globals_after(int k) {
      Seed g(11), h(12), i(13);
      sunif.setSeed(&g); norm.setSeed(&h); unif.set_bounds(0, 1); unif.setSeed(&g);
      irng_rep.set_bounds(0, 1000000); irng_rep.setSeed(&i);
      if (k > 0) { Seed s(99); calls()[k - 1](&s); }
      Rcpp::NumericVector r = Rcpp::NumericVector::create(sunif(), norm(), unif(), irng_rep(), sunif(), norm(), unif(), irng_rep());
      sunif.setSeed(new Seed(1), true); unif.setSeed(new Seed(1), true); irng_rep.setSeed(new Seed(1), true);
      return r;
    }
    // [[Rcpp::export]]
    int n_calls() { return calls().size(); }

    // [[Rcpp::export]]
    M sample_par(bool rows, int cores, bool replace) {
      M x(40, 40); for (size_t i = 0; i < x.n_elem; ++i) x[i] = i;
      Seed s(7); std::vector<int> size(40, 30); std::vector<int> rep(40, replace);
      return rows ? rowSample<M>(x, size, rep, true, cores, &s) : colSample<M>(x, size, rep, true, cores, &s);
    }
    // [[Rcpp::export]]
    void bad_sd(bool fill) { Seed s(1); V x(3); if (fill) fill::rnorm(x, 0, -1, &s); else rnorm_mat<M>(2, 2, 0, -1, &s); }
    // Two unseeded Norm objects must not repeat each other.
    // [[Rcpp::export]]
    bool unseeded_differ() { Norm a; Rcpp::Function sleep("Sys.sleep"); sleep(0.001); Norm b; return a() != b(); }')
  for (k in seq_len(n_calls())) expect_identical(globals_after(k), globals_after(0), info = k)
  expect_error(bad_sd(TRUE), "sd must be")
  expect_error(bad_sd(FALSE), "sd must be")
  expect_true(unseeded_differ())

  has_openmp <- tryCatch({ sample_par(TRUE, 1, TRUE); TRUE },
                         error = function(e) !grepl("requires OpenMP", conditionMessage(e)))
  skip_if_not(has_openmp, "built without OpenMP")
  for (rows in c(TRUE, FALSE)) for (replace in c(TRUE, FALSE))
    for (cores in c(2, 3, 8)) for (rep in 1:5)
      expect_identical(sample_par(rows, cores, replace), sample_par(rows, 1, replace))
})
