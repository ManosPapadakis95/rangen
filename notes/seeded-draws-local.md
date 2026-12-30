# Seeded calls changed the global generators

Every C++ call with a `Seed *` (`rgamma`, `rcauchy`, `fill::rgamma`, `rnorm`,
`sample` with replacement, ...) reseeded the global `rangen::sunif`, `norm`,
`unif` or `irng_rep`, and left it pointing at the caller's `Seed`. If that was a
local variable, the next global draw read freed memory. `fill::runif` and
`fill::rnorm` were already fixed; this covers the rest.

**Now** the `r*`, `r*_mat`, `fill::` functions, `sample` and `rbing` own their
generators. The same seed returns the same numbers as before.

**Why it costs nothing.** A `Norm` took ~14 us to construct, because
`zigg::Ziggurat` recomputes its tables every time. They never change, so they are
computed once and copied. `colRgamma(1000, 8, parallel = TRUE)` on 2 cores went
from 128 to 71 us, so parallel now wins from a few hundred rows, not 10,000.
The threshold in `parallel-benchmark.md` is from before this change.

**Also fixed**
- `colSample` / `rowSample` with `parallel = true` shared one `Seed` between
  threads (data race). Each column or row now has its own. C++ only: from R they
  refuse `parallel = TRUE`.
- `rnorm_mat` (`Rnorm.mat`) and `fill::rnorm` accepted a negative or non-finite
  `sd`. They now raise the same error as `Rnorm`.
- The include guard `RANDOM_GENERATORS_H` was also used by Rfast's `Random.h`;
  in one file the second header was silently skipped. Now `RANGEN_RANDOM_H`.

**Unchanged.** `runif` and `rnorm` without a seed continue the global stream. The
classes `Gamma`, `BetaOne`, ... used directly still share the globals; in a
parallel loop use `Gamma_parallel`, `BetaOne_parallel`, ...
