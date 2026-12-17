# fill::runif ignored its seed

`rangen::fill::runif` took a `Seed *seed` parameter and never used it. The
global `unif` therefore kept whatever seed the previous call had left on it,
or none at all.

Two ways that showed up, both C++ only — the R exports do not reach
`fill::runif`:

- **Unseeded:** called first in a process with `seed = nullptr`, `unif` has no
  seed, and `pcg32_random_r()` now throws (`Random.h`, unseeded-generator
  check). Before that check it silently returned 0 forever.
- **Stale:** after any seeded call, `unif` still points at that seed. If the
  seed belonged to an R external pointer, the pointer dangles once R collects
  it.

Now uses `internal::set_seed(seed, unif)`, which installs a fresh owned seed
when the caller passes `nullptr`. That is what every other `fill::` function
already does via `generate<T, Generator>(x, seed, ...)`. The ownership check
in `Integer_Core::setSeed` frees the owned seed on the next reseed.

Same pattern, not changed here: the top-level `runif()` and `runif_mat()` use
`if (seed) unif.setSeed(seed);`, so a C++ caller relying on the `nullptr`
default hits the same two cases. R always passes a seed, so the exports are
unaffected.
