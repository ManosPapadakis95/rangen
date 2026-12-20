# tests: a testthat suite for everything that was verified by hand

Until now nothing in the package tested itself. Every check in this round of
fixes lived in throwaway scripts, so none of it would run again after the next
change. This adds them as `tests/`.

## Layout

`testthat` edition 3, `Suggests: testthat (>= 3.0.0)`.

| file | what it locks in | on CRAN |
|------|------------------|---------|
| `test-seed.R` | seed class, hex input and its validation, 64-bit range, state advances, `print.seed` invisibility | yes |
| `test-reproducibility.R` | 17 generators: same seed value gives the same stream, the same seed *object* does not repeat, different seeds differ | yes |
| `test-errors.R` | parameter-length rejection and recycling, the colSample/rowSample parallel guard, impossible sample sizes, the rmvlaplace determinant gate | yes |
| `test-structure.R` | bounds, supports, finiteness, rdiri rows summing to 1, unit vectors from racg/rbing/rbingham, sampling contracts, n = 0 and n = 1 | yes |
| `test-parallel.R` | parallel colRunif equals the sequential result at 1, 2 and 4 threads, is reproducible, has no duplicate draws, has uncorrelated columns, and accepts cores = 0 | yes |
| `test-distributions.R` | KS against every target CDF, chi-square for Rgeom, vector vs `.mat` vs `colR*` agreement, multivariate moments, sampling uniformity | **no** (`skip_on_cran`) |

The statistical file is random by nature and would be a flaky CRAN failure, so
it is behind `skip_on_cran()`. Run it with `NOT_CRAN=true` or
`testthat::test_local(filter = "distributions")`. Its thresholds are set at
`p > 1e-4` rather than 0.05 - loose enough that a correct generator will
essentially never trip it, tight enough to catch a wrong distribution, which
fails at p = 0.

## Runtime

```
CRAN mode  1.24 s
full       1.54 s
```

`R CMD check --no-manual --no-build-vignettes` (tests enabled): Status: OK.

## Notes on what the tests do and do not assert

They never hardcode expected numbers. Reproducibility is asserted as
self-consistency (same seed, same output) rather than against stored values, so
the suite does not break if the generator is ever deliberately changed, and does
not assume bit-identical doubles across platforms.

Three regression tests point at specific bugs fixed in this round and are worth
keeping even if they look trivial:

- `colRunif(4, 4, rep(0, 2), ...)` must error - it used to read out of bounds.
- `rmvlaplace` with `det(G) != 1` must raise a condition - it used to return a
  character string, and only for valid input.
- `Rfrechet` is checked against `exp(-((x-m)/s)^-a)`, which is what caught the
  sign error that made it a Weibull generator.
