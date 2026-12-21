# feat: parallel in every colR* export

`colRunif` was the only one of the fourteen with `parallel` and `cores`. The
other thirteen always ran sequentially, even though the classes have been able
to support threads since the per-object generators landed.

This was deferred until it had been measured. The measurement is in
`notes/parallel-benchmark.md`; the short version is that it pays from about
10,000 rows upward for every distribution.

## The change

```cpp
// The generator has to be chosen at run time, so both instantiations
// are named: <true> owns its generators, <false> shares the globals.
if (parallel)
    rangen::colRng_into(Res, nrow, ncol, rangen::rbeta<arma::colvec, true>, true, checked_cores(cores), rng.get(), alpha, beta);
else
    rangen::colRng_into(Res, nrow, ncol, rangen::rbeta<arma::colvec, false>, false, 0, rng.get(), alpha, beta);
```

`parallel` arrives as a runtime value, so both template instantiations have to be
named and chosen with an `if`. That is also why `cores` goes through
`checked_cores`, which rejects a negative value before it can wrap to ~1.8e19 and
make libgomp abort the session.

Thirteen exports, their `Rcpp::export` signatures, `RcppExports`, and the usage
block and argument docs in `Runif.Rd`.

## Verified

Every export, 2000 x 8, two threads:

| | duplicates, sequential | duplicates, parallel | reproducible | parallel == sequential |
|---|---|---|---|---|
| all 14 | 0 | 0 | TRUE | **TRUE** |

(`colRgeom` shows 15975 duplicates in both columns, which is what a discrete
distribution does; the two agree exactly.)

A new test repeats that for all fourteen at 1, 2 and 4 threads, behind the
OpenMP guard. Defaults are unchanged, so the nine reference draws are identical
and the rest of the suite is untouched.

## What the docs now say

The `parallel` entry no longer claims to be `colRunif` only, and states the
threshold, the six distributions where small cases are slightly negative, and
that a build without OpenMP raises rather than running on one thread.
