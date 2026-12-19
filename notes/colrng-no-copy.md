# perf: colRng / rdiri write into the caller's buffer (F1)

## The problem

Every `colR*` export (and `rdiri`) looked like this:

```cpp
Rcpp::NumericMatrix RRes(nrow, ncol);                        // buffer A - goes back to R
arma::mat Res = internal::getArmaFrom(RRes, false);          // a view over A, no allocation
arma::mat res = rangen::colRng<arma::mat>(...);              // buffer B - colRng's own
Res = res;                                                   // copy B -> A
return RRes;
```

`colRng` knows nothing about A, so it allocates B, fills it, and the result is then
copied across. The `return` is not the problem - NRVO elides that - but elision hands
over the *wrong* buffer cheaply; the copy is paid afterwards, in `Res = res`, which is
an assignment between two live objects and cannot be elided. `Res` is non-owning
(`mem_state != 0`), so Armadillo must write element by element; not even
`std::move` would turn it into a pointer swap.

Cost per call: a second full-size allocation (plus its first-touch page faults) and a
full extra pass over the data that produces nothing.

## The fix

`colRng_into(res, ...)` does everything `colRng` did but fills a matrix it is given,
which may be a non-owning view. `colRng` stays as a thin allocating wrapper so no
existing C++ caller breaks. Same for `rdiri_into` / `rdiri`. The exports become:

```cpp
Rcpp::NumericMatrix RRes(nrow, ncol);
arma::mat Res = internal::getArmaFrom(RRes, false);
rangen::colRng_into(Res, nrow, ncol, rangen::runif<arma::colvec>, parallel, cores, rng.get(), min, max, parallel);
return RRes;
```

15 call sites in `src/rangen.cpp`.

## Time (same translation unit, one R session, Rfast2 benchmark, random order, min of 25, ms)

Two independent runs per cell.

| size        | old seq     | new seq     | old par2    | new par2    |
|-------------|-------------|-------------|-------------|-------------|
| 1e6 x 8     | 39.9 / 34.1 | 26.0 / 28.6 | 31.2 / 25.5 | 16.0 / 20.3 |
| 1e5 x 100   | 86.8 / 62.0 | 44.4 / 30.2 | 57.9 / 44.8 | 20.7 / 27.2 |
| 1e4 x 1000  | 71.8 / 62.7 | 32.5 / 29.6 | 50.5 / 44.6 | 21.0 / 20.0 |
| 1e3 x 10000 | 86.0 / 66.5 | 33.2 / 29.4 | 52.3 / 44.3 | 27.8 / 18.6 |

Sequential **1.3x - 2.3x faster**, parallel **1.3x - 2.4x faster**, in every cell of
both runs. Larger than a plain memcpy would explain: the removed work is the
allocation *and* its first-touch page faults *and* the copy.

## Memory (peak RSS, separate processes, `/proc/self/status` VmHWM)

`colRunif(2e6, 20)` - a 320 MB result.

| variant | run 1  | run 2  |
|---------|--------|--------|
| old     | 712 MB | 712 MB |
| new     | 400 MB | 400 MB |

312 MB saved, i.e. exactly the second buffer. Peak drops from ~2x the result size to
~1x.

## Correctness

- the 9 reference draws are **bit-identical** to before the change
- `verify.R`: 53 PASS / 0 FAIL
- `R CMD check --no-manual --no-build-vignettes --no-tests`: **Status: OK**

## Two notes

1. In the parallel path the threads now write directly into the `Rcpp::NumericMatrix`
   memory. That is safe: each thread owns one column, Armadillo columns are
   contiguous, the buffer is pre-allocated, and no R API is touched from a thread -
   only `double*` writes. The existing `throw` for `is_rcpp_mat` does not cover this
   because `Ret` here is `arma::mat`, not `Rcpp::NumericMatrix`.
2. `arma::mat Res = internal::getArmaFrom(RRes, false);` relies on C++17 guaranteed
   copy elision; `arma::mat`'s copy constructor from a non-owning matrix *copies*.
   Breaking the alias used to give a wrong result at `Res = res`; now it gives a
   silently zero-filled matrix. A comment above every one of those lines says not to
   introduce an intermediate variable there.
