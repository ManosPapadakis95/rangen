# fix: sample / colSample / rowSample take their containers by const reference (F2)

## What changed

```cpp
Ret sample(T x, ...)                  ->  Ret sample(const T &x, ...)
Ret colSample(T x, S size, L replace, ...)  ->  (const T &x, const S &size, const L &replace, ...)
Ret rowSample(T x, S size, L replace, ...)  ->  (const T &x, const S &size, const L &replace, ...)
```

All three only read their containers (`internal::size(x)`, `x[i]`, `x.col(i)`,
`size[i]`, `replace[i]`), so nothing else had to change.

## One knock-on fix

Indexing a *const* `Rcpp::NumericMatrix` yields `Rcpp::ConstMatrixColumn` /
`ConstMatrixRow` instead of `MatrixColumn` / `MatrixRow`. Those were not in
`internal::is_rcpp_proxy`, so `internal::size()` fell through to the `x.size`
*member* branch, which the proxies do not have:

```
error: cannot convert 'Rcpp::ConstMatrixColumn<14>::size' from type
       'int (Rcpp::ConstMatrixColumn<14>::)() const' to type 'size_t'
```

The six `Const*` proxies were added to the trait.

(Unrelated, left alone: `is_rcpp_proxy` lists `MatrixColumn<STRSXP>` and
`MatrixRow<STRSXP>` twice each. Harmless, but one of each was probably meant to be
another SEXP type.)

## Who this actually helps

Be clear about the size of the win: it is zero for the R exports.

- `Rcpp::NumericVector` is a thin SEXP wrapper, so copying the parameter never
  copied data.
- `x.col(i)` on an `arma::mat` yields a `subview_col`, a lightweight handle, so the
  per-column recursion inside `colSample` was already cheap.
- A **C++ caller** passing an owning container - `arma::vec`, `std::vector` - paid a
  full copy of the population on every call. That is the case this fixes.

## Time (both call shapes in one translation unit, Rfast2 benchmark, min of 50, ms)

Identical call, once through a by-value parameter and once through a const
reference; two independent runs.

| population | arma by value | arma const& | Rcpp by value | Rcpp const& |
|------------|---------------|-------------|---------------|-------------|
| 1e6        | 3.06 / 3.31   | 2.59 / 2.94 | 1.01 / 1.06   | 1.08 / 1.09 |
| 1e7        | 196.5 / 196.5 | 159.4 / 154.9 | 59.5 / 59.8 | 60.9 / 59.8 |

Armadillo population of 1e7: ~20% faster, ~40 ms saved, which is the 80 MB copy.
Rcpp: no difference either way, exactly as expected.

## Memory (peak RSS, separate processes, VmHWM)

`arma::vec` population of 4e7 doubles = 320 MB.

| variant | run 1   | run 2   |
|---------|---------|---------|
| by value | 1322 MB | 1322 MB |
| const&   | 1009 MB | 1009 MB |

312 MB saved - the population copy.

## Correctness

- the 9 reference draws are bit-identical
- `verify.R`: 53 PASS / 0 FAIL
- `R CMD check --no-manual --no-build-vignettes --no-tests`: Status: OK
