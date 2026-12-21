# fix: invalid parameters hung, aborted the session, or passed silently

Found by fuzzing every export with edge arguments. Three severities.

## 1. Two generators looped forever

`Rgamma(n, shape = -1, rate = 1)` and `Rbeta(n, alpha = -1, beta = 3)` never
returned. `Gamma::operator()` is a `while (true)` rejection loop whose acceptance
condition cannot be met for a negative shape, so R hung and the session had to be
killed from outside. Base R warns and returns `NaN`.

## 2. One killed the R session outright

```r
colRunif(10, 4, parallel = TRUE, cores = -1)
```

```
libgomp: Out of memory allocating 996432413784 bytes
```

`cores` was `const size_t`, so -1 wrapped to 18446744073709551615 and reached
`num_threads()`. libgomp answers that by aborting the process. `tryCatch` cannot
intercept it - the session is simply gone, with everything in it.

Note what this also revealed: the apparent protection on `n`, `nrow` and `ncol`
is accidental. `as<size_t>(-1)` wraps there too; the error the user sees
("negative length vectors are not allowed") comes from R's allocator refusing
the resulting size, not from any check.

## 3. Several returned nonsense silently

| call | base R | rangen, before |
|------|--------|----------------|
| `Rchisq(n, df = -1)` | warning + `NaN` | **values in 7.8e-06 … 1697.6** |
| `Rexp(n, rate = 0)` | warning + `NaN` | `Inf` |
| `Rgeom(n, prob = 0)` | warning + `NA` | `-Inf` |
| `Runif(n, 5, 3)` | warning + `NaN` | draws in a reversed range |

`Rchisq(df = -1)` is the dangerous one: the output looks like an ordinary
sample. Nothing anywhere says the parameter was invalid.

Three cases already agreed with base R and are unchanged: `Rgamma(shape = 0)`
and `Rbeta(0, 3)` return zeros, `Rt(df = 0)` returns `NaN`, `Runif(5, 5)`
returns the constant.

## The fix

Each distribution validates its own parameters in **static members of its own
class**, called from the member-initialiser list:

```cpp
template <bool own_rng>
class ChisqT : public GammaT<own_rng>
{
    static double check_df(double v)
    {
        if (std::isnan(v) || v < 0.0) internal::bad_param("Chisq", "df", ">= 0", v);
        return v;
    }
public:
    ChisqT(double df) : GammaT<own_rng>(check_df(df) * 0.5, 0.5) {}
};
```

From the initialiser list, not the constructor body, because a base constructor
runs first: a check only in `GammaT` would have reported `shape must be >= 0
(got -0.5)` to a caller who wrote `df = -1`. Static, so it needs no `this` and
is legal there.

`internal::bad_param` only builds and throws the message - no logic, no
decisions. Keeping that in each class too would mean 26 copies of the same
`throw std::invalid_argument(...)`.

`cores` is now a signed `int` at the R boundary so the error can name the value
the caller typed, plus a ceiling check inside `colRng_into` for C++ callers who
can still hand over a wrapped `size_t`.

## What is checked

| class | rule |
|-------|------|
| Gamma | shape >= 0, rate > 0 |
| Beta | alpha >= 0, beta >= 0 |
| Exp | rate > 0 |
| Chisq | df >= 0 |
| Geom | prob in (0, 1] |
| Cauchy | location a number, scale > 0 |
| StudentT | df > 0, ncp a number |
| Pareto | shape > 0, scale > 0 |
| Frechet | shape > 0, mean a number, scale > 0 |
| Laplace | mean a number, sigma > 0 |
| Gumbel | mean a number, sigma > 0 |
| Arcsine | min a number, max > min |
| uniform | min a number, max >= min |

NaN is rejected everywhere, which also covers R's `NA`.

## Evidence

```
Rgamma(shape=-1)       Gamma: shape must be >= 0 (got -1.000000)
Rchisq(df=-1)          Chisq: df must be >= 0 (got -1.000000)
Rt(df=0)               StudentT: df must be > 0 (got 0.000000)
Runif(3,5,3)           Unif: max must be not less than min (got 3.000000)
cores = -1             cores must be >= 0 (got -1); 0 means the runtime default.
```

All three forms validate - `Rgamma`, `Rgamma.mat` and `colRgamma` alike - since
they share the class, and one bad column out of three is enough. The parallel
path raises the error rather than hanging: the exception travels out through the
`exception_ptr` machinery added for colSample.

No regression: the 9 reference draws are identical and the full suite passes,
with 38 new assertions in `test-parameters.R`.

## A deliberate divergence from base R

`rgamma(n, 2, rate = 0)` returns `Inf` in base R, with no warning. This rejects
it. An infinite draw is not a draw, and it silently poisons everything
downstream. One line in `GammaT::check_rate` reverses that choice if you
disagree.

## Addendum: the message names both parameter names

The R and C++ APIs disagree on three names, which predates this change:

| | R signature | C++ signature |
|---|---|---|
| Frechet | `lambda, mu, sigma` | `shape, mean, scale` |
| Laplace | `mu, sigma` | `mean, sigma` |
| Gumbel | `mu, sigma` | `mean, sigma` |

So `Rfrechet(10, lambda = 0)` first reported "Frechet: shape must be > 0" - a
parameter the caller's signature does not have. The messages now name both:

```
Frechet: lambda (shape) must be > 0 (got 0.000000)
Laplace: mu (mean) must be a number (got nan)
```

Unifying the two vocabularies would be better, but either direction breaks
callers, so it is left as a decision rather than made here.
