# fix: +-Inf parameters, and Rgeom's lost precision

Second pass of the fuzz sweep, after the hangs were gone.

## 1. The checks tested NaN only, so +-Inf passed

`std::isnan(v)` is not `!std::isfinite(v)`. Every parameter check accepted
infinities, and 31 different calls came back as `Inf` or `NaN` output:

```
Runif(max=Inf)        Inf in output 100 of 100
Rnorm(mean=Inf)       Inf in output 100 of 100
Rbeta(alpha=Inf)      NA/NaN in output 100 of 100
Rcauchy(scale=Inf)    Inf in output 100 of 100
Rt(df=Inf)            NA/NaN in output 100 of 100
...
```

All 22 checks now require a finite value.

## 2. Rnorm had no checks at all

`Norm` holds no parameters - it draws N(0, 1) and `rnorm` scales the result -
so there was no constructor to validate in, and it was the only generator with
nothing:

```r
Rnorm(10, NA, 1)    # NaN, silently
Rnorm(10, 0, Inf)   # Inf, silently
Rnorm(10, 0, -1)    # a sample with a negated sign, silently
```

The check went into `rnorm` itself, next to the scaling.

## 3. Rgeom returned -Inf for a small prob

```cpp
GeomT(double prob) : lambda(std::log(1 - prob)) {}
```

For `prob` below about 1e-16 the subtraction rounds to exactly 1:

| prob | `1 - prob == 1` | `log(1 - prob)` | `log1p(-prob)` |
|------|-----------------|-----------------|----------------|
| 1e-10 | FALSE | -1e-10 | -1e-10 |
| 1e-16 | FALSE | -1.11022e-16 | -1e-16 |
| **1e-17** | **TRUE** | **0** | -1e-17 |
| 1e-300 | TRUE | 0 | -1e-300 |

With `lambda == 0`, `log(U) / lambda` is `-Inf` and `floor(-Inf)` is `-Inf` - a
draw outside the support, since the geometric is non-negative. `log1p(-prob)` is
the function for exactly this.

| prob | before | after | base R |
|------|--------|-------|--------|
| 1e-10 | ok | 1.2e+09 | 1.2e+10 |
| 1e-17 | **-Inf** | 1.2e+16 | 9.3e+16 |
| 1e-300 | **-Inf** | 1.2e+299 | 8.9e+299 |

Different values because the streams differ; the point is the magnitude, which
is now ~1/prob as it should be.

## What the sweep still reports, correctly

Five entries remain, and all five are right:

| call | output | why it is correct |
|------|--------|-------------------|
| `Rpareto(shape=1e-300)` | Inf | `scale * (1-U)^(-1/shape)` genuinely overflows |
| `Rt(df=1e-300)` | Inf | base R returns `+-Inf` here too |
| `Rgeom(prob=1e-300)` | ~1e299 | no longer Inf; matches base R's magnitude |
| `Rfrechet(lambda=1e-300)` | Inf | same overflow, shape -> 0 |
| `Sample(c(1, NA, 3))` | NA | sampling a vector holding NA returns NA, as base R does |

The fuzz sweep now runs to completion: 363 probes, no hang, no crash.
