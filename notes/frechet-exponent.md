# fix: rfrechet produced Weibull, not Frechet

## The bug

`Frechet::operator()` (Random.h, line 480 on main):

```cpp
return mean + scale * std::pow(-std::log(sunif()), 1.0 / shape);
```

The Frechet CDF is `F(x) = exp(-((x - m)/s)^(-a))`, so its quantile is

```
x = m + s * (-log u)^(-1/a)
```

The exponent is **negative**. With `+1/shape` the function returns
`m + s * (-log u)^(1/a)`, which is a Weibull(shape, scale) variate - a
light-tailed distribution where Frechet is heavy-tailed.

## Evidence

Frechet(shape = 2, loc = 0, scale = 1), 50 000 draws:

| | before | after | expected |
|---|---|---|---|
| mean | 0.8857 | 1.7604 | 1.7725 (= gamma(1/2)) |
| median | 0.8332 | 1.1952 | 1.2011 (= (log 2)^(-1/2)) |
| max | 3.38 | large | heavy tail |
| ks p vs Frechet | **0.0000** | **0.8424** | |
| ks p vs Weibull(2, 1) | **0.7012** | - | |

Before the fix the sample matched Weibull almost perfectly and Frechet not at
all, which is what identified the sign.

After the fix, both parameterisations tested:

```
Rfrechet(2, 0, 1)  ks p = 0.842
Rfrechet(3, 1, 2)  ks p = 0.576
```

## The fix

```cpp
return mean + scale * std::pow(-std::log(this->unif_src()()), -1.0 / shape);
```

Nothing else changes. `Rfrechet`, `Rfrechet.mat` and `colRfrechet` all route
through this one class.

## Note for whoever rebuilds

R package builds do not track header dependencies. This change touches only
`inst/include/rangen/Random.h`, so `R CMD INSTALL` reports `* DONE` without
recompiling anything and the old behaviour persists. Delete `src/*.o` first.
