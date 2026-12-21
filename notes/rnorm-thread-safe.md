# fix: rnorm had no thread-safe path at all

## What was missing

Thirteen distribution classes gained a `<true>` instance that owns its
generators. `rnorm` was not among them, and the reason is that `Norm` is not one
of those classes: it holds no parameters, because the mean and sd are applied
*outside* it.

```cpp
if (seed) norm.setSeed(seed);
auto rng = [mean, sd]() { return mean + sd * norm(); };   // the namespace global
return internal::generate<T>(n, rng);
```

So every normal draw went through the one shared `Norm`, with no way to ask for
anything else. `colRnorm` could not have been given `parallel = TRUE` without
racing on the Ziggurat tables that ThreadSanitizer named
(`zigg/header:95,97,98,99`).

This surfaced while building the benchmark harness for all fourteen
distributions: there was no `rnorm<T, true>` to call.

## The fix

The same `thread_safe` template parameter the other `r*` functions take, with
`if constexpr` choosing between a local `Norm` and the global one. Call sites are
unaffected: `rangen::rnorm<arma::colvec>` still means the shared path.

## Evidence

`colRnorm(5000, 8)`, parallel, 2 threads:

| | duplicates | reproducible | parallel == sequential |
|---|---|---|---|
| shared (before) | **756** | **FALSE** | **FALSE** |
| own (after) | **0** | TRUE | TRUE |

N(5, 2) from the parallel path: mean 5.0021, sd 1.9998, ks p = 0.193.

Reference draws identical, full suite passes.

## The cost, measured

`zigg::Ziggurat` keeps its 768 table entries per object, so a local `Norm` costs
about 13 us to construct, once per column. Against the shared path at
`ncol = 8`:

| nrow | sequential | parallel | speedup |
|------|-----------|----------|---------|
| 1e3 | 0.07 ms | 0.11 ms | **0.65** |
| 1e4 | 0.71 ms | 0.58 ms | 1.22 |
| 1e5 | 8.18 ms | 5.46 ms | 1.50 |
| 1e6 | 89.25 ms | 56.46 ms | 1.58 |

Below about 10000 rows the construction costs more than the threads save. That
is the same effect the Gamma family shows, and hoisting the distribution object
out of the per-column loop - one per thread instead of one per column - would
remove it for all of them.
