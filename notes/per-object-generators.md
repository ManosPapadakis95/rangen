# fix: every distribution can own its generators (C2)

## The problem

`internal::Integer_Core` holds no randomness of its own - only a pointer:

```cpp
mutable Seed *rng = nullptr;
```

so `sunif.setSeed(s)` does not copy anything, it *points* the one
namespace-scope `rangen::sunif` at `s`. Eleven distribution classes did that.
From two threads:

```
thread 0:  sunif.rng = &seeds[0]
thread 1:  sunif.rng = &seeds[1]      // same field, overwritten
both:      sunif()  ->  seeds[1]
```

Both threads draw from the same `Seed`: the C1 bug one level up. C1 gave each
column its own `Seed`; the *pointer* to it stayed shared. `rangen::norm` is
worse - its state is the Ziggurat's own counters, written by every draw.

Unreachable from R: only `colRunif` reaches the parallel path, and `runif`
already had a `thread_safe` switch that builds a local `rUniform`. Every other
`colR*` export passes `false, 0`. It was open to C++ callers of the public
`colRng`, who could not avoid it because no other `r*` function had that switch.

## What changed

Each distribution is now a template on one `bool`, and takes its generators from
a base chosen by that flag:

```cpp
template <bool own_rng> class GammaT : protected internal::GeneratorSource<own_rng> { ... };
using Gamma          = GammaT<false>;   // the namespace globals, as before
using Gamma_parallel = GammaT<true>;    // its own rUniform + Norm
```

`internal::SharedUniform` / `SharedGenerators` hold no data members, so the
empty base optimisation (guaranteed by the Itanium C++ ABI) leaves `<false>`
byte-identical in size to the old plain classes - measured below.

The bodies reach their generators through `this->unif_src()()` and
`this->norm_src()()` rather than naming the globals directly. That is required,
not cosmetic: unqualified lookup in a template does **not** find a dependent
base's member, so plain `sunif` would have bound to the global in the `<true>`
instance too.

`Gamma_parallel` keeps its name but is no longer a second copy of the class. The
40-line Marsaglia-Tsang loop existed twice and had to be fixed twice; it is now
written once.

`protected`, not `private`, on `GammaT`'s base: `BetaOneT`, `BetaT`, `ExpT`,
`ChisqT` and `StudentTT` derive from it and reach the generators through it.

## The switch

`r*` gained a second template parameter rather than a runtime argument:

```cpp
template <class T, bool thread_safe = false>
T rgamma(size_t n, double shape, double rate = 1.0, Seed *seed = nullptr)
{
    using Dist = std::conditional_t<thread_safe, Gamma_parallel, Gamma>;
    return internal::generate<T, Dist>(n, seed, shape, rate);
}
```

A template parameter, because a runtime `bool` would have to go before `seed` to
match `runif`'s convention, which would renumber every existing positional call.
This way `rangen::rgamma<arma::colvec>` keeps working untouched and a caller who
wants thread safety writes `rangen::rgamma<arma::colvec, true>`, which is also
the form `colRng` wants since it takes the rngF as a template argument anyway.

(`runif` keeps its runtime `thread_safe` parameter - changing it would break the
`colRunif` export, which passes `parallel` positionally into that slot.)

## sizeof (bytes)

| | shared | own |
|---|---|---|
| Gamma | **64** | 7808 |
| BetaOne | **64** | 7808 |
| Beta | **136** | 15624 |
| Exp | **64** | 7808 |
| Chisq | **64** | 7808 |
| Geom | **8** | 40 |
| Cauchy | **16** | 48 |
| StudentT | **80** | 7824 |
| Pareto | **16** | 48 |
| Frechet | **24** | 56 |
| Laplace | **16** | 48 |
| Gumbel | **16** | 48 |
| Arcsine | **16** | 48 |

The `shared` column is identical to the sizes before this change. `Beta_parallel`
is 15624 because `BetaT` holds a `GammaT` base *and* a `GammaT` member, so two
Ziggurats; worth revisiting if anyone uses it, but correctness first.

## The sequential path is unchanged

Old plain `Gamma` pasted verbatim next to the new `rgamma<T, false>` in one
translation unit, same process, Rfast2 benchmark, min of 25, 5e6 draws:

| shape | old class | new `<false>` |
|-------|-----------|---------------|
| 2.0   | 70.8 ms   | 71.6 ms |
| 0.5   | 142.6 ms  | 139.3 ms |

Within noise, sign of the difference flips. Numbers bit-identical.

## The parallel path works

5000 x 8 per column, parallel, cores = 2. Duplicates expected by chance: ~0.

| | shared | own | reproducible | parallel == sequential |
|---|---|---|---|---|
| Gamma | **3639** | 0 | TRUE | TRUE |
| Beta | **2837** | 0 | TRUE | TRUE |
| StudentT | **5030** | 0 | TRUE | TRUE |
| Cauchy | 1 | 1 | TRUE | TRUE |

The single Cauchy duplicate is a genuine coincidence in its heavy tails and
appears sequentially too; its race is timing-dependent and did not fire in this
run, though it did in earlier ones (4987 duplicates at cores = 2).

`parallel == sequential` is the strong property: with its own generators a
column's stream depends only on its `Seed`, so the parallel result is exactly
the sequential one.

Distribution checks on the `own` parallel output: gamma(2,3) mean 0.6647
(0.6667), var 0.2221 (0.2222), ks p = 0.810; cauchy(0,1) median 0.0060,
ks p = 0.648; max |cor| between columns 0.029.

## Not done here

No `colR*` export gained a `parallel` argument. R users see no change at all -
same arguments, same numbers, same time. Whether to expose parallelism per
export is a separate decision, and two things argue for measuring first: all of
the above is on a 2-core machine, and the cheap distributions (`Exp`, `Geom`,
`Arcsine`) are closer to memory-bandwidth-bound, where the gain should shrink.

Also open: `Gamma` with many short columns gets slower with `own` generators
(1e3 x 10000: 282 ms vs 149 ms), because `internal::generate` builds one
distribution object per column and a `Norm` costs ~13 us to construct. Hoisting
the object out of the per-column loop would fix that, and would speed up the
sequential path too.

## Addendum: the race is also undefined behaviour, not just wrong numbers

Built with `-fsanitize=address,undefined` and run over the distributions,
UBSan reports, inside zigg:

```
zigg/include/zigg/header:206:49: runtime error:
    index 4294967295 out of bounds for type 'double [128]'
```

4294967295 is `(uint32)(-1)`. Line 206 is `fn[iz] + runi() * (fn[iz-1] - fn[iz])`,
reached only after an `if (iz == 0) return ...` guard ten lines above, so `iz - 1`
cannot underflow in a single thread. It underflows because `iz` is a member of
the one shared `Ziggurat` and another thread rewrote it between the guard and
the use.

Isolated across the four configurations, 12 runs each:

| own_rng | parallel | cores | UBSan findings |
|---------|----------|-------|----------------|
| false | false | 0 | 0 |
| true  | false | 0 | 0 |
| true  | **true** | 2 | 0 |
| **false** | **true** | **2** | **1** |

Only the shared-generator parallel path reports, so this is not a zigg defect:
it is the C2 race reading past the end of zigg's 128-entry tables. Giving each
distribution its own generators removes it.

A caveat on method: ASan and UBSan do not detect data races at all - that needs
ThreadSanitizer, which was not run here. This finding surfaced only because the
race happened to corrupt an index into a bounds-checked array.

## Addendum 2: ThreadSanitizer

A standalone harness (no R, no Rcpp - `Random.h` needs only zigg and the
standard library) runs each distribution across threads, one `Seed` and one
distribution object per column, exactly as `colRng` does.

It uses `std::thread`, not OpenMP, on purpose. With `#pragma omp parallel for`,
TSan reports races between code before and after the barrier - the sum loop
against the parallel writes, the `vector<Seed>` destructor against `Seed::next`
- because GCC's libgomp barriers are not annotated for TSan. Those are false
positives: both stacks sit on opposite sides of a barrier. With `std::thread`,
TSan understands `pthread_join` and the noise disappears.

Shared generators, the state before this change:

| variant | 2 threads | 4 threads |
|---------|-----------|-----------|
| Gamma | 11 | 19 |
| Cauchy | 2 | 5 |

and it names exactly the lines this note diagnosed:

```
Random.h:125,128,129  Integer_Core::setSeed   (the shared Seed* and owns_rng)
Random.h:83,85        pcg32_random_t::next    (two threads on one stream)
zigg/header:95,97,98,99  Ziggurat::setSeed
zigg/header:105,111      Ziggurat::kiss / rnorm
```

Own generators, every distribution, at 2, 4 and 8 threads:

| variant | races |
|---------|-------|
| rUniform, Gamma, BetaOne, Beta, Exp, Chisq, Geom, Cauchy, StudentT, Pareto, Frechet, Laplace, Gumbel, Arcsine | **0 / 0 / 0** |

42 runs, no report. The zigg entries confirm the earlier UBSan finding from the
other direction: the shared `Ziggurat` is written by every draw, which is why
its `iz` could go out of range between a guard and its use.
