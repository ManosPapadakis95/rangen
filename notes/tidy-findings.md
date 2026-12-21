# fix: clang-tidy findings

`clang-tidy` 18 over `src/rangen.cpp` and `src/rbing.cpp` with
`bugprone-*`, `cert-*`, `performance-*` and the core/optin analyzers, filtered to
this package's own files: 21 warnings, in four groups.

## 1. A dead member in Gamma - removed

```cpp
double init_shape, shape, rate, d, c, boosted_shape, inv_init_shape;
```

`init_shape` is declared and **never written or read**. It cost 8 bytes in every
`Gamma`, and so in `BetaOne`, `Beta`, `Exp`, `Chisq` and `StudentT` as well -
and twice over in `Beta_parallel`, which holds a `GammaT` base and a `GammaT`
member.

## 2. A conditionally initialised member - made unconditional

`inv_init_shape` was assigned only in the `shape < 1` branch and read only when
`boosted`, which is the same condition. Safe as written, but not provably so,
and a trap for the next reader. The `else` branch now sets it to 0.

Those two accounted for 11 of the 21 warnings, reported through every class that
constructs a `GammaT`.

## 3. size_t narrowed to int32_t - guarded and made explicit

`uniform<integer>`'s bounds are `int32_t`, and four call sites passed `size_t`
values into them implicitly:

```cpp
uniform<integer, true> rng(start, end);
irng_rep.set_bounds(start, end);
iUniform rng(start, end);
```

A population at or above 2^31 wraps there and the bounds come out wrong - no
error, just a wrong sample. `Sample.int` guards this at the R boundary
(`src/rangen.cpp:497`), but the template path that `sample`, `colSample` and
`rowSample` use takes its population from the data, so nothing checked it.

Now checked once, in `sample`, then narrowed explicitly:

```cpp
if (end > 2147483647u) throw std::invalid_argument("sample: the population must be at most ...");
const int32_t lo = static_cast<int32_t>(start), hi = static_cast<int32_t>(end);
```

A vector that long needs about 17 GB, so this is remote rather than everyday -
but R vectors can be that long, and the failure mode was silent.

## 4. Repeated branch bodies - left alone

```cpp
else if constexpr (is_rcpp_vec<T>)                       { res = T(size); }
else if constexpr (!is_arma_vec<T> && !is_rcpp_vec<T>)   { res = T(size); }
```

Two `if constexpr` branches with identical bodies and mutually exclusive
compile-time conditions. Correct as written; the two could collapse into
`!is_arma_vec<T>`, which is behaviour-identical and buys nothing. Noted rather
than changed.

## Result

```
before:  11 uninitialized-field + 8 narrowing + 2 branch-clone
after:   2 branch-clone
```

Reference draws identical, full suite passes.

## On the tool itself

Worth being plain: of 21 warnings, 19 were in two mechanical groups and the
genuinely useful finding was one dead member plus one unguarded narrowing. That
matches the low yield predicted for a template-heavy Rcpp/Armadillo codebase -
clang-tidy earned its run here, but it is not where the serious bugs came from.

## Addendum: the two branch-clone warnings are fixed too

They were left as cosmetic at first; collapsing them turned out to be a plain
deletion rather than a rewrite, so there was no reason not to.

```cpp
// before - inside the else of is_arma_vec<T>
else if constexpr (is_rcpp_vec<T>)                     { res = T(size); }
else if constexpr (!is_arma_vec<T> && !is_rcpp_vec<T>) { res = T(size); }

// after
else                                                   { res = T(size); }
```

Inside that `else`, `!is_arma_vec<T>` already holds, so the two conditions were
`is_rcpp_vec<T>` and `!is_rcpp_vec<T>`: exhaustive, with identical bodies. The
requirement on `T` is unchanged - the third branch already needed `T(size)` to
compile - so nothing is relaxed or tightened. Same in `getMatrix`.

```
clang-tidy warnings from this package's own files: 0
```
