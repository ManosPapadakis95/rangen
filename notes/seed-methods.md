# refactor: `pcg32_next` / `derive_seeds` -> methods of `Seed`

## What changed

Two free helpers in `namespace internal` became members of `pcg32_random_t` (`Seed`):

| before                              | after              |
|-------------------------------------|--------------------|
| `internal::pcg32_next(Seed*)`       | `Seed::next()`     |
| `internal::derive_seeds(Seed*, n)`  | `Seed::derive(n)`  |

`internal::splitmix64` **stayed a free function**. It is a generic 64-bit mixer that
knows nothing about PCG or about the seed state; making it a member of `Seed` would
have given it an owner it does not belong to. It was only moved above the struct so
`derive` can see it.

Call sites:

- `Integer_Core::pcg32_random_r()` -> `return rng->next();`
- `Norm::setSeed(Seed *s)`         -> `zigg::Ziggurat::setSeed(s->next());`
- `colRng_helper` (distributions.h) -> `seed ? seed->derive(ncol) : Seed().derive(ncol)`
  (`Seed()` = a temporary, time-seeded parent when the caller gave no seed.)

## Why methods and not `static` members

A `static` member function body cannot see namespace-scope names that are *declared
after* the class. Keeping the helpers `static` inside `Seed` while they still called
each other through `internal::` fails to compile:

```
error: 'pcg32_next' was not declared in this scope
```

Non-static methods avoid the problem entirely: they operate on `*this`, which is
exactly what they always did through the `Seed*` parameter.

## Why `derive` is not `const`

`derive(n)` consumes one draw from the generator to build the base value, so it
advances the state. That is deliberate - two successive `derive` calls on the same
parent must not return the same children - and it is why `derive` is a plain
non-`const`, non-`static` method.

## Cost

None. Both are `inline` in the header exactly as the free functions were; the
generated code is identical.

## Verification

- the 9 reference draws (`Runif`, `Rnorm`, `Rbeta`, `colRunif` seq + parallel,
  `colRnorm`, `rdiri`, `Sample.int`, `rbing`) are **bit-identical** before and after
- `verify.R`: 53 PASS / 0 FAIL
- `R CMD check --no-manual --no-build-vignettes --no-tests`: **Status: OK**

## Note on merging

Merging this with `fix/pcg-warmup` conflicts in the `pcg32_random_t` body: that
branch adds the warm-up constructor and a `pcg32_multiplier` constant, this one adds
`next()`/`derive()`. Keep both and have `next()` use `pcg32_multiplier` instead of
repeating the `6364136223846793005ULL` literal.
