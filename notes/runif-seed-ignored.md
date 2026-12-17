# Runif ignored its seed completely

```cpp
return rangen::runif<Rcpp::NumericVector>(n, min, max, rng.get());   // 4 arguments
T runif(size_t n, double min, double max, const bool thread_safe, Seed *seed)
```

`rng.get()` landed in `thread_safe` — a pointer converts to `true` — and `seed`
kept its `nullptr` default. `set_seed(nullptr, rng)` then built a fresh
`new Seed`, whose default `initialState` is `get_cur_nano()`. So `Runif` drew
from the clock and the caller's seed was never used.

Measured before the fix:

```
Runif : state 0x0000000000000063 -> 0x0000000000000063   (unchanged)
Rbeta : state 0x0000000000000063 -> 0xfffdbe8f3a23534b   (advanced)

identical(Runif(3, seed = new.seed(1)), Runif(3, seed = new.seed(1)))  FALSE
```

The most used function in the package was not reproducible at all.

This is the same mistake as the one fixed for `Sample`: an argument landing in
a `bool` parameter that sits in front of `seed`. An empirical audit of all 25
exported functions found `Runif` to be the only remaining case — every other
one both advances the state and reproduces from the same seed.

`thread_safe = true` rather than `false`: that path builds a local `rUniform`
instead of mutating the global `unif`, so nothing is left pointing at an
R-owned seed after the call. The cost is constructing two doubles per call.
