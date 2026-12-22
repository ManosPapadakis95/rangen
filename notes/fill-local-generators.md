# fill::runif and fill::rnorm changed the global generators

`rangen::fill::runif` and `rangen::fill::rnorm` accept a `Seed *seed`, but drew
from the namespace-scope `rangen::unif` / `rangen::norm` after reseeding them.

- Every later unseeded draw in the same package continued from the fill's seed.
- `fill::runif` also replaced the global bounds.
- `setSeed` stores the pointer, so `unif` kept pointing at the caller's `Seed`
  after the call. If that was a local variable, the next global draw read freed
  memory.

Both now use a local generator when a seed is given, seeded the same way, so
their output is unchanged. `fill::rnorm` without a seed still continues the
global stream.

**Not covered.** `fill::rgamma`, `rbeta`, `rchisq`, `rt` and `rexp`, and every
`r*` function with `thread_safe = false`, share the global generators by design
and reseed them too. That is what `thread_safe = true` is for.
