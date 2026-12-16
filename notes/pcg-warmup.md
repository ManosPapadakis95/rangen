# PCG seeding needs the standard warm-up

The one-argument constructor set `state = initialState`, skipping the warm-up
that PCG's own `pcg32_srandom_r` performs. The output function is

```
xorshifted = ((state >> 18) ^ state) >> 27
rot        =   state >> 59
out        = rotate(xorshifted, rot)
```

For any state below 2^27 (~134 million) the xorshift lands under 2^27 and is
shifted to zero, and `rot` is zero as well — so **the first output is 0 for
every seed a person would plausibly type.**

## Where it bit

The uniforms mostly survived: only their first value was degenerate, and the
state diverged afterwards because the increment is `initialState | 1`.

The normals did not. `Norm::setSeed` re-keys the Ziggurat from exactly one
drawn word, so with that word always 0 the entire normal stream was identical
for every small seed:

```
seeds 1 vs 123456789  (< 2^27): same normals   TRUE
seeds 1 vs 200000000  (> 2^27): same normals   FALSE
```

This also explains why the first `Runif` value looked identical across
different seeds in a single session: bits 27..58 of a nanosecond clock only
change about every 0.13 s, so clock-seeded calls within that window shared a
first output too.

## The fix

The warm-up from `pcg32_srandom_r`: zero the state, step, add the seed, step
again. It repairs the weak first output for **every** generator, not just the
normals, which is why it belongs in the constructor rather than in
`Norm::setSeed`.

The two-argument constructor is left without a warm-up on purpose — it is how
an exact state is restored (`$<-.seed` writes `state` directly).

Note that `state` no longer equals `initialState` right after construction,
and that all generated sequences change.

The multiplier is now a named constant, but `pcg32_random_r` still has its own
literal copy; once these branches are merged that literal can use
`pcg32_multiplier` too. It is left alone here so this branch does not collide
with `fix/norm-seed-stream`, which rewrites that function.
