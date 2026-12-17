# Normals now follow the seed

`Norm::setSeed` reseeded the Ziggurat from `s->initialState`, so the normal
draws were tied only to the seed's *initial* value and never to its current
`state`. Consequences:

- `colRnorm` gave identical columns up to the affine `mean`/`sd` transform:
  every column reseeded from the same `initialState`.
- `rmvt` and `rmvlaplace` correlated their normal and chi-squared draws,
  because both reseeded from the same object.
- `$state` had no effect on normals at all, and two seeds differing only
  above bit 32 produced the same normals.

Now the Ziggurat's 32-bit seed is drawn *from* the PCG stream, so reseeding
consumes a word and advances `state` instead of rewinding to a fixed point.

To make that possible, the PCG step moved out of
`internal::Integer_Core::pcg32_random_r()` into a free
`internal::pcg32_next(Seed&)`. `Norm` derives from `zigg::Ziggurat`, not from
`Integer_Core`, so it had no other way to reach the stream. `pcg32_random_r()`
now just calls it — identical arithmetic, no behaviour change for the uniforms
beyond the extra word consumed per reseed.

**This changes generated sequences.** Any value recorded from a given seed
before this commit will not reproduce after it.

This is the minimal fix. The normals still come from a *separate* generator
(the Ziggurat's own state) that is merely re-keyed from PCG, so distinct seeds
can still land on overlapping normal streams. Making the Ziggurat draw its
uniforms directly from PCG is the full fix and is not done here.
