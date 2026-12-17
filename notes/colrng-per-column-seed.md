# colRng: one Seed per column

Every column was handed the same parent `Seed*`, and `pcg32_next` does an
unsynchronised read-modify-write on `Seed::state`. With `parallel = TRUE` that
is a data race, not a slow-but-correct arrangement: threads read the same
`oldstate`, compute the same output and one write is lost.

Measured on the old code, 40 000 draws, `colRunif(5000, 8)`:

| | duplicate values |
|---|---|
| expected by chance (birthday) | 0.19 |
| sequential | 0 |
| parallel, cores = 2 | **5000** |
| parallel, cores = 4 | **5000** |
| parallel, cores = 8 | **2092** |

So one value in eight was a repeat, and the result was also irreproducible:
same seed and same thread count gave different output on every run.

## Two functions added

Both free, both in `internal`; no class changed.

**`splitmix64(x)`** — the mixing step. Plain arithmetic on the parent
(`base + i`) will not do: in PCG the `initialState` *is* the LCG increment, so
neighbouring values select closely related streams. splitmix64 is the standard
choice for turning a counter into well-separated seeds.

**`derive_seeds(n, parent)`** — builds the `std::vector<Seed>`. It draws one
word from the parent, so repeated calls with the same seed object do not repeat
themselves, then mixes `(base, i)` for column `i`. Column `i` depends only on
`base` and `i`, never on scheduling.

Used in the sequential path as well, so `parallel` changes only the speed and
not the numbers.

The R API does not change: the caller still passes one seed.

```
user seed --(one draw)--> base
base + i  --(splitmix64)--> seeds[i]
```

## After the fix

```
duplicates, parallel cores=2:   5000 -> 0
duplicates, parallel cores=8:   2092 -> 0
same seed, two runs identical:  TRUE
cores=1 vs cores=8 identical:   TRUE
parallel vs sequential:         TRUE
mean 0.49991, range (0,1), max |cor| between columns 0.027
```

## Speed

`derive_seeds` measured on its own: 0.0 µs at ncol = 8, 0.2 at 100, 1.9 at
1000, 19.5 at 10 000. Worst case is 19.5 µs against a 34 000 µs call — 0.06%.

Both variants compiled into one translation unit and timed in one R session
with `Rfast2::benchmark` (random execution order), minimum of 25 reps, ms:

| | OLD seq | NEW seq | OLD par2 | NEW par2 |
|---|---|---|---|---|
| 1e6×8 | 28.4 / 33.2 | 29.9 / 35.2 | 26.9 / 29.4 | **20.1 / 26.3** |
| 1e5×100 | 35.2 / 35.7 | 35.0 / 43.9 | 33.9 / 32.1 | **25.3 / 32.8** |
| 1e4×1000 | 35.8 / 38.4 | 35.0 / 38.3 | 34.3 / 31.0 | **28.7 / 26.3** |
| 1e3×10000 | 36.4 / 37.2 | 38.5 / 45.1 | 37.1 / 37.5 | **29.1 / 26.8** |

Sequential is unchanged — the differences change sign between runs. Parallel is
10–25% **faster** in 7 of 8 measurements, because all threads no longer fight
over the one cache line holding the shared `Seed`. Stability improves too: one
`OLD par2` run peaked at 149 ms against 31.9 ms for `NEW par2`.

## What this does not fix

- **False sharing remains.** `std::vector<Seed>` is contiguous, so four 16-byte
  Seeds fit in a 64-byte line. Performance only, and small, since OpenMP hands
  each thread a contiguous chunk; padding to 64 bytes would remove it.
- **The streams are not provably independent.** They all descend from one
  `base`, and PCG streams with different increments are linearly related.
  splitmix64 and the output function hide that, but it is not a proof — this is
  the trade-off against jump-ahead, which would give disjoint blocks of a single
  stream but needs the draw count per column known in advance (true only for
  `colRunif`).
- **The Gamma family is still unsafe in parallel (C2).** This isolates the
  `Seed`, not the generators. `Gamma::setSeed` seeds the global `rangen::norm`
  and `rangen::sunif`, which stay shared whatever the seeds are. R cannot reach
  it — those exports pass `false, 0` — but `colRng` is public, so C++ callers
  can.
