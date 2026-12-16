# Sample.int: memory proportional to the sample, not the population

Sampling without replacement built a full index buffer and shuffled out of it,
so `Sample.int(1e9, 5)` asked for 8 GB (8 bytes x 10^9) to draw five numbers,
and `iota` wrote all 10^9 entries first.

Worse, the buffer lived in the **global** `irng`, and `vector::resize()` to a
smaller size does not release capacity — so one large call reserved that memory
for the rest of the R session.

## What changed

**Sparse case** (`n > 1e7 && size <= n/2`, the same condition as R's
`sample.int(useHash = ...)`): draw uniformly and skip values already taken,
keeping them in an `unordered_set`. O(size) memory; expected draws
`sum_{i<size} n/(n-i)`, at most `2*size` in this regime.

Rejection beats Floyd's algorithm here: drawing sequentially and skipping
repeats already gives a uniformly random *ordering*, because at each step the
conditional distribution over untaken values is uniform. Floyd gives a uniform
subset but a biased order and would need a shuffle afterwards.

**Dense case:** unchanged partial Fisher-Yates, but on a **local** generator.
`thread_safe` no longer selects between local and global there — local is
already the safe choice, and the global retention bug disappears by
construction. `irng` still exists for API compatibility but `sample()` no
longer touches it.

**`n > 2147483647` is now an error.** Not a new limit — a correctness fix.
`Sample.int` returns an `IntegerVector` and R integers are 32-bit signed, so
larger values cannot be represented in the return type. Before, `n` wrapped
negative in the `int32_t` bounds conversion and the function returned garbage.

## Consequences

- The R API is unchanged: `Sample.int(n, size, replace, seed)`.
- **Values for a given seed change**, because the sparse path draws from the
  stateless with-replacement generator rather than a shrinking index buffer.
- A request that is inherently large still allocates: `size > n/2` with huge
  `n` takes the dense path, but then the output itself is already that big.

## Conflict note

This branch adds `#include <stdexcept>` to the top of `src/rangen.cpp`, and so
does `fix/seed-input-validation`. Merging both gives a trivial conflict in the
include block — keep one copy of each include.

## Sizing the hash set

`reserve(size)`, not `reserve(size * 2)`: duplicates are rejected by
`insert(...).second` and never stored, so the set ends up holding exactly
`size` elements. The 2x figure is the expected number of *draws*, which is a
different quantity.

Worth knowing about the threshold: `size <= n/2` bounds the expected draws at
`2 * size`, but it is not a memory threshold. A node-based `unordered_set`
costs roughly 32 bytes per element against 8 bytes in the index buffer, so
hashing only saves memory below about `size < n/4`, and at exactly `size = n/2`
it uses more than the buffer it replaces (and is slower, since a hash insert
costs far more than a vector swap). The condition is kept as R's because
matching documented behaviour is worth more here than tuning the corner;
tighten the ratio to `n/4` or `n/8` if that corner ever matters.
