# Validate seed values before casting them

R has no 64-bit integer type, so seed values cross the boundary as `double`.
Both `new.seed()` and `` `$<-.seed` `` cast that double straight to an integer
type:

```cpp
static_cast<size_t>(seed)                        // new_seed
static_cast<rangen::pcg32_random_t::type>(value) // $<-.seed
```

A float-to-unsigned conversion is **undefined unless the truncated value fits
in the target type**. Three inputs reach these casts and do not fit:

| Input | Why |
|---|---|
| `new.seed(-1)` | truncates to −1, not representable unsigned |
| `new.seed(NA)`, `new.seed(NaN)` | no integer value at all (`NA_real_` is a NaN) |
| `new.seed(1e30)` | above 2^64 |

On x86-64 this does not crash: `cvttsd2si` yields `0x8000000000000000` for all
three, so you get a seed of 2^63 and a generator that runs with a silently
wrong seed. That is the worst kind of UB — it looks like it works until the
compiler, flags or target changes.

Now checked up front: finite, non-negative, below 2^64 — the exact boundary at
which the cast stops being defined.

The bound is deliberately 2^64 and **not** 2^53. The default seed is
`nanoTime()`, about 1.8e18 today, so a 2^53 ceiling here would reject every
call that relies on the default — which is every function in the package,
since they all default to `seed = new.seed()`. That values above 2^53 are not
exact in a double is a real but separate problem; see `fix/seed-hex-fields`,
which tightens the numeric path to 2^53 only after moving the default seed out
of R's `double` entirely.

Also in this commit, for consistency with the rest of the package:

- the two `Rcpp::stop` calls for an unknown field name became C++ throws;
- `` `$.seed` ``'s unreachable `return NA_REAL;` is gone — converting that NaN
  to the `uint64_t` return type was the very UB being removed.
