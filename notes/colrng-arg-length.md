# fix: colRng read per-column parameters out of bounds

## The bug

`colR*` parameters are one value per column - the R defaults say so:

```r
colRunif(nrow, ncol, min = rep_len(0, ncol), max = rep_len(1, ncol), ...)
```

but `internal::getArg` indexed them with no bounds check:

```cpp
return arg[i];
```

so calling `colRunif(4, 3, 0, 1)` with plain numbers read `min[1]` and `min[2]`
past the end of a length-1 vector. The first column came out right and the rest
held whatever was in that memory:

```
       [,1] [,2] [,3]
[1,] 0.8427    0    0
[2,] 0.3146    0    0
[3,] 0.8574    0    0
[4,] 0.4767    0    0
range: 3.612955e-314 0.8573602
```

`3.6e-314` is uninitialised memory, so this was an out-of-bounds read - undefined
behaviour, not merely a wrong answer. Pre-existing: `getArg` last changed in
309ef00.

## The fix

Two parts.

1. A single value is recycled across all columns, matching what the R layer's
   `rep_len(x, ncol)` defaults already produce:

```cpp
return arg[internal::size(arg) == 1 ? 0 : i];
```

2. Any other short length is a caller mistake, so `colRng_into` validates every
   parameter once, before the loop, with a fold expression:

```cpp
(internal::checkArgLength(args, ncol, "colRng"), ...);
```

and `checkArgLength` throws `std::invalid_argument`. It is a `throw`, not
`Rcpp::stop`, and it runs before the OpenMP region, so it cannot escape a
parallel region.

Scalars in the pack (`runif`'s trailing `thread_safe` flag, for instance) are
skipped by `if constexpr`.

## Evidence

```
scalar parameters now recycle, identical to explicit rep(): TRUE
colRbeta  col means: 0.4011 0.4009 0.4009 0.4002   (exp 0.4)
colRgamma col means: 0.6677 0.6663 0.6674 0.6651   (exp 0.6667)
colRnorm  col means: 4.9983 4.9946 5.0009 4.9991   (exp 5)

ncol=4, length(min)=2 -> error: colRng: each parameter must hold one value per
                                column (4) or a single value to recycle, but one holds 2.
ncol=4, length(min)=3 -> error: (same)
ncol=4, length(min)=5 -> returned        (longer than needed is allowed)
parallel path, length 2 -> error: (same)  (thrown before the OpenMP region)
```

No regression: the 9 reference draws are identical and `verify.R` is 53 / 0.

## Deliberately not done

A length longer than `ncol` is accepted and the extra values ignored, which is
what the code did before. R itself would warn about a non-multiple length; doing
that here would mean carrying a warning out of C++ for no real benefit.
