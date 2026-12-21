# fix: rbing spun forever on Lam <= -0.5

## The mechanism

```cpp
rowvec sigacginv = 1 + 2 * lam_full, SigACG = sqrt( 1 / sigacginv );
...
for (size_t i = 0; i < n;) {
    ...
    lratio = - dot(y2, lam_full) + tmp + qa2 * log(dot(y2, sigacginv));
    if (log(rangen::sunif()) < lratio) {
        X.row(i++) = y;          // the only place i advances
    }
}
```

With `Lam = c(-1, -2, -3)`, `sigacginv` is `(-1, -3, -5, 1)` and `SigACG` is the
square root of a negative number: NaN. That propagates to `yp`, `y`, `y2` and
`lratio`, and `log(u) < NaN` is **false** for every draw. `i` never advances and
the loop runs until the user kills R. A non-finite `Lam` reaches the same place
through `Inf * 0` in the dot product.

So the requirement is that every `1 + 2 * Lam` stays positive, i.e. each `Lam`
is finite and greater than -0.5.

`rbingham` is unaffected: it shifts the eigenvalues before calling `rbing`, so
they arrive non-negative. That is why `rbingham(diag(c(-1, -2, -3)))` works while
`rbing(c(-1, -2, -3))` hung.

## The fix

A loop over `Lam` before the sampler, throwing `std::invalid_argument`:

```
rbing: every Lam must be finite and greater than -0.5, so that 1 + 2 * Lam
stays positive (element 1 is -1.000000)
```

Checked before the rejection loop, where it can still be reported - the same
reason the colRng parameter checks run before the OpenMP region.

## Evidence

| Lam | before | after |
|-----|--------|-------|
| `(1, 0.5, 0.1)` | ok | ok, on the unit sphere |
| `(0, 0, 0)` | ok | ok |
| `(-0.4, 0, 1)` | ok | ok (just inside the boundary) |
| `(-0.5, 0, 1)` | **hang** | error |
| `(-1, -2, -3)` | **hang** | error |
| `(1, -2, 3)` | **hang** | error |
| `(Inf, 1, 1)` | **hang** | error |
| `(NaN, 1, 1)` | **hang** | error |

## Left alone

The loop still has no iteration cap. With valid `Lam` the acceptance
probability is bounded away from zero, so a cap would only guard against
pathological-but-valid input; adding one would change behaviour for callers who
are fine today, so it is noted rather than done.
