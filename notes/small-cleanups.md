# cleanup: duplicate trait entry, and Beta's second Ziggurat

## 1. is_rcpp_proxy listed MatrixColumn<STRSXP> twice

Harmless, but the second one was probably meant to be another SEXP type - LGLSXP
is the likely candidate. Adding a type would be a behaviour change, so the
duplicate is removed and the gap is noted rather than guessed at.

(A correction to an earlier claim of mine: only `MatrixColumn<STRSXP>` was
duplicated. `MatrixRow` lists each type once.)

## 2. Beta_parallel carried two Ziggurats

`BetaT` derives from `BetaOneT`, which is a `GammaT`, and also held a
`GammaT beta_d` member for the second gamma variate. Once every Gamma owned a
`Norm`, that meant **two** Ziggurats per object: 15624 bytes and two 14 us table
builds.

But `beta_d` was never a second *generator* - both draws always came from the
same source. All it contributed was a second *parameter set*.

So the shape-dependent constants moved into a small struct and the
Marsaglia-Tsang loop became `draw(const params&)`:

```cpp
inline double operator()() const { return draw(p_); }                 // GammaT
inline double operator()() const                                      // BetaT
{
    double x = GammaT<own_rng>::operator()();
    return x / (x + this->draw(beta_p));
}
```

`BetaT` now holds 40 bytes of parameters instead of a 7808-byte object. The loop
is still written once.

### sizeof (bytes)

| | before | after |
|---|---|---|
| `Beta_parallel` | 15624 | **7824** |
| `Gamma_parallel` | 7808 | 7784 |
| `Gamma` | 64 | **40** |
| `BetaOne` | 64 | 40 |
| `StudentT` | 80 | 56 |

The shared variants shrank too: `shape` and `boosted_shape` were stored as
members but only ever used inside the constructor, so they are gone.

## Rbeta's stream moved

Worth stating plainly: `Rbeta` now returns different numbers for the same seed.

```cpp
// before
inline void setSeed(Seed *s, bool owns) const {
    BetaOneT<own_rng>::setSeed(s, owns);   // norm.setSeed(s) consumes s->next()
    beta_d.setSeed(s, owns);               // and again
}
```

`Norm::setSeed` seeds the Ziggurat from `s->next()`, so it consumes a draw. The
old code called it twice and burned two; with one object it burns one.

This is not a regression. Reproducibility *within* a version is what the seed
promises, and that holds - 17 tests check it. Reproducibility *across* versions
was already gone in this round regardless: `fix/pcg-warmup` changed every
seeding, `fix/uniform-open-interval` every uniform, `fix/gamma-small-shape` the
whole Gamma family. No value from the old `main` reproduces from `all-fixes`.

Verified correct rather than merely different:

| | mean (expected) | var (expected) | ks p |
|---|---|---|---|
| Beta(2, 3) | 0.39989 (0.40000) | 0.040135 (0.040000) | 0.522 |
| Beta(0.5, 0.5) | 0.50009 (0.50000) | 0.124894 (0.125000) | 0.506 |
| Beta(5, 1) | 0.83330 (0.83333) | 0.019870 (0.019841) | 0.187 |

Reproducible from a seed value, and `colRbeta` parallel equals sequential.
