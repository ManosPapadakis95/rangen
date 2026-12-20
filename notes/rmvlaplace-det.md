# fix: rmvlaplace errored on every valid input

## The bug

`R/random_values_simulation.R`:

```r
if (summary(det(G))[1] == 1) {
  y <- paste("The determinant of the covariance matrix is not 1.")
} else {
  ... the actual sampler ...
}
```

Three things wrong at once:

1. **The test is inverted.** `summary(x)[1]` of a single number is the `Min.`,
   i.e. that number. So the condition is `det(G) == 1`, and the error fires
   exactly when the determinant *is* 1 - the only input the function accepts -
   while every invalid matrix falls through to the sampler.
2. **It returns the message instead of raising it.** The caller gets a character
   string where a matrix was expected, so the mistake surfaces much later, as
   something like "'x' must be an array of at least two dimensions".
3. **Exact floating-point comparison.** Even with the test the right way round,
   `det(G) == 1` fails for matrices whose determinant is 1 up to rounding.

Measured before the fix:

```
det(G) = 1  ->  ERROR STRING
det(G) = 1  ->  ERROR STRING
det(G) = 9  ->  sample returned
```

## The fix

```r
if (!isTRUE(all.equal(det(G), 1))) {
  stop("The determinant of the covariance matrix must be 1.")
}
```

`all.equal` for the tolerance, `isTRUE` because `all.equal` returns a string on
failure rather than FALSE, and `stop` so the caller gets a condition instead of
text. The `if/else` wrapper is gone, so the sampler is the function's body.

## Evidence

```
det = 1.000  -> sample 5x2
det = 1.000  -> sample 5x2
det = 9.000  -> stop: The determinant of the covariance matrix must be 1.
det = 1.000  -> sample 5x2      (non-diagonal: matrix(c(2,1,1,1), 2))
```

Distribution, `G = diag(2)`, `lam = 1`, `mu = (1, -2)`, 200 000 draws. The model
is `X = mu + sqrt(Z) * N(0, G)` with `Z ~ Exp(lam)`, so `Var = E[Z] * G = G/lam`:

| | measured | expected |
|---|---|---|
| mean | 0.9972 / -2.0006 | 1 / -2 |
| variance | 1.0003 / 1.0050 | 1 / 1 |
| correlation | +0.0048 | 0 |
| **kurtosis** | **6.009** | **6** (Laplace; a normal would give 3) |

With `lam = 4`: variance 0.2501 / 0.2513, expected 0.25.

The kurtosis is the part that matters - it confirms the result really is a
Laplace scale mixture and not just a normal with the right moments.

## Also checked, no change needed

The comment called `lam` "the parameter of the exponential distribution" while
the signature invited a vector. `Rexp` already rejects a vector rate
("Expecting a single value: [extent=2]"), so a wrong call fails loudly. Only the
comment was corrected, to say a single value.
