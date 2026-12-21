# measurement: is parallel worth it, per distribution

All fourteen distributions, four sizes each, sequential against parallel. `ncol`
fixed at 8 so the work per thread is comparable; only `nrow` varies. Rfast2's
`benchmark`, random execution order, minimum of 15 to 60 reps depending on size.
Two cores.

The parallel column uses the per-object generators, i.e. the correct
implementation, not the racy one.

## Speedup (sequential / parallel)

| | nrow 1e3 | nrow 1e4 | nrow 1e5 | nrow 1e6 |
|---|---|---|---|---|
| unif | 1.48 | 1.64 | 1.57 | 1.30 |
| **norm** | **0.65** | 1.22 | 1.50 | 1.58 |
| **beta** | **0.92** | 1.74 | 2.01 | 1.86 |
| **gamma** | **0.92** | 1.70 | 1.90 | 1.72 |
| **exp** | **0.95** | 1.66 | 1.85 | 1.71 |
| **chisq** | **0.91** | 1.69 | 1.88 | 1.77 |
| **t** | **1.05** | 1.75 | 1.89 | 1.73 |
| geom | 1.50 | 1.76 | 1.81 | 1.65 |
| cauchy | 1.45 | 1.97 | 1.92 | 1.81 |
| pareto | 1.20 | 1.71 | 1.83 | 1.83 |
| frechet | 1.80 | 1.91 | 1.92 | 1.84 |
| laplace | 1.58 | 1.26 | 1.77 | 1.67 |
| gumbel | 1.80 | 1.81 | 1.79 | 1.66 |
| arcsine | 1.84 | 1.88 | 1.85 | 1.61 |

## What it says

From 10,000 rows upward, every distribution gains, typically 1.7 to 1.9 times on
two cores - close to the ceiling of 2.

Below that, the six in bold lose slightly. They are exactly the six that
construct a `Norm`: Gamma and everything deriving from it, plus `norm` itself.
Measured directly:

| | us per construction |
|---|---|
| `Gamma` (shared generators) | 0.0001 |
| `Gamma_parallel` (owns a Norm) | 14.07 |
| bare `Norm` | 14.10 |
| `Cauchy_parallel` (uniform only) | 0.0001 |

So the whole cost is the Ziggurat's 768 table entries, and the rest of the Gamma
constructor is a ten-thousandth of a microsecond. With `ncol = 8` that is about
110 us of construction, which at `nrow = 1000` is a large share of the job.

In absolute terms, though, the worst case across all six is **0.04 ms**:

| nrow = 1e3 | sequential | parallel | difference |
|---|---|---|---|
| norm | 0.07 ms | 0.11 ms | +0.04 ms |
| beta | 0.24 ms | 0.26 ms | +0.02 ms |
| gamma | 0.11 ms | 0.12 ms | +0.01 ms |
| chisq | 0.11 ms | 0.12 ms | +0.01 ms |
| exp | 0.11 ms | 0.11 ms | 0 |
| t | 0.16 ms | 0.15 ms | -0.01 ms |

Which is why nothing was done about it. Hoisting the generators out of the
per-column loop would remove it, at the cost of a third generator state, an enum
in place of the `bool`, a new `colRng_into` overload and changes to six
constructors - to win back 40 microseconds on calls nobody runs in parallel.

## A prediction that was wrong

I expected the cheap distributions - `Exp`, `Geom`, `Arcsine` - to gain little,
on the grounds that they are closer to memory-bandwidth-bound. They are not:
`Exp` 1.71 to 1.85, `Geom` 1.65 to 1.81, `Arcsine` 1.61 to 1.88, the same as the
expensive ones. The reasoning holds only for `unif`, the cheapest of all, which
is the one that fades at the largest size (1.30 at 1e6).

## Limits

Two cores. Nothing here says whether it scales to 8 or 16, and `unif` already
fading at 1e6 is the first candidate to stop.
