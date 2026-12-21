# change: parallel = TRUE raises when the build has no OpenMP

## The decision

Previously, a build without OpenMP ran every `parallel = TRUE` call on one
thread, silently. It now raises:

```
parallel = TRUE requires OpenMP, which this build of rangen does not have.
Use parallel = FALSE.
```

The argument for raising, which decided it: `colSample` and `rowSample` already
refuse `parallel = TRUE` on every platform ("Rcpp matrices are not thread
safe"). Throwing in one case and degrading quietly in the other is less
defensible than either rule applied consistently. And silent serial execution in
a package whose purpose is speed means a user can believe for months that they
are running in parallel, and draw conclusions from benchmarks that never were.

The argument against, for the record: `colSample`'s refusal is deterministic
everywhere, while this one depends on the toolchain that built the package, so
the same script can work on Linux and raise on macOS, where Apple clang has no
OpenMP. The message names the cause and the fix, which is what makes that
tolerable.

## Where

One check in `internal::parallel_for`, which is the only place the
`#pragma omp parallel for` lives - all three parallel paths (`colRng`,
`colSample`, `rowSample`) go through it.

```cpp
template <class Body>
void parallel_for(size_t n, size_t cores, Body &&body)
{
#ifndef _OPENMP
    throw std::invalid_argument("parallel = TRUE requires OpenMP, ...");
#endif
```

## The consequence for the test suite

`test-parallel.R` asserts that a parallel draw equals the sequential one. With
this change those tests *raise* on a toolchain without OpenMP, which would have
failed `R CMD check` on exactly the platform the change is about. So every test
that needs a working parallel path is now behind a guard:

```r
has_openmp <- tryCatch({
  rangen::colRunif(2, 2, c(0, 0), c(1, 1), seed = rangen::new.seed(1),
                   parallel = TRUE, cores = 2)
  TRUE
}, error = function(e) !grepl("requires OpenMP", conditionMessage(e)))
```

R cannot query OpenMP directly, so the probe is the only way to ask. A new test
covers the other direction: on a build without OpenMP, `parallel = TRUE` must
raise.

## Verified in both build modes

Simulated by emptying `SHLIB_OPENMP_CXXFLAGS`, which is what a toolchain without
OpenMP gives - `src/Makevars` already uses that variable correctly, so nothing
else had to change.

| | failed | errors | skipped |
|---|---|---|---|
| with OpenMP | 0 | 0 | 1 |
| without OpenMP | 0 | 0 | 5 |

Reference draws identical in both. `readelf -d` confirms the shared object has
no OpenMP dependency in the no-OpenMP build; the `libgomp` that `ldd` reports
comes in transitively through R's BLAS.
