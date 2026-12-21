# ci: GitHub Actions for the platforms that cannot be tested here

Everything in this round was verified on one machine: Linux, gcc 13 and clang
18, two cores. Three gaps remain that no amount of work in that container can
close, and two workflows cover them.

## R-CMD-check.yaml

`R CMD check` on five configurations:

| runner | R |
|---|---|
| macos-latest | release |
| windows-latest | release |
| ubuntu-latest | devel |
| ubuntu-latest | release |
| ubuntu-latest | oldrel-1 |

**macOS is the one that matters most.** Apple clang has no OpenMP, so it is the
only runner that exercises the `#ifdef _OPENMP` paths for real and the error
`parallel = TRUE` raises there. That was simulated locally by emptying
`SHLIB_OPENMP_CXXFLAGS`, which is close but not the same compiler.

`NOT_CRAN: true` is set, so the statistical tests behind `skip_on_cran()` run
here. They are the KS and chi-square checks against every CDF - too random to
belong in a CRAN check, but exactly what should run on a push.

## sanitizers.yaml

`R CMD check` does not build with sanitizer flags, so the checks that found most
of the real bugs would never run otherwise.

**ASan + UBSan** over the test suite. R itself is not instrumented, so the
runtimes are preloaded; the paths come from `gcc -print-file-name` rather than a
hardcoded `libasan.so.8`, which would break on the next gcc.

**ThreadSanitizer** against `tools/tsan-harness.cpp`, all fourteen distributions
at 2, 4 and 8 threads. Two things about that harness are deliberate:

- It runs with no R and no Rcpp. `Random.h` needs only zigg and the standard
  library, so the generator core compiles on its own - which is also how the
  missing `<numeric>` include was found.
- It uses `std::thread`, not OpenMP. TSan understands `pthread_join`; GCC's
  libgomp barriers are not annotated for it, and report code before and after a
  barrier as racing. Those false positives nearly got reported as bugs.

The job fails on any report, and the harness still has its control case: run it
with `gamma_shared` instead of `gamma_own` and TSan finds 17 races, which is how
you check the job can still see anything.

## Verified before committing

- both files parse as YAML
- the harness compiles against the shipped header and reports 0 races across all
  fourteen distributions at 2 and 4 threads, while `gamma_shared` reports 17
- `.github` and `tools` are in `.Rbuildignore`, so the built tarball contains
  neither, nor `notes`
- `R CMD check --as-cran` unchanged: 0 WARNING, 0 ERROR

## Still not covered

A machine with more than two cores. Every speedup figure in
`notes/parallel-benchmark.md` is from two, and whether it scales to 8 or 16 is
unmeasured. GitHub's runners have 2 to 4 cores, so they will not answer it
either.
