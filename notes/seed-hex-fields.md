# Exact 64-bit seed values across the R boundary

`initialState` and `state` are `uint64_t`. R's only numeric type is `double`,
with 53 bits of mantissa, so every value above 2^53 was rounded on the way
through `` `$.seed` `` and `` `$<-.seed` ``.

`initialState` usually survived, because it is whatever was put in. `state`
does not: the LCG drives it across the full 64-bit range. Measured on a
representative value — stored `11400714819323198485`, read back
`11400714819323199488`, off by 1003. So:

- `s$state` reported a number that was not the generator's position, and
  `print.seed` displayed that wrong number;
- `s$state <- s$state` silently moved the generator somewhere else;
- a recorded state could not be restored, which is the only reason to expose
  the field at all.

## What changed

`$` returns both fields as hex (`"0x00000000000004d2"`). `$<-` accepts either
hex text or a number. Both fields rather than just `state`, so `$` has one
return type and `print.seed` does not show mixed formats.

Numbers are capped at 2^53 here, tighter than the 2^64 cast boundary that
`fix/seed-input-validation` enforces. That cap only became safe once the
default seed stopped travelling through a double: `nanoTime()` is about 1.8e18,
so capping the numeric path at 2^53 while `new.seed()` still defaulted to
`nanoTime()` would have rejected every call in the package. With the default
now `NULL` and read in C++, the only numbers reaching this check are ones a
caller typed, and large values have an exact route through hex.

`new.seed()`'s default is now `NULL`, meaning "seed from the clock", taken in
C++ instead of through R's `nanoTime()`. At the current epoch adjacent doubles
are 256 apart, so the old path discarded the low 8 bits of the timestamp —
exactly the nanosecond jitter that distinguishes successive default seeds. It
also accepts a hex string, so a recorded `initialState` can go straight back in.

## This is a transport format, not a storage format

`rangen::Seed` is untouched: both fields remain `uint64_t` and `pcg32_next`
keeps doing 64-bit integer arithmetic. The hex conversion lives only inside the
two S3 accessors, which are R-level methods — no draw ever passes through them,
so generation does no string work. `Random.h` and `distributions.h` are not
modified, and C++ code using the headers still passes a `rangen::Seed*`.

The only places that convert are an explicit `s$state` from R and `print.seed`,
which formats each field once.

## Branch base

Branched from `fix/seed-input-validation` rather than `main`: both rewrite
`new_seed`, `` `$.seed` `` and `` `$<-.seed` ``, and `seed_from_sexp()` calls
that branch's `seed_from_double()` for the numeric path. Merge A7 first.

`RcppExports.cpp` and `RcppExports.R` are updated by hand to match what
`compileAttributes()` generates; rerun it and check the diff is empty.
