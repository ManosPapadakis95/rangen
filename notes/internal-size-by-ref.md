# fix: internal::size copied its argument, corrupting R's PROTECT stack

## The symptom

Running the new test suite, R printed:

```
Warning: stack imbalance in '.Call', 85 then 84
Warning: stack imbalance in '{', 81 then 80
Warning: stack imbalance in '<-', 76 then 75
```

Each one is R's PROTECT stack ending one slot *lower* than it started. Isolated
to a single call, it reproduces only on the parallel path and only sometimes:

| call | runs with a warning |
|------|---------------------|
| `colRunif(..., parallel = TRUE, cores = 2)` | **6 / 10** |
| `colRunif(...)` sequential | 0 / 3 |

## The cause

```cpp
template <class T>
size_t size(T x)        // by value
```

Copying an `Rcpp::NumericVector` touches R's preserve list, which is not thread
safe. That was harmless while `size()` was only called from serial code - but
`getArg` now calls it, to decide whether a single parameter should be recycled
across columns, and `getArg` runs inside the OpenMP loop, once per column. So
several threads were manipulating R's PROTECT stack at the same time.

This is a regression from the colRng parameter-length fix in this same round:
that fix introduced the `size()` call in `getArg`. The by-value signature was
pre-existing - the pass-by-const-reference pass earlier in this round changed
`sample`, `colSample` and `rowSample` but missed this helper.

## The fix

```cpp
size_t size(const T &x)
```

plus the matching forward declaration in `distributions_extensions.h`, which
otherwise makes every call ambiguous:

```
error: call of overloaded 'size(Rcpp::Vector<14, Rcpp::PreserveStorage>&)' is ambiguous
```

No copy, so no R API from a thread.

## Evidence

| | runs with a warning |
|---|---|
| before, cores = 2 | 6 / 10 |
| after, cores = 2 | **0 / 10** |
| after, cores = 4, 16 columns | **0 / 5** |

## Worth noting

ASan and UBSan did not catch this. The sweep over all 117 exported calls was
clean, parallel path included: a race on R's preserve list is a race, and
detecting it needs ThreadSanitizer. What surfaced it was R's own bookkeeping
check, triggered only because the test suite ran the parallel path repeatedly
in one session.
