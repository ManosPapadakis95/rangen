# Rd fixes

Five documentation defects, no code change.

| File | Was | Now |
|---|---|---|
| `racg.Rd` | `\seealso` linked `acg.mle` | link dropped — no such function in the package |
| `racg.Rd`, `rmvnorm.Rd`, `rmvlaplace.Rd` | `seed` described as "an integer number" | a seed object from `new.seed()`; an integer works only for `new.seed(x)` itself |
| `Sample.int.Rd` | "number of threads.." | single full stop |
| `Runif.Rd` | `ncp` called optional | `ncp` is required (`Rt(5, 3)` errors); says to pass `ncp = 0` for central t |
| `Runif.Rd` | `print.seed` undocumented | documented as an S3 method — it was an `R CMD check` WARNING |

Left alone: the commented-out `acg.mle` / `vmf.mle` lines in the `racg.Rd`
examples. They are comments, so they neither run nor break `R CMD check`.

## print.seed

`R CMD check` reported:

```
* checking for missing documentation entries ... WARNING
Undocumented code objects: 'print.seed'
```

`NAMESPACE` registers it with `S3method(print, seed)`, but `exportPattern`
also exports it as a plain function, so check wants a documentation entry.
Documented in `Runif.Rd` next to `new.seed`, as `\method{print}{seed}(x, ...)`
with its `x` and `...` arguments, rather than un-exporting it — `exportPattern`
cannot exclude a single name.

Verified: `R CMD check` now reports `Status: OK`.
