# rdiri: row sums

Two bugs in `rangen::rdiri` (`inst/include/rangen/distributions.h`).

**1. Sums started from garbage — affects R.**
`s_res` holds the running row sums and comes from `getVector()`, which builds
Armadillo vectors with `arma::fill::none`. The lambda then did `s_res += r`
on top of whatever was in that memory, and every row was finally divided by
it, so rows did not sum to 1.

For `n <= 16` Armadillo keeps the data in a buffer inside the object, here a
stack local, so the leftover values are almost never 0 — which is exactly the
size the `rdiri.Rd` example uses. Larger `n` comes from the heap and is often
zero by luck, which is why it could look fine.

Check: `rowSums(rdiri(10, c(2, 3, 5)))` — anything but 1 is this bug.

**2. Generic branch divided the wrong axis — C++ only.**
The fallback branch (neither Armadillo nor Rcpp matrix) did
`res.column(i) /= s_res[i]`, dividing whole columns by row sums. The
Armadillo and Rcpp branches already divide each row by its own sum.
R never reaches this branch.

Still open: the columns remain correlated because every column draws from the
same restarted normal stream (`Norm::setSeed`), so this is not yet a correct
Dirichlet.
