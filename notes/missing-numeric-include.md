# fix: Random.h used std::iota without including <numeric>

## How it surfaced

Building a standalone ThreadSanitizer harness against the header - `Random.h`
needs only zigg and the standard library, so it can be compiled with no R and no
Rcpp in the way:

```
Random.h:23:20: error: 'iota' has not been declared in 'std'
Random.h:201:25: error: there are no arguments to 'iota' that depend on a
                        template parameter, so a declaration of 'iota' must be available
```

`using std::iota;` at line 23 and the two calls in `uniform::uniform` and
`uniform::set_bounds` have no `#include <numeric>` behind them. Inside the
package it compiles because RcppArmadillo pulls `<numeric>` in transitively.

## Why it matters

It is a latent portability bug, not just an inconvenience for a test harness.
The header is shipped in `inst/include` and declared usable by other packages
through `LinkingTo: rangen`. Anyone including `rangen/Random.h` before, or
without, RcppArmadillo gets the same error - and whether they get it depends
entirely on another library's transitive includes, which change between
versions and between standard-library implementations.

## The fix

```cpp
#include <numeric> // std::iota
```

The header now compiles on its own:

```
g++ -std=gnu++17 -I inst/include -I <zigg>/include -c -x c++ - <<< '#include <rangen/Random.h>'
```

