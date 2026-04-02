
print.seed <- function(x, ...) {
    cat("<seed>\n",
        " initialState: ", format(x$initialState), "\n",
        " state:        ", format(x$state), "\n", sep = "")
    invisible(x)
}
