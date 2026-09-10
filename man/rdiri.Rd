\name{rdiri}
\alias{rdiri}
\title{
Dirichlet random values simulation
}

\description{
Simulates random values from a Dirichlet distribution.
}

\usage{
rdiri(n, a, b = rep(1, length(a)), seed = new.seed())
}

\arguments{
\item{n}{
The number of observations (rows) to generate.
}
\item{a}{
A numeric vector of positive concentration parameters, one per component.
}
\item{b}{
A numeric vector of positive rate parameters for the underlying gamma draws, one per component.
}
\item{seed}{
A seed object created by \code{\link{new.seed}}.
}
}

\details{
For each row, independent values \eqn{X_j \sim Gamma(a_j, b_j)} are drawn and divided by their sum.
With the default \code{b}, the result follows a Dirichlet(\code{a}) distribution. Unequal values
in \code{b} give a scaled Dirichlet distribution, not a Dirichlet.
}

\value{
A matrix with \code{n} rows and \code{length(a)} columns. Each row sums to 1.
}

\author{
Manos Papadakis <papadakm95@gmail.com>.
}

\seealso{
\code{\link{Rgamma}}, \code{\link{colRgamma}}
}

\examples{
x <- rdiri(10, c(2, 3, 5))
rowSums(x)
}