# [export]
racg <- function(n, sigma, seed = rangen2::new.seed()) {
  ## n is the sample size,
  ## mu is the mean vector and
  ## sigma is the covariance matrix
  ## sigma does not have to be of full rank
  p <- dim(sigma)[1]
  x <- rangen2::Rnorm.mat(n, p, seed = seed)
  x <- x %*% chol(sigma)
  x / sqrt( rowSums(x^2) )
}

######### Simulation using any symmetric A matrix
# [export]
rbingham <- function(n, A, seed = rangen2::new.seed()) {
  p <- dim(A)[2] ## dimensionality of A
  eig <- eigen(A)
  lam <- eig$values ## eigenvalues
  V <- eig$vectors ## eigenvectors
  lam <- lam - lam[p]
  lam <- lam[-p]
  x <- rangen2::rbing(n, lam, seed = seed)
  ## the x contains the simulated values
  tcrossprod(x, V) ## simulated data
}


# [export]
rmvlaplace <- function(n, lam, mu, G, seed = rangen2::new.seed()) {
  ## n is the sample size
  ## lam is the rate of the exponential mixing variable (a single value)
  ## mu is the mean vector
  ## G is a d x d covariance matrix with determinant 1
  ## The test was inverted and exact: summary(det(G))[1] is det(G) itself, so the
  ## error fired precisely when the determinant was 1 - the only valid input -
  ## and a sample came back for every invalid one. It also returned the message
  ## as a character string, so the caller got text where a matrix was expected.
  if (!isTRUE(all.equal(det(G), 1))) {
    stop("The determinant of the covariance matrix must be 1.")
  }
  d <- length(mu) ## dimensionality of the data
  z <- rangen2::Rexp(n, rate = lam, seed = seed)
  x <- rangen2::Rnorm.mat(n, d, seed = seed)
  sqrt(z) * x %*% chol(G) + rep(mu, rep(n, d)) ## the simulated sample
}


# [export]
rmvnorm <- function(n, mu, sigma, seed = rangen2::new.seed()) {
  p <- length(mu)
  x <- rangen2::Rnorm.mat(n, p, seed = seed)
  x %*% chol(sigma) + rep(mu, rep(n, p))
}


# [export]
rmvt <- function(n, mu, sigma, v, seed = rangen2::new.seed()) {
  ## n is the sample size
  ## mu is the mean vector
  ## sigma is the covariance matrix
  ## sigma does not have to be of full rank
  ## v is the degrees of freedom
  p <- length(mu)
  x <- rangen2::Rnorm.mat(n, p, seed = seed)
  w <- sqrt(v / rangen2::Rchisq(n, v, seed = seed))
  w * x %*% chol(sigma) + rep(mu, rep(n, p))
}