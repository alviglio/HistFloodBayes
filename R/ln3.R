# Distribution functions for the LN3 model.

dLN3 <- function(x, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(x, xi, sigma, kappa)
  x <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(x))
  ok <- is.finite(x) & is.finite(xi) & is.finite(sigma) & is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) out[kz] <- stats::dnorm(x[kz], mean=xi[kz], sd=sigma[kz])
  kn <- ok & !kz
  if (any(kn)) {
    t <- 1 - kappa[kn] * (x[kn] - xi[kn]) / sigma[kn]
    valid <- t > 0
    tmp <- rep(0, sum(kn))
    if (any(valid)) {
      z <- -log(t[valid]) / kappa[kn][valid]
      tmp[valid] <- exp(kappa[kn][valid] * z - 0.5 * z^2) /
        (sigma[kn][valid] * sqrt(2 * pi))
    }
    out[kn] <- tmp
  }
  out
}

pLN3 <- function(q, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(q, xi, sigma, kappa)
  q <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(q))
  ok <- is.finite(q) & is.finite(xi) & is.finite(sigma) & is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) out[kz] <- stats::pnorm(q[kz], mean=xi[kz], sd=sigma[kz])
  kn <- ok & !kz
  if (any(kn)) {
    t <- 1 - kappa[kn] * (q[kn] - xi[kn]) / sigma[kn]
    tmp <- rep(NA_real_, sum(kn))
    valid <- t > 0
    if (any(valid)) {
      z <- -log(t[valid]) / kappa[kn][valid]
      tmp[valid] <- stats::pnorm(z)
    }
    if (any(!valid)) tmp[!valid] <- ifelse(kappa[kn][!valid] > 0, 1, 0)
    out[kn] <- tmp
  }
  out
}

qLN3 <- function(p, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(p, xi, sigma, kappa)
  p <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(p))
  ok <- is.finite(p) & p > 0 & p < 1 & is.finite(xi) & is.finite(sigma) &
    is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) out[kz] <- stats::qnorm(p[kz], mean=xi[kz], sd=sigma[kz])
  kn <- ok & !kz
  if (any(kn)) {
    z <- stats::qnorm(p[kn])
    out[kn] <- xi[kn] - sigma[kn] * (exp(-kappa[kn] * z) - 1) / kappa[kn]
  }
  out
}

rLN3 <- function(n, xi=0, sigma=1, kappa=0) {
  p <- stats::runif(n, min=1e-10, max=1 - 1e-10)
  qLN3(p, xi=xi, sigma=sigma, kappa=kappa)
}

