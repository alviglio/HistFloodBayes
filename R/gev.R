# Distribution functions for the GEV model.

# Internal vector-recycling helper used by all distribution functions.
.recycle_args <- function(...) {
  args <- list(...)
  n <- max(vapply(args, length, integer(1)))
  lapply(args, rep_len, length.out=n)
}

dGEV <- function(x, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(x, xi, sigma, kappa)
  x <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(x))
  ok <- is.finite(x) & is.finite(xi) & is.finite(sigma) & is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) {
    z <- (x[kz] - xi[kz]) / sigma[kz]
    out[kz] <- exp(-log(sigma[kz]) - z - exp(-z))
  }
  kn <- ok & !kz
  if (any(kn)) {
    t <- 1 - kappa[kn] * (x[kn] - xi[kn]) / sigma[kn]
    valid <- t > 0
    tmp <- rep(0, sum(kn))
    if (any(valid)) {
      z <- -log(t[valid]) / kappa[kn][valid]
      tmp[valid] <- exp(-log(sigma[kn][valid]) - (1 - kappa[kn][valid]) * z - exp(-z))
    }
    out[kn] <- tmp
  }
  out
}

pGEV <- function(q, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(q, xi, sigma, kappa)
  q <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(q))
  ok <- is.finite(q) & is.finite(xi) & is.finite(sigma) & is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) {
    z <- (q[kz] - xi[kz]) / sigma[kz]
    out[kz] <- exp(-exp(-z))
  }
  kn <- ok & !kz
  if (any(kn)) {
    t <- 1 - kappa[kn] * (q[kn] - xi[kn]) / sigma[kn]
    tmp <- rep(NA_real_, sum(kn))
    valid <- t > 0
    if (any(valid)) {
      z <- -log(t[valid]) / kappa[kn][valid]
      tmp[valid] <- exp(-exp(-z))
    }
    if (any(!valid)) {
      tmp[!valid] <- ifelse(kappa[kn][!valid] > 0, 1, 0)
    }
    out[kn] <- tmp
  }
  out
}

qGEV <- function(p, xi=0, sigma=1, kappa=0) {
  a <- .recycle_args(p, xi, sigma, kappa)
  p <- a[[1]]; xi <- a[[2]]; sigma <- a[[3]]; kappa <- a[[4]]
  out <- rep(NaN, length(p))
  ok <- is.finite(p) & p > 0 & p < 1 & is.finite(xi) & is.finite(sigma) &
    is.finite(kappa) & sigma > 0
  kz <- ok & abs(kappa) < 1e-8
  if (any(kz)) {
    out[kz] <- xi[kz] - sigma[kz] * log(-log(p[kz]))
  }
  kn <- ok & !kz
  if (any(kn)) {
    out[kn] <- xi[kn] + sigma[kn] * (1 - (-log(p[kn]))^kappa[kn]) / kappa[kn]
  }
  out
}

rGEV <- function(n, xi=0, sigma=1, kappa=0) {
  p <- stats::runif(n, min=1e-10, max=1 - 1e-10)
  qGEV(p, xi=xi, sigma=sigma, kappa=kappa)
}

