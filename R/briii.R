# Distribution functions for the BRIII model.

dBrIII <- function(x, sigma, kappa1, kappa2) {
  a <- .recycle_args(x, sigma, kappa1, kappa2)
  x <- a[[1]]; sigma <- a[[2]]; kappa1 <- a[[3]]; kappa2 <- a[[4]]
  out <- rep(NaN, length(x))
  ok <- is.finite(x) & x > 0 & is.finite(sigma) & sigma > 0 &
    is.finite(kappa1) & kappa1 > 0 & is.finite(kappa2) & kappa2 > 0
  if (any(ok)) {
    xs <- x[ok] / sigma[ok]
    out[ok] <- 1 / sigma[ok] * (1 + 1 / kappa1[ok] * xs^(-1 / kappa2[ok]))^(-kappa1[ok] * kappa2[ok] - 1) *
      xs^(-1 / kappa2[ok] - 1)
  }
  valid_par <- is.finite(sigma) & sigma > 0 & is.finite(kappa1) & kappa1 > 0 &
    is.finite(kappa2) & kappa2 > 0
  out[valid_par & is.finite(x) & x <= 0] <- 0
  out
}

pBrIII <- function(q, sigma, kappa1, kappa2) {
  a <- .recycle_args(q, sigma, kappa1, kappa2)
  q <- a[[1]]; sigma <- a[[2]]; kappa1 <- a[[3]]; kappa2 <- a[[4]]
  out <- rep(NaN, length(q))
  ok <- is.finite(q) & q > 0 & is.finite(sigma) & sigma > 0 &
    is.finite(kappa1) & kappa1 > 0 & is.finite(kappa2) & kappa2 > 0
  if (any(ok)) {
    xs <- q[ok] / sigma[ok]
    out[ok] <- (1 + 1 / kappa1[ok] * xs^(-1 / kappa2[ok]))^(-kappa1[ok] * kappa2[ok])
  }
  valid_par <- is.finite(sigma) & sigma > 0 & is.finite(kappa1) & kappa1 > 0 &
    is.finite(kappa2) & kappa2 > 0
  out[valid_par & is.finite(q) & q <= 0] <- 0
  out
}

qBrIII <- function(p, sigma, kappa1, kappa2) {
  a <- .recycle_args(p, sigma, kappa1, kappa2)
  p <- a[[1]]; sigma <- a[[2]]; kappa1 <- a[[3]]; kappa2 <- a[[4]]
  out <- rep(NaN, length(p))
  ok <- is.finite(p) & p > 0 & p < 1 & is.finite(sigma) & sigma > 0 &
    is.finite(kappa1) & kappa1 > 0 & is.finite(kappa2) & kappa2 > 0
  if (any(ok)) {
    out[ok] <- sigma[ok] * (kappa1[ok] * (p[ok]^(-1 / (kappa1[ok] * kappa2[ok])) - 1))^(-kappa2[ok])
  }
  out
}

rBrIII <- function(n, sigma, kappa1, kappa2) {
  p <- stats::runif(n, min=1e-10, max=1 - 1e-10)
  qBrIII(p, sigma=sigma, kappa1=kappa1, kappa2=kappa2)
}

