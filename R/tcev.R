# Distribution functions for the TCEV model.

dTCEV <- function(x, lambda1, theta1, lambda_ast, theta_ast) {
  a <- .recycle_args(x, lambda1, theta1, lambda_ast, theta_ast)
  x <- a[[1]]; lambda1 <- a[[2]]; theta1 <- a[[3]]; lambda_ast <- a[[4]]; theta_ast <- a[[5]]
  out <- rep(NaN, length(x))
  ok <- is.finite(x) & is.finite(lambda1) & lambda1 > 0 & is.finite(theta1) & theta1 > 0 &
    is.finite(lambda_ast) & lambda_ast > 0 & is.finite(theta_ast) & theta_ast > 0
  if (any(ok)) {
    z <- x[ok] / theta1[ok] - log(lambda1[ok])
    F <- exp(-exp(-z) - lambda_ast[ok] * exp(-z / theta_ast[ok]))
    rate <- 1 / theta1[ok] * (exp(-z) + lambda_ast[ok] / theta_ast[ok] * exp(-z / theta_ast[ok]))
    out[ok] <- rate * F
  }
  out
}

pTCEV <- function(q, lambda1, theta1, lambda_ast, theta_ast) {
  a <- .recycle_args(q, lambda1, theta1, lambda_ast, theta_ast)
  q <- a[[1]]; lambda1 <- a[[2]]; theta1 <- a[[3]]; lambda_ast <- a[[4]]; theta_ast <- a[[5]]
  out <- rep(NaN, length(q))
  ok <- is.finite(q) & is.finite(lambda1) & lambda1 > 0 & is.finite(theta1) & theta1 > 0 &
    is.finite(lambda_ast) & lambda_ast > 0 & is.finite(theta_ast) & theta_ast > 0
  if (any(ok)) {
    z <- q[ok] / theta1[ok] - log(lambda1[ok])
    out[ok] <- exp(-exp(-z) - lambda_ast[ok] * exp(-z / theta_ast[ok]))
  }
  out
}

qTCEV <- function(p, lambda1, theta1, lambda_ast, theta_ast,
                  lower=-Inf, upper=Inf, tol=.Machine$double.eps^0.5,
                  maxiter=100) {
  a <- .recycle_args(p, lambda1, theta1, lambda_ast, theta_ast)
  p <- a[[1]]; lambda1 <- a[[2]]; theta1 <- a[[3]]; lambda_ast <- a[[4]]; theta_ast <- a[[5]]
  out <- rep(NaN, length(p))
  for (i in seq_along(p)) {
    if (!is.finite(p[i]) || p[i] <= 0 || p[i] >= 1 ||
        !is.finite(lambda1[i]) || lambda1[i] <= 0 ||
        !is.finite(theta1[i]) || theta1[i] <= 0 ||
        !is.finite(lambda_ast[i]) || lambda_ast[i] <= 0 ||
        !is.finite(theta_ast[i]) || theta_ast[i] <= 0) next

    lo <- if (is.finite(lower)) lower else min(0, theta1[i] * (log(lambda1[i]) - 20 * max(1, theta_ast[i])))
    hi <- if (is.finite(upper)) upper else max(0, theta1[i] * (log(lambda1[i]) + 20 * max(1, theta_ast[i])))

    f_lo <- pTCEV(lo, lambda1[i], theta1[i], lambda_ast[i], theta_ast[i]) - p[i]
    f_hi <- pTCEV(hi, lambda1[i], theta1[i], lambda_ast[i], theta_ast[i]) - p[i]

    n_expand <- 0
    while (is.finite(f_lo) && f_lo > 0 && n_expand < 50) {
      lo <- lo - max(1, abs(theta1[i]) * max(1, theta_ast[i]) * 5)
      f_lo <- pTCEV(lo, lambda1[i], theta1[i], lambda_ast[i], theta_ast[i]) - p[i]
      n_expand <- n_expand + 1
    }

    n_expand <- 0
    while (is.finite(f_hi) && f_hi < 0 && n_expand < 50) {
      hi <- hi + max(1, abs(theta1[i]) * max(1, theta_ast[i]) * 5)
      f_hi <- pTCEV(hi, lambda1[i], theta1[i], lambda_ast[i], theta_ast[i]) - p[i]
      n_expand <- n_expand + 1
    }

    if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo > 0 || f_hi < 0) next

    out[i] <- stats::uniroot(
      function(x) pTCEV(x, lambda1[i], theta1[i], lambda_ast[i], theta_ast[i]) - p[i],
      lower=lo, upper=hi, tol=tol, maxiter=maxiter
    )$root
  }
  out
}

rTCEV <- function(n, lambda1, theta1, lambda_ast, theta_ast) {
  p <- stats::runif(n, min=1e-10, max=1 - 1e-10)
  qTCEV(p, lambda1=lambda1, theta1=theta1, lambda_ast=lambda_ast, theta_ast=theta_ast)
}
