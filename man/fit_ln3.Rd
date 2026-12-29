\name{fit_ln3}
\alias{fit_ln3}
\title{Fit a Bayesian three-parameter lognormal-type transformation model}
\description{Fits exact, interval-censored and threshold-censored flood information using a Stan model.}
\usage{
 fit_ln3(exact=numeric(0), intervals=NULL, thresholds=NULL,
         prior=NULL, iter=2000, chains=4,
         warmup=floor(iter/2), seed=NULL,
         control=list(adapt_delta=0.95), ...)}
\arguments{
 \item{exact}{Numeric vector of exact annual maximum discharges.}
 \item{intervals}{Optional two-column data frame or matrix of lower and upper
       bounds for historical flood peaks.}
 \item{thresholds}{Optional data frame with \code{threshold} and \code{n_below}.
       Each row represents a block of years with annual maxima below that threshold.}
 \item{iter}{Iterations per Markov chain, including warmup.}
 \item{chains}{Number of Markov chains.}
 \item{warmup}{Warmup iterations per chain.}
 \item{seed}{Optional random seed.}
 \item{control}{Controls passed to \code{rstan::sampling()}; defaults to
       \code{list(adapt_delta=0.95)}.}
 \item{...}{Additional arguments passed to \code{rstan::sampling()}.}
 \item{prior}{Optional named list overriding individual prior means or standard deviations. See Details.}
}
\details{The likelihood combines densities for exact observations, probability differences \eqn{F(U)-F(L)} for intervals, and factors \eqn{F(u)^n} for non-exceedance years. 
         Default reference priors are \eqn{\xi \sim N(0,10000^2)}, \eqn{\log\sigma \sim N(0,10^2)}, and \eqn{\kappa \sim N(0,10^2)}.
         Custom prior names: 
         \code{xi_prior_mean}, \code{xi_prior_sd},
         \code{log_sigma_prior_mean}, \code{log_sigma_prior_sd},
         \code{kappa_prior_mean}, \code{kappa_prior_sd}.
}
\value{An \code{rstan} \code{stanfit} object.}
\examples{
# Entirely synthetic data.
set.seed(123)
y <- c(rep(0, 18), rgamma(34, shape=0.8, scale=90),
       450 + rexp(8, rate=1/700))
u <- 10
exact <- y[y >= u]
thresholds <- data.frame(threshold=c(u, 700, 1000), n_below=c(sum(y < u), 50, 200))
intervals <- data.frame(lower=c(700, 800, 1000), upper=c(900, 1100, 1400))
\dontrun{
  # very weak priors
  fit01 <- fit_ln3(exact, intervals, thresholds, iter=5000, seed=123)
   print(fit01)

  # more informative priors
  fit02 <- fit_ln3(exact, intervals, thresholds,
                   prior=list(xi_prior_sd=500,
                              log_sigma_prior_mean=log(70),
                              log_sigma_prior_sd=2,
                              kappa_prior_sd=0.3),
                   iter=5000, seed=123)
   print(fit02, pars=c("xi", "sigma", "kappa"))
}
}
