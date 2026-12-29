\name{fit_briii}
\alias{fit_briii}
\title{Fit a Bayesian Burr type III model}
\description{Fits exact, interval-censored and threshold-censored flood information using a Stan model.}
\usage{
 fit_briii(exact=numeric(0), intervals=NULL, thresholds=NULL,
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
         Default reference priors are \eqn{\log\sigma \sim N(0,10^2)}, \eqn{\kappa_1 \sim N^+(0,10^2)}, and \eqn{\kappa_2 \sim N^+(0,10^2)} (positive-truncated normal).
         Custom prior names: 
         \code{log_sigma_prior_mean}, \code{log_sigma_prior_sd},
         \code{kappa1_prior_mean}, \code{kappa1_prior_sd},
         \code{kappa2_prior_mean}, \code{kappa2_prior_sd}.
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
  fit01 <- fit_briii(exact, intervals, thresholds, iter=5000, seed=123)
   print(fit01)

  # more informative priors
  fit02 <- fit_briii(exact, intervals, thresholds,
                     prior=list(log_sigma_prior_mean=log(150),
                     log_sigma_prior_sd=1,
                     kappa1_prior_mean=1,
                     kappa1_prior_sd=0.5,
                     kappa2_prior_mean=0.3,
                     kappa2_prior_sd=0.2),
                   iter=5000, seed=123)
   print(fit02, pars=c("sigma", "kappa1", "kappa2"))
}
}
