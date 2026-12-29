\name{fit_tcev}
\alias{fit_tcev}
\title{Fit a Bayesian Two-Component Extreme Value model}
\description{Fits exact, interval-censored and threshold-censored flood information using a Stan model.}
\usage{
 fit_tcev(exact=numeric(0), intervals=NULL, thresholds=NULL,
          iter=2000, chains=4, warmup=floor(iter/2),
          seed=NULL, control=list(adapt_delta=0.95), ...)}
\arguments{
 \item{exact}{Numeric vector of exact annual maximum discharges.}
 \item{intervals}{Optional two-column data frame or matrix of lower and upper bounds.}
 \item{thresholds}{Optional data frame with \code{threshold} and \code{n_below}.}
 \item{iter}{Iterations per Markov chain, including warmup.}
 \item{chains}{Number of Markov chains.}
 \item{warmup}{Warmup iterations per chain.}
 \item{seed}{Optional random seed.}
 \item{control}{Controls passed to \code{rstan::sampling()}; defaults to
       \code{list(adapt_delta=0.95)}.}
 \item{...}{Additional arguments passed to \code{rstan::sampling()}.}
}
\details{The likelihood combines densities for exact observations, probability differences \eqn{F(U)-F(L)} for intervals, and factors \eqn{F(u)^n} for non-exceedance years. 
         Default reference priors are independent \eqn{U(-5,15)} priors for \eqn{\log\lambda_1}, \eqn{\log\theta_1} and \eqn{\log\lambda^*}, and \eqn{U(0,15)} for \eqn{\log\theta^*}.
         Reduced parameters satisfy \eqn{\theta^*=\theta_2/\theta_1 \ge 1}.
         The TCEV prior is fixed in this minimal version.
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
  fit01 <- fit_tcev(exact, intervals, thresholds, iter=5000, seed=123)
   print(fit01)
}
}
