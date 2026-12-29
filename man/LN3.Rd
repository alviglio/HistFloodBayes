\name{LN3}
\alias{dLN3}
\alias{pLN3}
\alias{qLN3}
\alias{rLN3}
\title{LN3 transformation model distribution functions}
\description{Density, cumulative probability, quantile and random generator.}
\usage{
 dLN3(x, xi=0, sigma=1, kappa=0)
 pLN3(q, xi=0, sigma=1, kappa=0)
 qLN3(p, xi=0, sigma=1, kappa=0)
 rLN3(n, xi=0, sigma=1, kappa=0)}
\arguments{
 \item{x, q}{Discharge value(s).}
 \item{p}{Non-exceedance probability (strictly between 0 and 1).}
 \item{n}{Number of random values.}
 \item{xi}{Location parameter.}
 \item{sigma}{Positive scale parameter.}
 \item{kappa}{Asymmetry parameter; \eqn{\kappa=0} uses the normal limit.}
}
\details{Functions are vectorized and use the parameterization of the manuscript.
}
\value{A numeric vector.}
\examples{
x <- rLN3(20, xi=100, sigma=70, kappa=-0.2)
pLN3(x, xi=100, sigma=70, kappa=-0.2)
}
