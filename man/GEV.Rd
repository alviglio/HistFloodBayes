\name{GEV}
\alias{dGEV}
\alias{pGEV}
\alias{qGEV}
\alias{rGEV}
\title{Generalized Extreme Value distribution functions}
\description{Density, cumulative probability, quantile and random generator.}
\usage{
 dGEV(x, xi=0, sigma=1, kappa=0)
 pGEV(q, xi=0, sigma=1, kappa=0)
 qGEV(p, xi=0, sigma=1, kappa=0)
 rGEV(n, xi=0, sigma=1, kappa=0)}
\arguments{
 \item{x, q}{Discharge value(s).}
 \item{p}{Non-exceedance probability (strictly between 0 and 1).}
 \item{n}{Number of random values.}
 \item{xi}{Location parameter.}
 \item{sigma}{Positive scale parameter.}
 \item{kappa}{Shape parameter; \eqn{\kappa=0} uses the limiting case.}
}
\details{Functions are vectorized and use the parameterization of the manuscript.
}
\value{A numeric vector.}
\examples{
x <- rGEV(20, xi=100, sigma=70, kappa=-0.15)
pGEV(x, xi=100, sigma=70, kappa=-0.15)
}
