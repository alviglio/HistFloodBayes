\name{BrIII}
\alias{dBrIII}
\alias{pBrIII}
\alias{qBrIII}
\alias{rBrIII}
\title{Burr type III distribution functions}
\description{Density, cumulative probability, quantile and random generator.}
\usage{
 dBrIII(x, sigma, kappa1, kappa2)
 pBrIII(q, sigma, kappa1, kappa2)
 qBrIII(p, sigma, kappa1, kappa2)
 rBrIII(n, sigma, kappa1, kappa2)}
\arguments{
 \item{x, q}{Discharge value(s).}
 \item{p}{Non-exceedance probability (strictly between 0 and 1).}
 \item{n}{Number of random values.}
 \item{sigma}{Positive scale parameter.}
 \item{kappa1}{Positive first shape parameter.}
 \item{kappa2}{Positive second shape parameter.}
}
\details{Functions are vectorized and use the parameterization of the manuscript.
}
\value{A numeric vector.}
\examples{
x <- rBrIII(20, sigma=120, kappa1=0.8, kappa2=0.4)
pBrIII(x, sigma=120, kappa1=0.8, kappa2=0.4)
}
