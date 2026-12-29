\name{TCEV}
\alias{dTCEV}
\alias{pTCEV}
\alias{qTCEV}
\alias{rTCEV}
\title{Two-Component Extreme Value distribution functions}
\description{Density, cumulative probability, quantile and random generator.}
\usage{
 dTCEV(x, lambda1, theta1, lambda_ast, theta_ast)
 pTCEV(q, lambda1, theta1, lambda_ast, theta_ast)
 qTCEV(p, lambda1, theta1, lambda_ast, theta_ast, lower=-Inf, upper=Inf,
       tol=.Machine$double.eps^0.5, maxiter=100)
 rTCEV(n, lambda1, theta1, lambda_ast, theta_ast)}
\arguments{
 \item{x, q}{Discharge value(s).}
 \item{p}{Non-exceedance probability (strictly between 0 and 1).}
 \item{n}{Number of random values.}
 \item{lambda1}{Positive ordinary-component frequency parameter.}
 \item{theta1}{Positive ordinary-component scale parameter.}
 \item{lambda_ast}{Positive reduced extraordinary-component frequency parameter.}
 \item{theta_ast}{Scale ratio \eqn{\theta_2/\theta_1} (positive).}
 \item{lower, upper}{Optional numerical search limits for inversion.}
 \item{tol, maxiter}{Numerical inversion controls.}
}
\details{Functions are vectorized and use the parameterization of the manuscript.
         The quantile is obtained by numerical inversion.
}
\value{A numeric vector.}
\examples{
x <- rTCEV(20, lambda1=5, theta1=40, lambda_ast=0.1, theta_ast=2)
pTCEV(x, lambda1=5, theta1=40, lambda_ast=0.1, theta_ast=2)
}
