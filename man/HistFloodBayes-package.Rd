\name{HistFloodBayes-package}
\alias{HistFloodBayes}
\alias{HistFloodBayes-package}
\docType{package}

\title{Bayesian flood-frequency models with censored information}

\description{
 The \pkg{HistFloodBayes} package provides a Bayesian framework for flood-frequency analysis combining systematic discharge observations, censored annual maxima, and uncertain historical flood information.
 The models are implemented in Stan and can be fitted through a simple R interface. 
 Four probability distributions are currently supported:
 Generalized Extreme Value (GEV), 
 three-parameter lognormal-type (LN3), 
 Burr type III (BrIII), 
 and Two-Component Extreme Value (TCEV).
}

\details{
 Flood-frequency estimation can be particularly challenging in catchments with short systematic discharge records, numerous years with zero or very low annual maxima, and occasional exceptionally large floods. 
 Historical documentary information can help constrain the upper tail of flood-frequency distributions, but historical discharge estimates are often uncertain and the historical record may be incomplete below a perception threshold.

 The package allows three types of observations to be combined within a single Bayesian likelihood:
  \describe{
    \item{Exact observations}{
      Systematic annual maximum discharges whose values are treated as known. 
      Their likelihood contributions are given by the probability density of the fitted distribution.
    }
    \item{Interval-censored observations}{
      Historical flood peaks whose magnitudes are known only to lie between specified lower and upper discharge bounds.
      Their likelihood contributions are the probabilities assigned to these intervals by the fitted distribution.
    }
    \item{Threshold-censored observations}{
      Years in which the annual maximum discharge is known or assumed not to have exceeded a specified threshold. 
      This formulation can represent both low-flow censoring within the systematic record and historical periods characterized by different perception thresholds.
    }
  }

  Bayesian inference is performed using Stan, which implements Hamiltonian Monte Carlo sampling. 
  The fitted models provide posterior distributions of the parameters, from which flood quantiles, return periods, and their associated uncertainties can be estimated.

  The following fitting functions are available:
  \code{\link{fit_gev}}, 
  \code{\link{fit_ln3}},
  \code{\link{fit_briii}}, 
  and \code{\link{fit_tcev}}.
  The corresponding Stan models are distributed with the package in \file{inst/stan/}.

  The package also provides density, cumulative probability, quantile, and random generation functions for the four distributions. 

  The reference prior specifications follow those adopted in Viglione et al. (submitted), with options for modifying the prior distributions of selected model parameters.

  The methodology was developed and investigated in an application to the Almanzora River in southeastern Spain, an ephemeral Mediterranean river with a short systematic record and multi-centennial historical flood information. 
  The application examines the influence of low-flow censoring, historical perception thresholds, uncertainty in historical discharge magnitudes, prior assumptions, and probability model selection on the estimation of rare flood probabilities.

  The package is intended as a methodological tool that can be applied to other catchments for which systematic and historical flood information is available. 
  The original hydrological data from the Almanzora case study are not distributed with the package. 
  Instead, the package includes examples based on synthetic datasets.
}

\references{
  Viglione, A., Sánchez-García, C., and Schulte, L. (submitted).
  Bayesian Flood-Frequency Analysis with Historical Information and Low-Flow Censoring in an Ephemeral Mediterranean River.
  Manuscript submitted to \emph{Hydrological Sciences Journal}.
}

\seealso{
  \code{\link{fit_gev}},
  \code{\link{fit_ln3}},
  \code{\link{fit_briii}},
  \code{\link{fit_tcev}}
}

\author{
  Alberto Viglione
}

\keyword{package}
