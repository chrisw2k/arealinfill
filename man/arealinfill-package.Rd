\name{arealinfill-package}
\alias{arealinfill}
\alias{arealinfill-package}
\docType{package}
\title{Local-Difference Estimation and Map-Based Inference for Areal Data}
\description{
The \pkg{arealinfill} package estimates mass-weighted average spatial effects
from polygon-level regional means. It implements a local adjacent-difference
point estimator, an \eqn{m}-out-of-\eqn{n} geographic coarsening bootstrap,
and one-boundary merge-influence inference. Nuisance controls may be partialled
out without estimating or reporting their slopes.
}
\details{
Point estimation always uses all observed regions. The inference procedures
treat the regional partition as the source of uncertainty, conditional on the
realized treatment, effect, and disturbance surfaces. Their coverage therefore
depends on the map-generating assumptions stated in the accompanying paper.
The variables whose effects are reported must remain locally separable after
the nuisance controls are partialled out. Controls themselves may be locally
constant or rank deficient.
}
\author{Christopher W. Engh}
\seealso{\code{\link{ai_fit}}, \code{\link{ai_coarsen}},
  \code{\link{ai_influence}}}
