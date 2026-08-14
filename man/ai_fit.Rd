\name{ai_fit}
\alias{ai_fit}
\alias{coef.ai_fit}
\alias{print.ai_fit}
\alias{summary.ai_fit}
\alias{print.summary_ai_fit}
\alias{formula.ai_fit}
\alias{nobs.ai_fit}
\alias{vcov.ai_fit}
\alias{confint.ai_fit}
\title{Fit the Areal-Infill Local-Difference Estimator}
\usage{
ai_fit(
  formula,
  data,
  mass,
  controls = NULL,
  adjacency = c("rook", "queen"),
  neighborhood_order = 1L,
  neighbor_weights = c("equal", "shared_boundary"),
  snap = NULL,
  rank_tol = sqrt(.Machine$double.eps)
)
}
\arguments{
\item{formula}{A formula such as \code{y ~ x} or
\code{y ~ x1 + x2}. Its right-hand side lists effects to estimate and report.
All terms must be bare numeric column names.}
\item{data}{An \code{sf} polygon or multipolygon object with one row per
observed region.}
\item{mass}{A mass-column name or one-sided formula such as
\code{~ population}.}
\item{controls}{Optional nuisance controls supplied as a one-sided formula,
such as \code{~ elevation + urban}, or as a character vector. Control slopes
are not reported and need not be locally identified.}
\item{adjacency}{\code{"rook"} for shared boundary segments or
\code{"queen"} for any boundary contact.}
\item{neighborhood_order}{Positive graph-neighborhood order used for local
comparisons.}
\item{neighbor_weights}{Equal or shared-boundary comparison weights.}
\item{snap}{Optional tolerance passed to \code{spdep::poly2nb()}.}
\item{rank_tol}{Numerical rank tolerance between zero and one for the local
partialling-out step.}
}
\value{An object of class \code{ai_fit}. Its coefficient vector is the
mass-weighted average of the reported local target slopes. Nuisance control
slopes are omitted.}
\details{
For scalar treatment, the estimator is
\deqn{
\widehat\tau=\sum_i \mu_i
\frac{\sum_{j\in N_i}w_{ij}(x_i-x_j)(y_i-y_j)}
{\sum_{j\in N_i}w_{ij}(x_i-x_j)^2}.
}
When controls are supplied, the estimator first removes their local movement
from both the target variables and the outcome. It estimates the reported
effects from the target movement that remains. Controls may be locally
constant, duplicated, or otherwise rank deficient because their coefficients
are not estimands. The residualized target variables must still be full rank.
Thus a target that is locally collinear with a control is not estimable.
Where a control is locally constant, it contributes no difference to remove;
the theory instead requires its coefficient contribution to satisfy the
paper's smoothness approximation.

This is the weighted Frisch--Waugh--Lovell calculation applied to neighboring
differences. The package never prints arbitrary control slopes, silently drops
a region, or discards an invalid inference draw. Coefficients and all later
inference contain only the variables on the main formula's right-hand side.

Outcome, target, and control columns must be regional means formed with the
same mass so that they can be aggregated after a merge. A merged binary
control is interpreted as its mass-weighted share in the union.
}
\examples{
dat <- ai_example_grid(4)
fit <- ai_fit(y ~ x, dat, mass = ~ mass)
coef(fit)
summary(fit)

dat$constant_control <- 1
fit_controlled <- ai_fit(
  y ~ x, dat, mass = ~ mass, controls = ~ constant_control
)
coef(fit_controlled)
}
