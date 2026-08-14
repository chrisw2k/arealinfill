\name{ai_influence}
\alias{ai_influence}
\alias{print.ai_influence}
\title{One-Boundary Merge-Influence Inference}
\usage{
ai_influence(
  object,
  sites = NULL,
  separation = NULL,
  max_sites = Inf,
  random_sites = FALSE,
  B = 0L,
  seed = NULL,
  level = 0.95
)
}
\arguments{
\item{object}{An \code{ai_fit} object.}
\item{sites}{Optional two-column matrix of adjacent row indices.}
\item{separation}{Nonnegative exclusion-buffer radius. By default, one more
than the estimator's neighborhood order.}
\item{max_sites}{Maximum number of automatically selected sites.}
\item{random_sites}{Randomize automatic site selection.}
\item{B}{Number of optional Rademacher multiplier draws.}
\item{seed}{Optional random seed.}
\item{level}{Default confidence level.}
}
\value{An object of classes \code{ai_influence} and \code{ai_inference}.}
\details{
For \eqn{L} selected sites, let \eqn{\widehat\tau^{(-b)}} be the complete
estimate after boundary \eqn{b} is erased and define
\eqn{\widehat\psi_b=L(\widehat\tau-\widehat\tau^{(-b)})}. The covariance
matrix is the vector extension of
\deqn{
\widehat V_{MI}=L^{-2}\sum_b
(\widehat\psi_b-\bar{\widehat\psi})^2.
}
There is no Bessel correction. Coverage requires the selected merge effects to
recover the local influence contributions that span the estimator's leading
map variation, together with the local-independence and no-dominance
conditions in the paper.

If the original fit contains nuisance controls, the same controls are
aggregated and partialled out after every one-boundary merge. Only reported
target effects appear in the influence estimates and covariance matrix. A
site that makes a target inseparable from the controls is invalid under this
procedure and causes an error rather than being silently omitted.
}
\examples{
\dontrun{
dat <- ai_example_grid(7)
fit <- ai_fit(y ~ x, dat, mass = "mass")
inf <- ai_influence(fit, B = 999, seed = 1)
summary(inf, reference = "normal")
}
}
