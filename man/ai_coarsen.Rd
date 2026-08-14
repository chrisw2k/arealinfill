\name{ai_coarsen}
\alias{ai_coarsen}
\alias{print.ai_coarsen}
\title{Geographic m-out-of-n Coarsening Bootstrap}
\usage{
ai_coarsen(
  object,
  m,
  B = 499L,
  rate = "sqrt",
  merge_rule = c("uniform", "mass_balanced"),
  balance = 2,
  seed = NULL,
  level = 0.95,
  keep_membership = FALSE
)
}
\arguments{
\item{object}{An \code{ai_fit} object.}
\item{m}{Number of connected regions in each coarsened map.}
\item{B}{Number of coarsening draws.}
\item{rate}{\code{"sqrt"} or a function mapping a region count to the
estimator's convergence rate.}
\item{merge_rule}{Uniform eligible-edge selection or a mass-balanced rule.}
\item{balance}{Nonnegative strength of the mass-balance preference.}
\item{seed}{Optional random seed.}
\item{level}{Default confidence level.}
\item{keep_membership}{Retain each original-to-coarse membership vector.}
}
\value{An object of classes \code{ai_coarsen} and \code{ai_inference}.}
\details{
Each draw starts from the original map and erases shared boundaries until
exactly \eqn{m} connected unions remain. Masses and outcome, target, and control means
are recomputed from additive totals, adjacency is rebuilt, and the complete
point estimator is recalculated. If the original fit contains nuisance
controls, the same controls are aggregated and partialled out in every draw.
Only reported target effects appear in the bootstrap output. A draw that makes
a target inseparable from the controls is not silently discarded.

If \eqn{T^*=r_m(\widehat\tau_m^*-\widehat\tau_n)}, the confidence interval
uses the reversed quantiles
\deqn{
[\widehat\tau_n-q_{1-\alpha/2}(T^*)/r_n,
 \widehat\tau_n-q_{\alpha/2}(T^*)/r_n].
}
Coverage requires a common limiting law, a valid rate, projectivity,
conditional forgetting, and a predeclared outcome-blind merge rule. The
package cannot verify these assumptions from one observed map.
}
\examples{
\dontrun{
dat <- ai_example_grid(6)
fit <- ai_fit(y ~ x, dat, mass = "mass")
boot <- ai_coarsen(fit, m = 18, B = 499, seed = 1)
summary(boot)
confint(boot)
}
}
