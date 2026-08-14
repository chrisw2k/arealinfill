\name{ai_inference}
\alias{ai_test}
\alias{ai_pvalue}
\alias{ai_se}
\alias{ai_tidy}
\alias{coef.ai_inference}
\alias{vcov.ai_inference}
\alias{confint.ai_inference}
\alias{summary.ai_inference}
\alias{print.summary_ai_inference}
\alias{print.ai_test}
\alias{formula.ai_inference}
\alias{nobs.ai_inference}
\title{Post-Estimation Methods for Areal-Infill Inference}
\usage{
ai_test(
  object,
  contrast = NULL,
  null = 0,
  alternative = c("two.sided", "less", "greater"),
  level = 0.95,
  reference = c("auto", "normal", "simulation")
)

ai_pvalue(
  object,
  contrast = NULL,
  null = 0,
  alternative = c("two.sided", "less", "greater"),
  reference = c("auto", "normal", "simulation")
)

ai_se(object, contrast = NULL)

ai_tidy(
  object,
  level = 0.95,
  null = 0,
  reference = c("auto", "normal", "simulation")
)

\method{confint}{ai_inference}(
  object,
  parm,
  level = 0.95,
  reference = c("auto", "normal", "simulation"),
  ...
)
}
\arguments{
\item{object}{An \code{ai_coarsen} or \code{ai_influence} object.}
\item{contrast}{A numeric scalar contrast. Named entries are matched to the
reported effect names. Nuisance controls are not available for inference.}
\item{null}{Null value.}
\item{alternative}{Direction of the alternative.}
\item{level}{Confidence level.}
\item{reference}{Automatic, normal, or stored simulation reference law.}
\item{parm}{Coefficient names or indices.}
\item{...}{Additional arguments passed to methods.}
}
\value{
\code{ai_test()} returns an \code{ai_test} object. \code{ai_pvalue()} and
\code{ai_se()} return numeric values. \code{ai_tidy()} returns a data frame.
The S3 methods return the usual coefficient, covariance, interval, and summary
objects. Every result contains reported target effects only; nuisance control
slopes are intentionally absent.
}
\details{
For coarsening and Rademacher inference, empirical p-values use equal tails
with the finite-simulation correction \eqn{(1+\#)/(B+1)}. These p-values are
a package convention obtained by inverting the paper's confidence-interval
logic. Normal merge-influence p-values use standard normal tails.
}
