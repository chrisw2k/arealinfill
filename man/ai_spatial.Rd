\name{ai_spatial}
\alias{ai_adjacency}
\alias{ai_boundary_sites}
\alias{ai_example_grid}
\alias{ai_diagnose}
\title{Spatial Utilities for Areal-Infill Estimation}
\usage{
ai_adjacency(data, type = c("rook", "queen"), order = 1L, snap = NULL)

ai_boundary_sites(
  object,
  separation = 1L,
  max_sites = Inf,
  random = FALSE,
  seed = NULL
)

ai_example_grid(n_side = 6L, multiple = FALSE)

ai_diagnose(object)
}
\arguments{
\item{data}{An \code{sf} polygon or multipolygon object.}
\item{type}{Rook or queen contiguity.}
\item{order}{Positive graph-neighborhood order.}
\item{snap}{Optional tolerance passed to \code{spdep::poly2nb()}.}
\item{object}{An \code{ai_fit} object, an \code{ai_inference} object, or, for
\code{ai_boundary_sites()}, an \code{sf} object.}
\item{separation}{Nonnegative comparison-graph buffer around selected
boundary sites. Merge edges themselves always use rook adjacency.}
\item{max_sites}{Maximum number of sites to select.}
\item{random}{Randomize the greedy edge order.}
\item{seed}{Optional random seed.}
\item{n_side}{Number of grid cells along each side.}
\item{multiple}{Include two treatments in the example.}
}
\value{
\code{ai_adjacency()} returns a neighbor list. \code{ai_boundary_sites()}
returns a two-column integer matrix. \code{ai_example_grid()} returns an
\code{sf} object. \code{ai_diagnose()} returns local diagnostics or a list of
fit and inference diagnostics. Fit diagnostics include the rank of the local
control space, the fraction of target movement remaining after controls are
partialled out, and the residualized target eigenvalue and condition number.
}
\examples{
dat <- ai_example_grid(4)
rook <- ai_adjacency(dat, "rook")
lengths(rook)
}
