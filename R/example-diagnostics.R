#' Construct a small polygon example
#'
#' Creates a regular square `sf` tessellation with smooth effects and an
#' outcome generated from one or two treatment surfaces. It is intended for
#' examples and unit tests, not as a model of a particular application.
#'
#' @param n_side Number of cells along each side of the square.
#' @param multiple Logical; include two treatments when `TRUE`.
#' @return An `sf` object with columns `y`, `x` (or `x1`, `x2`), `mass`, and
#'   latent columns used only to explain the example.
#' @export
ai_example_grid <- function(n_side = 6L, multiple = FALSE) {
  if (!.ai_is_integerish(n_side) || n_side < 2L) {
    .ai_abort("`n_side` must be an integer of at least 2.")
  }
  if (!.ai_is_flag(multiple)) {
    .ai_abort("`multiple` must be `TRUE` or `FALSE`.")
  }
  bbox = sf::st_bbox(
    c(xmin = 0, ymin = 0, xmax = 1, ymax = 1),
    crs = sf::st_crs(NA)
  )
  geometry = sf::st_make_grid(
    sf::st_as_sfc(bbox),
    n = c(as.integer(n_side), as.integer(n_side)),
    what = "polygons"
  )
  centers = sf::st_coordinates(sf::st_centroid(geometry))
  s1 = centers[, 1L]
  s2 = centers[, 2L]
  mass = as.numeric(sf::st_area(geometry))
  mass = mass / sum(mass)
  disturbance = 0.15 * sin(pi * s1) * cos(pi * s2)

  if (!isTRUE(multiple)) {
    x = s1 + 0.7 * s2 + 0.12 * sin(7 * pi * s1) * cos(5 * pi * s2)
    beta = 1 + 0.25 * s1
    y = x * beta + disturbance
    return(sf::st_sf(
      y = y,
      x = x,
      mass = mass,
      beta = beta,
      disturbance = disturbance,
      geometry = geometry
    ))
  }

  x1 = s1
  x2 = s2
  beta1 = 2 + 0.2 * s1
  beta2 = -1 + 0.2 * s2
  y = x1 * beta1 + x2 * beta2 + disturbance
  sf::st_sf(
    y = y,
    x1 = x1,
    x2 = x2,
    mass = mass,
    beta1 = beta1,
    beta2 = beta2,
    disturbance = disturbance,
    geometry = geometry
  )
}

#' Extract design and numerical diagnostics
#'
#' @param object An `ai_fit` or `ai_inference` object.
#' @return A data frame for a fitted estimator or a list for an inference
#'   object. Local fit diagnostics report the control-space rank and the
#'   strength of target variation remaining after controls are partialled out.
#' @export
ai_diagnose <- function(object) {
  fit = if (inherits(object, "ai_inference")) object$fit else object
  if (!inherits(fit, "ai_fit")) .ai_abort("Unsupported object class.")
  local = data.frame(
    region = seq_len(nrow(fit$data)),
    mass = fit$mass,
    degree = lengths(fit$neighbors),
    residualized_target_minimum_eigenvalue =
      fit$diagnostics$local_minimum_eigenvalues,
    residualized_target_condition_number =
      fit$diagnostics$local_condition_numbers,
    target_rank = fit$diagnostics$local_target_ranks,
    control_rank = fit$diagnostics$local_control_ranks,
    minimum_target_variation_fraction =
      fit$diagnostics$local_target_variation_fractions,
    row.names = NULL
  )
  local = cbind(local, as.data.frame(fit$local_coefficients, check.names = FALSE))
  if (!inherits(object, "ai_inference")) return(local)
  list(
    local = local,
    inference = object$diagnostics,
    sites = if (inherits(object, "ai_influence")) object$sites else NULL
  )
}

#' @export
nobs.ai_fit <- function(object, ...) nrow(object$data)

#' @export
nobs.ai_inference <- function(object, ...) nrow(object$fit$data)

#' @export
formula.ai_fit <- function(x, ...) x$formula

#' @export
formula.ai_inference <- function(x, ...) x$fit$formula
