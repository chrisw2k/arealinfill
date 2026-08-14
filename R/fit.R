.ai_local_estimates <- function(y, x, mass, nb, weights, rank_tol,
                                target_index) {
  n = nrow(x)
  p = ncol(x)
  control_index = setdiff(seq_len(p), target_index)
  target_names = colnames(x)[target_index]
  local = matrix(NA_real_, nrow = n, ncol = length(target_index))
  min_eigen = numeric(n)
  max_eigen = numeric(n)
  condition = numeric(n)
  target_rank = integer(n)
  control_rank = integer(n)
  full_rank = integer(n)
  unique_fraction = numeric(n)

  for (i in seq_len(n)) {
    j = nb[[i]]
    if (!length(j)) .ai_abort("Region %s has no neighbors.", i)
    dx = sweep(x[j, , drop = FALSE], 2L, x[i, ], FUN = function(a, b) b - a)
    dy = y[i] - y[j]
    w = weights[[i]]
    if (length(w) != length(j) || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
      .ai_abort("The comparison weights for region %s are invalid.", i)
    }
    w = w / sum(w)
    weighted_dx = sweep(dx, 1L, sqrt(w), "*")
    weighted_dy = sqrt(w) * dy
    raw_target_scale = sqrt(colSums(
      weighted_dx[, target_index, drop = FALSE]^2
    ))

    # Partial out every control difference. Scaling the columns before the SVD
    # makes the numerical rank decision invariant to the controls' units.
    if (length(control_index)) {
      control = weighted_dx[, control_index, drop = FALSE]
      control_scale = sqrt(colSums(control^2))
      nonzero_control = which(control_scale > 0)
      if (length(nonzero_control)) {
        control_scaled = sweep(
          control[, nonzero_control, drop = FALSE],
          2L, control_scale[nonzero_control], "/"
        )
        control_svd = svd(
          control_scaled,
          nu = min(nrow(control_scaled), ncol(control_scaled)),
          nv = 0L
        )
        retained_control = which(
          control_svd$d > rank_tol * max(control_svd$d)
        )
        control_rank[[i]] = length(retained_control)
        if (length(retained_control)) {
          control_basis = control_svd$u[, retained_control, drop = FALSE]
          weighted_dx = weighted_dx -
            control_basis %*% crossprod(control_basis, weighted_dx)
          weighted_dy = weighted_dy -
            as.numeric(control_basis %*% crossprod(control_basis, weighted_dy))
        }
      }
    }

    target = weighted_dx[, target_index, drop = FALSE]
    target_scale = sqrt(colSums(target^2))
    no_unique_variation = !is.finite(target_scale) |
      !is.finite(raw_target_scale) |
      raw_target_scale <= 0 |
      target_scale <= rank_tol * raw_target_scale
    if (any(no_unique_variation)) {
      failed = target_names[no_unique_variation]
      .ai_abort(
        paste0(
          "The effect(s) of interest are not locally separable from the controls in region %s: %s. ",
          "After partialling out the controls, these variables have no usable local variation."
        ),
        i, paste(failed, collapse = ", ")
      )
    }
    unique_fraction[[i]] = min(target_scale / raw_target_scale)
    target_scaled = sweep(target, 2L, target_scale, "/")
    target_gram_scaled = crossprod(target_scaled)
    target_singular = svd(target_scaled, nu = 0L, nv = 0L)$d
    target_rank[[i]] = sum(target_singular > rank_tol * max(target_singular))
    if (target_rank[[i]] < length(target_index)) {
      .ai_abort(
        paste0(
          "The effects of interest are not locally separable from one another and the controls ",
          "in region %s. After partialling out the controls, the local target matrix has rank %s ",
          "but %s reported effects require independent variation."
        ),
        i, target_rank[[i]], length(target_index)
      )
    }

    target_gram = crossprod(target)
    target_eigen = eigen(target_gram, symmetric = TRUE)$values
    min_eigen[[i]] = min(target_eigen)
    max_eigen[[i]] = max(target_eigen)
    condition[[i]] = max(target_singular) / min(target_singular)
    local[i, ] = as.numeric(
      solve(target_gram_scaled, crossprod(target_scaled, weighted_dy)) /
        target_scale
    )
    full_rank[[i]] = control_rank[[i]] + target_rank[[i]]
  }
  colnames(local) = target_names
  estimate = colSums(local * mass)
  names(estimate) = target_names
  list(
    estimate = estimate,
    local = local,
    min_eigen = min_eigen,
    max_eigen = max_eigen,
    condition = condition,
    target_rank = target_rank,
    control_rank = control_rank,
    full_rank = full_rank,
    unique_fraction = unique_fraction
  )
}

#' Fit the areal-infill local-difference estimator
#'
#' `ai_fit()` computes a local adjacent-difference slope around every observed
#' region and then averages those local slopes using the supplied regional
#' masses. Every original region enters the point estimator.
#'
#' @param formula A formula such as `y ~ x` or `y ~ x1 + x2`. Its right-hand
#'   side lists the effects to estimate and report. All terms must be
#'   untransformed numeric columns.
#' @param data An `sf` polygon or multipolygon object with one row per region.
#' @param mass A mass-column name or a one-sided formula such as `~ population`.
#'   Outcome, target, and control columns must be means formed with this same
#'   mass.
#' @param controls Optional bare numeric control columns, supplied as a
#'   one-sided formula such as `~ elevation + latitude` or a character vector.
#'   Their slopes are not reported and need not be locally identified.
#' @param adjacency Rook or queen contiguity for estimation neighborhoods.
#' @param neighborhood_order Positive graph-neighborhood order.
#' @param neighbor_weights Equal or shared-boundary comparison weights.
#' @param snap Optional tolerance passed to [spdep::poly2nb()].
#' @param rank_tol Numerical rank tolerance between zero and one for the local
#'   partialling-out step.
#' @return An object of class `ai_fit`. Its coefficients contain only the
#'   effects listed in `formula`; nuisance control slopes are omitted.
#' @export
ai_fit <- function(formula, data, mass, controls = NULL,
                   adjacency = c("rook", "queen"),
                   neighborhood_order = 1L,
                   neighbor_weights = c("equal", "shared_boundary"),
                   snap = NULL,
                   rank_tol = sqrt(.Machine$double.eps)) {
  call = match.call()
  .ai_check_sf(data)
  data = .ai_mark_validated_partition(data)
  adjacency = match.arg(adjacency)
  neighbor_weights = match.arg(neighbor_weights)
  if (!.ai_is_integerish(neighborhood_order) || neighborhood_order < 1L) {
    .ai_abort("`neighborhood_order` must be a positive integer.")
  }
  if (!.ai_is_finite_number(rank_tol) || rank_tol <= 0 || rank_tol >= 1) {
    .ai_abort("`rank_tol` must be finite and lie strictly between zero and one.")
  }
  variables = .ai_parse_formula(formula, data)
  control_names = .ai_parse_controls(controls, data)
  if (length(intersect(variables$x, control_names))) {
    .ai_abort("A column cannot be both an effect of interest and a control.")
  }
  explanatory_names = c(variables$x, control_names)
  mass_name = .ai_mass_name(mass, data)
  if (variables$y %in% explanatory_names) {
    .ai_abort("The outcome column cannot also appear as an explanatory variable.")
  }
  if (mass_name %in% c(variables$y, explanatory_names)) {
    .ai_abort("The mass column must be distinct from the outcome and explanatory columns.")
  }
  needed = unique(c(variables$y, explanatory_names, mass_name))
  .ai_check_numeric_columns(data, needed)
  .ai_check_complete(data, needed)

  raw_mass = data[[mass_name]]
  normalized_mass = .ai_normalize_mass(raw_mass)
  y = data[[variables$y]]
  x = as.matrix(sf::st_drop_geometry(data)[explanatory_names])
  storage.mode(x) = "double"
  colnames(x) = explanatory_names

  nb = ai_adjacency(
    data,
    type = adjacency,
    order = as.integer(neighborhood_order),
    snap = snap
  )
  isolates = which(lengths(nb) == 0L)
  if (length(isolates)) {
    .ai_abort("Region(s) without estimation neighbors: %s.", paste(isolates, collapse = ", "))
  }
  weights = .ai_neighbor_weights(
    data,
    nb,
    scheme = neighbor_weights,
    adjacency_type = adjacency,
    order = as.integer(neighborhood_order)
  )
  fitted = .ai_local_estimates(
    y = y,
    x = x,
    mass = normalized_mass,
    nb = nb,
    weights = weights,
    rank_tol = rank_tol,
    target_index = seq_along(variables$x)
  )

  structure(
    list(
      call = call,
      formula = formula,
      data = data,
      outcome = variables$y,
      treatments = variables$x,
      targets = variables$x,
      controls = control_names,
      regressors = explanatory_names,
      mass_name = mass_name,
      raw_mass_total = sum(raw_mass),
      mass = normalized_mass,
      adjacency = adjacency,
      neighborhood_order = as.integer(neighborhood_order),
      neighbor_weights = neighbor_weights,
      snap = snap,
      rank_tol = rank_tol,
      neighbors = nb,
      weights = weights,
      coefficients = fitted$estimate,
      local_coefficients = fitted$local,
      diagnostics = list(
        n = nrow(data),
        p = length(explanatory_names),
        q = length(variables$x),
        number_controls = length(control_names),
        minimum_target_variation_fraction = min(fitted$unique_fraction),
        minimum_local_eigenvalue = min(fitted$min_eigen),
        maximum_local_condition = max(fitted$condition),
        local_minimum_eigenvalues = fitted$min_eigen,
        local_condition_numbers = fitted$condition,
        local_target_ranks = fitted$target_rank,
        local_control_ranks = fitted$control_rank,
        local_full_ranks = fitted$full_rank,
        local_target_variation_fractions = fitted$unique_fraction
      )
    ),
    class = "ai_fit"
  )
}

#' @export
coef.ai_fit <- function(object, ...) {
  object$coefficients
}

#' @export
print.ai_fit <- function(x, ...) {
  cat("Areal-infill local-difference fit\n")
  cat(sprintf(
    "Regions: %s | Effects reported: %s | Nuisance controls: %s\n",
    x$diagnostics$n, x$diagnostics$q, x$diagnostics$number_controls
  ))
  cat(sprintf(
    "Adjacency: %s (order %s) | Weights: %s\n\n",
    x$adjacency, x$neighborhood_order, x$neighbor_weights
  ))
  print(x$coefficients)
  invisible(x)
}

#' @export
summary.ai_fit <- function(object, ...) {
  result = list(
    call = object$call,
    coefficients = object$coefficients,
    diagnostics = object$diagnostics,
    controls = object$controls,
    adjacency = object$adjacency,
    neighborhood_order = object$neighborhood_order,
    neighbor_weights = object$neighbor_weights
  )
  class(result) = "summary_ai_fit"
  result
}

#' @export
print.summary_ai_fit <- function(x, ...) {
  cat("Areal-infill local-difference estimator\n\n")
  print(x$call)
  cat("\nPoint estimates (no standard errors attached):\n")
  print(x$coefficients)
  if (length(x$controls)) {
    cat(sprintf(
      paste0(
        "\nControlled for without reporting slopes: %s\n",
        "Smallest local fraction of target movement left after controls: %.4g\n"
      ),
      paste(x$controls, collapse = ", "),
      x$diagnostics$minimum_target_variation_fraction
    ))
  }
  cat(sprintf(
    paste0(
      "\nRegions: %s | Minimum residualized target eigenvalue: %.4g | ",
      "Maximum residualized target condition number: %.4g\n"
    ),
    x$diagnostics$n,
    x$diagnostics$minimum_local_eigenvalue,
    x$diagnostics$maximum_local_condition
  ))
  cat("Run ai_coarsen() or ai_influence() to attach map-based inference.\n")
  invisible(x)
}

#' @export
vcov.ai_fit <- function(object, ...) {
  .ai_abort(
    "The point fit has no attached variance estimate. Run `ai_coarsen()` or `ai_influence()` first."
  )
}

#' @export
confint.ai_fit <- function(object, parm, level = 0.95, ...) {
  .ai_abort(
    "The point fit has no attached confidence interval. Run `ai_coarsen()` or `ai_influence()` first."
  )
}
