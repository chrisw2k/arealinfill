.ai_merge_labels <- function(n, edges, m, mass, rule, balance) {
  labels = seq_len(n)
  while (length(unique(labels)) > m) {
    current_edges = cbind(labels[edges[, 1L]], labels[edges[, 2L]])
    current_edges = current_edges[current_edges[, 1L] != current_edges[, 2L], , drop = FALSE]
    if (!nrow(current_edges)) {
      .ai_abort("The adjacency graph cannot be coarsened to %s connected regions.", m)
    }
    current_edges = t(apply(current_edges, 1L, sort))
    current_edges = unique(current_edges)
    if (is.null(dim(current_edges))) current_edges = matrix(current_edges, nrow = 1L)
    current_labels = sort(unique(labels))
    current_mass = vapply(current_labels, function(k) sum(mass[labels == k]), numeric(1L))
    names(current_mass) = as.character(current_labels)

    if (rule == "uniform") {
      probability = rep(1, nrow(current_edges))
    } else {
      target = sum(mass) / (length(current_labels) - 1L)
      combined = current_mass[as.character(current_edges[, 1L])] +
        current_mass[as.character(current_edges[, 2L])]
      penalty = abs(combined - target) / target
      probability = exp(-balance * (penalty - min(penalty)))
    }
    probability = probability / sum(probability)
    selected = sample.int(nrow(current_edges), size = 1L, prob = probability)
    keep = current_edges[selected, 1L]
    remove = current_edges[selected, 2L]
    labels[labels == remove] = keep
  }
  match(labels, sort(unique(labels)))
}

.ai_aggregate_map <- function(object, labels) {
  data = object$data
  groups = split(seq_len(nrow(data)), labels)
  raw_mass = data[[object$mass_name]]
  attributes = data.frame(row.names = seq_along(groups))
  attributes[[object$mass_name]] = vapply(groups, function(index) {
    sum(raw_mass[index])
  }, numeric(1L))
  for (variable in c(object$outcome, object$regressors)) {
    values = data[[variable]]
    attributes[[variable]] = vapply(groups, function(index) {
      sum(raw_mass[index] * values[index]) / sum(raw_mass[index])
    }, numeric(1L))
  }
  geometry_list = lapply(groups, function(index) {
    unioned = sf::st_union(sf::st_geometry(data)[index])
    unioned[[1L]]
  })
  geometry = sf::st_sfc(geometry_list, crs = sf::st_crs(data))
  .ai_mark_validated_partition(sf::st_sf(attributes, geometry = geometry))
}

.ai_one_coarsened_fit <- function(object, labels) {
  aggregated = .ai_aggregate_map(object, labels)
  ai_fit(
    formula = object$formula,
    data = aggregated,
    mass = object$mass_name,
    controls = object$controls,
    adjacency = object$adjacency,
    neighborhood_order = object$neighborhood_order,
    neighbor_weights = object$neighbor_weights,
    snap = object$snap,
    rank_tol = object$rank_tol
  )
}

#' Geographic m-out-of-n coarsening bootstrap
#'
#' Repeatedly erases shared boundaries until `m` connected unions remain,
#' recomputes the full point estimator, and rescales the dispersion to the
#' original `n`-region rate. This is a coverage procedure only under the
#' projectivity, forgetting, common-rate, and outcome-blind merge assumptions
#' stated in the paper.
#'
#' @param object An `ai_fit` object.
#' @param m Number of connected regions in every coarsened map.
#' @param B Number of bootstrap draws.
#' @param rate Either `"sqrt"` or a function mapping a region count to the
#'   estimator's convergence rate.
#' @param merge_rule Uniform eligible-edge selection or a mass-balanced rule.
#' @param balance Nonnegative strength of the mass-balance preference.
#' @param seed Optional random seed.
#' @param level Default confidence level stored in the result.
#' @param keep_membership Logical; retain each draw's original-to-coarse labels.
#' @return An object of classes `ai_coarsen` and `ai_inference`.
#' @export
ai_coarsen <- function(object, m, B = 499L,
                       rate = "sqrt",
                       merge_rule = c("uniform", "mass_balanced"),
                       balance = 2,
                       seed = NULL,
                       level = 0.95,
                       keep_membership = FALSE) {
  if (!inherits(object, "ai_fit")) .ai_abort("`object` must be an `ai_fit` object.")
  if (!.ai_is_flag(keep_membership)) {
    .ai_abort("`keep_membership` must be `TRUE` or `FALSE`.")
  }
  n = nrow(object$data)
  if (!.ai_is_integerish(m) || m < 2L || m >= n) {
    .ai_abort("`m` must be an integer between 2 and n - 1.")
  }
  if (!.ai_is_integerish(B) || B < 2L) .ai_abort("`B` must be an integer of at least 2.")
  if (B < 199L) .ai_warn("Fewer than 199 bootstrap draws give imprecise tail probabilities.")
  if (!.ai_is_finite_number(level) || level <= 0 || level >= 1) {
    .ai_abort("`level` must lie strictly between zero and one.")
  }
  merge_rule = match.arg(merge_rule)
  if (!.ai_is_finite_number(balance) || balance < 0) {
    .ai_abort("`balance` must be finite and nonnegative.")
  }
  rate_function = .ai_rate_function(rate)
  rate_n = .ai_rate_value(rate_function, n, "n")
  rate_m = .ai_rate_value(rate_function, as.integer(m), "m")
  if (rate_m / rate_n >= 1) {
    .ai_abort(
      paste0(
        "The rate must satisfy r_m/r_n < 1 when m < n. ",
        "The theorem additionally requires this ratio to tend to zero asymptotically."
      )
    )
  }
  if (rate_m / rate_n > 0.75) {
    .ai_warn(
      paste0(
        "The selected rate ratio r_m/r_n is %.3f. The theorem requires an asymptotic ",
        "sequence for which this ratio tends to zero."
      ),
      rate_m / rate_n
    )
  }

  merge_nb = ai_adjacency(
    object$data,
    type = "rook",
    order = 1L,
    snap = object$snap
  )
  edges = .ai_shared_boundary_edges(object$data, merge_nb)
  actual_merge_nb = .ai_edges_to_neighbors(n, edges)
  components = .ai_components(actual_merge_nb)
  number_components = max(components)
  if (number_components != 1L) {
    .ai_abort(
      paste0(
        "The m-out-of-n coarsening procedure requires a connected rook-adjacency graph; ",
        "the observed map has %s components."
      ),
      number_components
    )
  }
  if (!nrow(edges)) {
    .ai_abort("No positive-length shared boundaries are available for coarsening.")
  }
  raw_mass = object$data[[object$mass_name]]
  p = length(object$coefficients)
  draws = matrix(NA_real_, nrow = as.integer(B), ncol = p)
  colnames(draws) = names(object$coefficients)
  memberships = if (isTRUE(keep_membership)) vector("list", B) else NULL

  .ai_with_seed(seed, {
    for (b in seq_len(B)) {
      labels = .ai_merge_labels(
        n = n,
        edges = edges,
        m = as.integer(m),
        mass = raw_mass,
        rule = merge_rule,
        balance = balance
      )
      coarsened_fit = tryCatch(
        .ai_one_coarsened_fit(object, labels),
        error = function(e) {
          .ai_abort(
            paste0(
              "Coarsening draw %s is not estimable: %s ",
              "The package does not discard invalid draws because that would change the declared merge law."
            ),
            b, conditionMessage(e)
          )
        }
      )
      draws[b, ] = stats::coef(coarsened_fit)
      if (isTRUE(keep_membership)) memberships[[b]] = labels
    }
  })

  statistics = rate_m * sweep(draws, 2L, object$coefficients, "-")
  covariance = (rate_m / rate_n)^2 * stats::cov(draws)
  if (p == 1L) {
    covariance = matrix(covariance, nrow = 1L, dimnames = list(
      names(object$coefficients), names(object$coefficients)
    ))
  }
  structure(
    list(
      call = match.call(),
      fit = object,
      coefficients = object$coefficients,
      covariance = covariance,
      draws = draws,
      simulation_statistics = statistics,
      membership = memberships,
      n = n,
      m = as.integer(m),
      B = as.integer(B),
      rate = rate,
      rate_n = rate_n,
      rate_m = rate_m,
      merge_rule = merge_rule,
      balance = balance,
      level = level,
      diagnostics = list(
        scale_ratio = rate_m / rate_n,
        m_over_n = m / n,
        rate_ratio_vanishing_verified = FALSE,
        projectivity_verified = FALSE,
        forgetting_verified = FALSE
      )
    ),
    class = c("ai_coarsen", "ai_inference")
  )
}

#' @export
print.ai_coarsen <- function(x, ...) {
  cat("Areal-infill m-out-of-n coarsening bootstrap\n")
  cat(sprintf(
    "Original regions: %s | Coarsened regions: %s | Draws: %s\n",
    x$n, x$m, x$B
  ))
  cat(sprintf("Merge rule: %s | Rate ratio r_m/r_n: %.4g\n\n", x$merge_rule,
              x$diagnostics$scale_ratio))
  print(ai_tidy(x, level = x$level))
  cat("\nCoverage requires the maintained projective and forgetting assumptions.\n")
  invisible(x)
}
