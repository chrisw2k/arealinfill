.ai_validate_sites <- function(object, sites, separation) {
  n = nrow(object$data)
  if (is.data.frame(sites)) sites = as.matrix(sites)
  if (!is.matrix(sites) || ncol(sites) != 2L || !is.numeric(sites)) {
    .ai_abort("`sites` must be a two-column integer matrix or data frame of row indices.")
  }
  if (!nrow(sites)) .ai_abort("`sites` is empty.")
  if (any(!is.finite(sites)) || any(sites != as.integer(sites)) ||
      any(sites < 1L) || any(sites > n) || any(sites[, 1L] == sites[, 2L])) {
    .ai_abort("Every site must contain two distinct, valid integer row indices.")
  }
  sites = t(apply(sites, 1L, sort))
  if (is.null(dim(sites))) sites = matrix(sites, nrow = 1L)
  sites = unique(sites)
  colnames(sites) = c("i", "j")
  rook_nb = ai_adjacency(
    object$data, type = "rook", order = 1L, snap = object$snap
  )
  buffer_nb = ai_adjacency(
    object$data, type = object$adjacency, order = 1L, snap = object$snap
  )
  valid_edge = vapply(seq_len(nrow(sites)), function(b) {
    sites[b, 2L] %in% rook_nb[[sites[b, 1L]]] &&
      .ai_shared_boundary_length(object$data, sites[b, 1L], sites[b, 2L]) > 0
  }, logical(1L))
  if (any(!valid_edge)) {
    bad = which(!valid_edge)
    .ai_abort("Site(s) %s do not erase a shared boundary.", paste(bad, collapse = ", "))
  }
  supports = lapply(seq_len(nrow(sites)), function(b) {
    .ai_expand_nodes(buffer_nb, sites[b, ], separation)
  })
  if (length(supports) > 1L) {
    for (b in 2:length(supports)) {
      previous = unique(unlist(supports[seq_len(b - 1L)], use.names = FALSE))
      if (length(intersect(supports[[b]], previous))) {
        .ai_abort(
          paste0(
            "Site %s overlaps the affected neighborhood of an earlier site. ",
            "Use buffer-disjoint sites or a dependent-site variance method."
          ),
          b
        )
      }
    }
  }
  rownames(sites) = paste0("site", seq_len(nrow(sites)))
  sites
}

.ai_merge_pair_map <- function(object, i, j) {
  data = object$data
  keep = setdiff(seq_len(nrow(data)), c(i, j))
  raw_mass = data[[object$mass_name]]
  columns = c(object$mass_name, object$outcome, object$regressors)
  attributes = sf::st_drop_geometry(data)[keep, columns, drop = FALSE]
  merged = stats::setNames(as.list(numeric(length(columns))), columns)
  merged[[object$mass_name]] = raw_mass[i] + raw_mass[j]
  for (variable in c(object$outcome, object$regressors)) {
    merged[[variable]] = (
      raw_mass[i] * data[[variable]][i] + raw_mass[j] * data[[variable]][j]
    ) / merged[[object$mass_name]]
  }
  attributes = rbind(attributes, as.data.frame(merged, check.names = FALSE))
  geometry_list = lapply(keep, function(k) sf::st_geometry(data)[[k]])
  unioned = sf::st_union(sf::st_geometry(data)[c(i, j)])
  geometry_list[[length(geometry_list) + 1L]] = unioned[[1L]]
  geometry = sf::st_sfc(geometry_list, crs = sf::st_crs(data))
  .ai_mark_validated_partition(sf::st_sf(attributes, geometry = geometry))
}

.ai_one_merged_fit <- function(object, i, j) {
  merged_data = .ai_merge_pair_map(object, i, j)
  ai_fit(
    formula = object$formula,
    data = merged_data,
    mass = object$mass_name,
    controls = object$controls,
    adjacency = object$adjacency,
    neighborhood_order = object$neighborhood_order,
    neighbor_weights = object$neighbor_weights,
    snap = object$snap,
    rank_tol = object$rank_tol
  )
}

#' One-boundary merge-influence inference
#'
#' Uses the change in the complete point estimator after erasing one selected
#' shared boundary as an estimate of that boundary site's local influence.
#' Selected sites are buffer-disjoint in the package's independent-site
#' implementation.
#'
#' @param object An `ai_fit` object.
#' @param sites Optional two-column matrix of adjacent row indices. If omitted,
#'   a greedy buffer-disjoint set is selected.
#' @param separation Exclusion-buffer radius. By default this is one greater
#'   than the estimator's graph-neighborhood order.
#' @param max_sites Maximum number of automatically selected sites.
#' @param random_sites Randomize the greedy site order.
#' @param B Number of optional Rademacher multiplier draws; zero uses only the
#'   paper's normal approximation.
#' @param seed Optional random seed.
#' @param level Default confidence level stored in the result.
#' @return An object of classes `ai_influence` and `ai_inference`.
#' @export
ai_influence <- function(object, sites = NULL, separation = NULL,
                         max_sites = Inf, random_sites = FALSE,
                         B = 0L, seed = NULL, level = 0.95) {
  if (!inherits(object, "ai_fit")) .ai_abort("`object` must be an `ai_fit` object.")
  if (!.ai_is_flag(random_sites)) {
    .ai_abort("`random_sites` must be `TRUE` or `FALSE`.")
  }
  if (is.null(separation)) separation = object$neighborhood_order + 1L
  if (!.ai_is_integerish(separation) || separation < 0L) {
    .ai_abort("`separation` must be a nonnegative integer.")
  }
  if (separation < object$neighborhood_order) {
    .ai_abort(
      "`separation` must be at least the estimator's `neighborhood_order`."
    )
  }
  if (!.ai_is_integerish(B) || B < 0L) .ai_abort("`B` must be a nonnegative integer.")
  if (B == 1L) .ai_abort("`B` must be zero or an integer of at least 2.")
  if (B > 0L && B < 199L) .ai_warn("Fewer than 199 multiplier draws give imprecise tails.")
  if (!.ai_is_finite_number(level) || level <= 0 || level >= 1) {
    .ai_abort("`level` must lie strictly between zero and one.")
  }

  automatic_sites = is.null(sites)
  if (automatic_sites) {
    sites = ai_boundary_sites(
      object,
      separation = as.integer(separation),
      max_sites = max_sites,
      random = random_sites,
      seed = seed
    )
  }
  sites = .ai_validate_sites(object, sites, as.integer(separation))
  L = nrow(sites)
  if (L < 2L) {
    .ai_abort("At least two buffer-disjoint boundary sites are required.")
  }
  if (L / nrow(object$data) < 0.1) {
    .ai_warn(
      paste0(
        "Only %.1f%% as many boundary sites as regions were selected. ",
        "The sites may not span the leading map variation required by the theorem."
      ),
      100 * L / nrow(object$data)
    )
  }

  p = length(object$coefficients)
  merged_estimates = matrix(NA_real_, nrow = L, ncol = p)
  colnames(merged_estimates) = names(object$coefficients)
  for (b in seq_len(L)) {
    merged_fit = tryCatch(
      .ai_one_merged_fit(object, sites[b, 1L], sites[b, 2L]),
      error = function(e) {
        .ai_abort("Boundary site %s is not estimable after merging: %s", b,
                  conditionMessage(e))
      }
    )
    merged_estimates[b, ] = stats::coef(merged_fit)
  }
  influence = L * sweep(merged_estimates, 2L, object$coefficients,
                         FUN = function(merged, full) full - merged)
  centered = sweep(influence, 2L, colMeans(influence), "-")
  covariance = crossprod(centered) / L^2
  dimnames(covariance) = list(names(object$coefficients), names(object$coefficients))
  if (any(!is.finite(covariance)) || all(diag(covariance) <= 0)) {
    .ai_abort(
      paste0(
        "The selected merge effects have zero or nonfinite variance. ",
        "Merge-influence inference requires nondegenerate local boundary variation."
      )
    )
  }

  simulation_statistics = NULL
  if (B > 0L) {
    simulation_seed = if (automatic_sites && isTRUE(random_sites)) {
      .ai_next_seed(seed)
    } else {
      seed
    }
    simulation_statistics = .ai_with_seed(simulation_seed, {
      signs = matrix(sample(c(-1, 1), size = B * L, replace = TRUE), nrow = B)
      signs %*% centered / L
    })
    colnames(simulation_statistics) = names(object$coefficients)
  }

  structure(
    list(
      call = match.call(),
      fit = object,
      coefficients = object$coefficients,
      covariance = covariance,
      sites = sites,
      L = L,
      merged_estimates = merged_estimates,
      influences = influence,
      centered_influences = centered,
      simulation_statistics = simulation_statistics,
      B = as.integer(B),
      level = level,
      separation = as.integer(separation),
      diagnostics = list(
        L_over_n = L / nrow(object$data),
        buffer_disjoint = TRUE,
        merge_recovery_verified = FALSE,
        spanning_verified = FALSE,
        conditional_independence_verified = FALSE
      )
    ),
    class = c("ai_influence", "ai_inference")
  )
}

#' @export
print.ai_influence <- function(x, ...) {
  cat("Areal-infill one-boundary merge-influence inference\n")
  cat(sprintf(
    "Regions: %s | Boundary sites: %s | L/n: %.3f\n",
    nrow(x$fit$data), x$L, x$diagnostics$L_over_n
  ))
  cat(sprintf("Exclusion-buffer radius: %s", x$separation))
  if (x$B > 0L) cat(sprintf(" | Multiplier draws: %s", x$B))
  cat("\n\n")
  print(ai_tidy(x, level = x$level))
  cat("\nCoverage requires spanning, merge-recovery, and local-independence assumptions.\n")
  invisible(x)
}
