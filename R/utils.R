.ai_abort <- function(..., call. = FALSE) {
  stop(sprintf(...), call. = call.)
}

.ai_warn <- function(..., call. = FALSE) {
  warning(sprintf(...), call. = call.)
}

.ai_is_integerish <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
    x >= -.Machine$integer.max && x <= .Machine$integer.max && x == floor(x)
}

.ai_is_flag <- function(x) {
  is.logical(x) && length(x) == 1L && !is.na(x)
}

.ai_is_finite_number <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

.ai_mass_name <- function(mass, data) {
  if (inherits(mass, "formula")) {
    if (length(mass) != 2L || !is.name(mass[[2L]])) {
      .ai_abort("`mass` must be a one-sided formula such as `~ population`.")
    }
    name = as.character(mass[[2L]])
  } else if (is.character(mass) && length(mass) == 1L) {
    name = mass
  } else {
    .ai_abort("`mass` must be a column name or a one-sided formula.")
  }
  if (!name %in% names(data)) {
    .ai_abort("Mass column `%s` was not found in `data`.", name)
  }
  name
}

.ai_parse_formula <- function(formula, data) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    .ai_abort("`formula` must have the form `outcome ~ target`.")
  }
  if (!is.name(formula[[2L]])) {
    .ai_abort("The outcome in `formula` must be an untransformed column name.")
  }
  y_name = as.character(formula[[2L]])
  rhs_vars = all.vars(formula[[3L]])
  term_labels = attr(stats::terms(formula), "term.labels")
  if (length(rhs_vars) < 1L || length(term_labels) != length(rhs_vars) ||
      !setequal(rhs_vars, term_labels)) {
    .ai_abort(
      paste0(
        "The right-hand side must contain bare numeric columns joined by `+`. ",
        "Transformations, factors, and interactions cannot be aggregated exactly after merging."
      )
    )
  }
  if (!y_name %in% names(data)) {
    .ai_abort("Outcome column `%s` was not found in `data`.", y_name)
  }
  missing_x = setdiff(rhs_vars, names(data))
  if (length(missing_x)) {
    .ai_abort("Treatment column(s) not found: %s.", paste(missing_x, collapse = ", "))
  }
  list(y = y_name, x = rhs_vars)
}

.ai_parse_controls <- function(controls, data) {
  if (is.null(controls)) return(character())
  if (inherits(controls, "formula")) {
    if (length(controls) != 2L) {
      .ai_abort("`controls` must be a one-sided formula such as `~ elevation + latitude`.")
    }
    variables = all.vars(controls[[2L]])
    labels = attr(stats::terms(controls), "term.labels")
    if (!length(variables) || length(labels) != length(variables) ||
        !setequal(variables, labels)) {
      .ai_abort(
        paste0(
          "`controls` must contain bare numeric columns joined by `+`. ",
          "Transformations, factors, and interactions cannot be aggregated exactly after merging."
        )
      )
    }
  } else if (is.character(controls) && !length(controls)) {
    return(character())
  } else if (is.character(controls) && length(controls)) {
    variables = unique(controls)
  } else {
    .ai_abort(
      "`controls` must be `NULL`, a character vector, or a one-sided formula."
    )
  }
  missing_controls = setdiff(variables, names(data))
  if (length(missing_controls)) {
    .ai_abort(
      "Control column(s) not found: %s.",
      paste(missing_controls, collapse = ", ")
    )
  }
  variables
}

.ai_check_numeric_columns <- function(data, columns) {
  bad = columns[!vapply(data[columns], is.numeric, logical(1L))]
  if (length(bad)) {
    .ai_abort("These columns must be numeric: %s.", paste(bad, collapse = ", "))
  }
  invisible(TRUE)
}

.ai_check_complete <- function(data, columns) {
  values = sf::st_drop_geometry(data)[columns]
  complete = stats::complete.cases(values)
  if (!all(complete)) {
    .ai_abort(
      paste0(
        "The analysis columns contain missing values in region(s): %s. ",
        "The package does not silently drop regions because doing so changes the spatial target."
      ),
      paste(which(!complete), collapse = ", ")
    )
  }
  finite = vapply(values, function(x) all(is.finite(x)), logical(1L))
  if (any(!finite)) {
    .ai_abort(
      "These analysis columns contain nonfinite values: %s.",
      paste(columns[!finite], collapse = ", ")
    )
  }
  invisible(TRUE)
}

.ai_check_sf <- function(data) {
  if (!inherits(data, "sf")) {
    .ai_abort("`data` must be an `sf` object with one polygon row per observed region.")
  }
  if (nrow(data) < 2L) {
    .ai_abort("At least two spatial regions are required.")
  }
  if (any(sf::st_is_empty(data))) {
    .ai_abort("Empty geometries are not allowed.")
  }
  geometry_type = as.character(sf::st_geometry_type(data, by_geometry = TRUE))
  if (any(!geometry_type %in% c("POLYGON", "MULTIPOLYGON"))) {
    .ai_abort("Every geometry must be a POLYGON or MULTIPOLYGON.")
  }
  if (isTRUE(attr(data, "arealinfill_validated_partition", exact = TRUE))) {
    return(invisible(TRUE))
  }
  geometry = sf::st_geometry(data)
  multipart = vapply(geometry, function(g) {
    inherits(g, "MULTIPOLYGON") && length(g) > 1L
  }, logical(1L))
  if (any(multipart)) {
    .ai_warn(
      paste0(
        "Some rows contain multiple polygon pieces (%s). Verify that these rows satisfy ",
        "the paper's connected-region condition."
      ),
      paste(which(multipart), collapse = ", ")
    )
  }
  valid = sf::st_is_valid(data)
  if (any(is.na(valid)) || any(!valid)) {
    .ai_abort(
      "All geometries must be valid. Repair them first, for example with `sf::st_make_valid()`."
    )
  }
  interior_intersections = sf::st_relate(
    sf::st_geometry(data),
    pattern = "T********"
  )
  overlapping = vapply(seq_along(interior_intersections), function(i) {
    any(interior_intersections[[i]] != i)
  }, logical(1L))
  if (any(overlapping)) {
    .ai_abort(
      paste0(
        "Regional interiors must be mutually disjoint. Overlap was detected for region(s): %s. ",
        "Shared boundaries are allowed."
      ),
      paste(which(overlapping), collapse = ", ")
    )
  }
  invisible(TRUE)
}

.ai_mark_validated_partition <- function(data) {
  attr(data, "arealinfill_validated_partition") = TRUE
  data
}

.ai_normalize_mass <- function(mass) {
  if (!is.numeric(mass) || any(!is.finite(mass)) || any(mass <= 0)) {
    .ai_abort("Every regional mass must be finite and strictly positive.")
  }
  total = sum(mass)
  if (!is.finite(total) || total <= 0) {
    .ai_abort("The total mass must be finite and strictly positive.")
  }
  mass / total
}

.ai_unique_edges <- function(nb) {
  pieces = lapply(seq_along(nb), function(i) {
    j = nb[[i]]
    j = j[j > i]
    if (!length(j)) return(NULL)
    cbind(i, j)
  })
  pieces = Filter(Negate(is.null), pieces)
  if (!length(pieces)) return(matrix(integer(), ncol = 2L))
  edge = do.call(rbind, pieces)
  storage.mode(edge) = "integer"
  colnames(edge) = c("i", "j")
  edge
}

.ai_edges_to_neighbors <- function(n, edges) {
  nb = rep(list(integer()), n)
  if (!nrow(edges)) return(nb)
  for (e in seq_len(nrow(edges))) {
    i = edges[e, 1L]
    j = edges[e, 2L]
    nb[[i]] = c(nb[[i]], j)
    nb[[j]] = c(nb[[j]], i)
  }
  lapply(nb, function(x) sort(unique(as.integer(x))))
}

.ai_expand_nodes <- function(nb, nodes, radius) {
  nodes = unique(as.integer(nodes))
  if (radius <= 0L) return(nodes)
  seen = nodes
  frontier = nodes
  for (step in seq_len(radius)) {
    next_nodes = unique(unlist(nb[frontier], use.names = FALSE))
    next_nodes = setdiff(next_nodes, seen)
    if (!length(next_nodes)) break
    seen = c(seen, next_nodes)
    frontier = next_nodes
  }
  sort(unique(seen))
}

.ai_components <- function(nb) {
  n = length(nb)
  component = integer(n)
  current = 0L
  for (start in seq_len(n)) {
    if (component[[start]] != 0L) next
    current = current + 1L
    queue = start
    component[[start]] = current
    while (length(queue)) {
      node = queue[[1L]]
      queue = queue[-1L]
      unseen = nb[[node]][component[nb[[node]]] == 0L]
      if (length(unseen)) {
        component[unseen] = current
        queue = c(queue, unseen)
      }
    }
  }
  component
}

.ai_with_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  if (!.ai_is_integerish(seed) || seed < 0 || seed > .Machine$integer.max) {
    .ai_abort("`seed` must be a nonnegative integer or `NULL`.")
  }
  had_seed = exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed = get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(code)
}

.ai_next_seed <- function(seed) {
  if (is.null(seed)) return(NULL)
  if (seed == .Machine$integer.max) return(0L)
  as.integer(seed + 1L)
}

.ai_rate_function <- function(rate) {
  if (is.character(rate) && length(rate) == 1L && identical(rate, "sqrt")) {
    return(function(k) sqrt(k))
  }
  if (!is.function(rate)) {
    .ai_abort("`rate` must be `\"sqrt\"` or a function of the number of regions.")
  }
  rate
}

.ai_rate_value <- function(rate, k, label) {
  value = rate(k)
  if (!.ai_is_finite_number(value) || value <= 0) {
    .ai_abort("The rate function returned an invalid value at %s = %s.", label, k)
  }
  as.numeric(value)
}

.ai_quantile <- function(x, probability) {
  as.numeric(stats::quantile(x, probs = probability, names = FALSE, type = 1L))
}

.ai_empirical_p <- function(reference, observed, alternative) {
  B = length(reference)
  if (!B) return(NA_real_)
  lower = (1 + sum(reference <= observed)) / (B + 1)
  upper = (1 + sum(reference >= observed)) / (B + 1)
  if (alternative == "less") return(lower)
  if (alternative == "greater") return(upper)
  min(1, 2 * min(lower, upper))
}

.ai_contrast <- function(contrast, coefficient_names) {
  p = length(coefficient_names)
  if (is.null(contrast)) {
    if (p != 1L) {
      .ai_abort("Supply a numeric `contrast` when the model reports multiple effects.")
    }
    return(stats::setNames(1, coefficient_names))
  }
  if (!is.numeric(contrast)) .ai_abort("`contrast` must be numeric.")
  if (!is.null(names(contrast))) {
    unknown = setdiff(names(contrast), coefficient_names)
    if (length(unknown)) {
      .ai_abort("Unknown contrast name(s): %s.", paste(unknown, collapse = ", "))
    }
    out = stats::setNames(numeric(p), coefficient_names)
    out[names(contrast)] = contrast
    contrast = out
  } else if (length(contrast) == p) {
    names(contrast) = coefficient_names
  } else {
    .ai_abort("`contrast` must have length %s.", p)
  }
  if (any(!is.finite(contrast)) || all(contrast == 0)) {
    .ai_abort("`contrast` must be finite and not identically zero.")
  }
  contrast
}

.ai_reference_choice <- function(object, reference) {
  choices = c("auto", "normal", "simulation")
  reference = match.arg(reference, choices)
  if (reference == "auto") {
    if (inherits(object, "ai_coarsen")) return("simulation")
    if (!is.null(object$simulation_statistics)) return("simulation")
    return("normal")
  }
  if (reference == "simulation" && is.null(object$simulation_statistics)) {
    .ai_abort("No simulation reference draws are stored in this object.")
  }
  reference
}
