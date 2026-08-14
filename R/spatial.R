#' Build polygon adjacency
#'
#' @param data An `sf` polygon or multipolygon object.
#' @param type Either `"rook"` for a shared boundary segment or `"queen"`
#'   for any boundary contact.
#' @param order Positive graph-neighborhood order.
#' @param snap Optional tolerance passed to [spdep::poly2nb()].
#' @return A list whose `i`th element contains the neighboring row indices.
#' @export
ai_adjacency <- function(data, type = c("rook", "queen"), order = 1L, snap = NULL) {
  .ai_check_sf(data)
  type = match.arg(type)
  if (!.ai_is_integerish(order) || order < 1L) {
    .ai_abort("`order` must be a positive integer.")
  }
  if (!is.null(snap) &&
      (!is.numeric(snap) || length(snap) != 1L || !is.finite(snap) || snap < 0)) {
    .ai_abort("`snap` must be `NULL` or one finite nonnegative number.")
  }
  base = spdep::poly2nb(
    data,
    queen = identical(type, "queen"),
    snap = snap,
    row.names = as.character(seq_len(nrow(data)))
  )
  base = lapply(base, function(x) as.integer(x[x > 0L]))
  if (order == 1L) return(base)
  lapply(seq_along(base), function(i) {
    setdiff(.ai_expand_nodes(base, i, as.integer(order)), i)
  })
}

.ai_shared_boundary_length <- function(data, i, j) {
  first = sf::st_boundary(sf::st_geometry(data)[i])
  second = sf::st_boundary(sf::st_geometry(data)[j])
  common = suppressWarnings(sf::st_intersection(first, second))
  if (!length(common) || all(sf::st_is_empty(common))) return(0)
  as.numeric(sum(sf::st_length(common)))
}

.ai_shared_boundary_edges <- function(data, nb) {
  edges = .ai_unique_edges(nb)
  if (!nrow(edges)) return(edges)
  keep = vapply(seq_len(nrow(edges)), function(e) {
    shared_length = .ai_shared_boundary_length(data, edges[e, 1L], edges[e, 2L])
    is.finite(shared_length) && shared_length > 0
  }, logical(1L))
  edges[keep, , drop = FALSE]
}

.ai_neighbor_weights <- function(data, nb, scheme, adjacency_type, order) {
  scheme = match.arg(scheme, c("equal", "shared_boundary"))
  if (scheme == "shared_boundary" &&
      (!identical(adjacency_type, "rook") || order != 1L)) {
    .ai_abort(
      "Shared-boundary weights require rook adjacency and `neighborhood_order = 1`."
    )
  }
  if (scheme == "equal") {
    return(lapply(nb, function(j) rep(1 / length(j), length(j))))
  }
  lapply(seq_along(nb), function(i) {
    length_i = vapply(nb[[i]], function(j) {
      .ai_shared_boundary_length(data, i, j)
    }, numeric(1L))
    if (any(!is.finite(length_i)) || sum(length_i) <= 0) {
      .ai_abort("Region %s has no positive-length shared boundary available for weighting.", i)
    }
    length_i / sum(length_i)
  })
}

#' Select separated boundary sites
#'
#' Selects a deterministic or randomized greedy set of rook-adjacent pairs.
#' The optional buffer prevents the data neighborhoods attached to different
#' selected edges from overlapping.
#'
#' @param object An `ai_fit` object or an `sf` polygon object.
#' @param separation Nonnegative number of comparison-graph steps included in
#'   each site's exclusion buffer. Candidate merge edges always use rook
#'   adjacency.
#' @param max_sites Maximum number of sites to return.
#' @param random Logical; randomize the greedy edge order.
#' @param seed Optional random seed.
#' @return An integer matrix with columns `i` and `j`.
#' @export
ai_boundary_sites <- function(object, separation = 1L, max_sites = Inf,
                              random = FALSE, seed = NULL) {
  is_fit = inherits(object, "ai_fit")
  data = if (is_fit) object$data else object
  .ai_check_sf(data)
  if (!.ai_is_integerish(separation) || separation < 0L) {
    .ai_abort("`separation` must be a nonnegative integer.")
  }
  valid_max = is.numeric(max_sites) && length(max_sites) == 1L &&
    ((is.infinite(max_sites) && max_sites > 0) ||
       (.ai_is_integerish(max_sites) && max_sites > 0))
  if (!valid_max) {
    .ai_abort("`max_sites` must be a positive integer or `Inf`.")
  }
  if (!.ai_is_flag(random)) {
    .ai_abort("`random` must be `TRUE` or `FALSE`.")
  }
  graph_snap = if (is_fit) object$snap else NULL
  merge_nb = ai_adjacency(data, type = "rook", order = 1L, snap = graph_snap)
  buffer_nb = ai_adjacency(
    data,
    type = if (is_fit) object$adjacency else "rook",
    order = 1L,
    snap = graph_snap
  )
  edges = .ai_shared_boundary_edges(data, merge_nb)
  if (!nrow(edges)) .ai_abort("No shared-boundary pairs are available.")
  order_edges = seq_len(nrow(edges))
  if (isTRUE(random)) {
    order_edges = .ai_with_seed(seed, sample(order_edges))
  }
  selected = integer()
  used = integer()
  for (edge_index in order_edges) {
    endpoints = edges[edge_index, ]
    support = .ai_expand_nodes(buffer_nb, endpoints, as.integer(separation))
    if (!length(intersect(support, used))) {
      selected = c(selected, edge_index)
      used = union(used, support)
      if (length(selected) >= max_sites) break
    }
  }
  result = edges[selected, , drop = FALSE]
  rownames(result) = paste0("site", seq_len(nrow(result)))
  result
}
