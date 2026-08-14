test_that("rook and queen adjacency have the expected grid degrees", {
  data = ai_example_grid(3)
  rook = ai_adjacency(data, "rook")
  queen = ai_adjacency(data, "queen")

  expect_equal(sort(lengths(rook)), sort(c(rep(2, 4), rep(3, 4), 4)))
  expect_equal(sort(lengths(queen)), sort(c(rep(3, 4), rep(5, 4), 8)))
})

test_that("boundary sites are adjacent and buffer-disjoint", {
  data = ai_example_grid(6)
  fit = ai_fit(y ~ x, data, mass = "mass")
  sites = ai_boundary_sites(fit, separation = 1)
  rook = ai_adjacency(data, "rook")

  expect_true(nrow(sites) >= 2)
  expect_true(all(vapply(seq_len(nrow(sites)), function(b) {
    sites[b, 2] %in% rook[[sites[b, 1]]]
  }, logical(1))))
  expect_equal(length(unique(as.vector(sites))), 2 * nrow(sites))
})

test_that("coarsening preserves masses and additive totals exactly", {
  data = ai_example_grid(3)
  data$mass = seq_len(nrow(data))
  fit = ai_fit(y ~ x, data, mass = "mass")
  labels = c(1, 1, 2, 3, 3, 2, 4, 4, 2)
  aggregated = arealinfill:::.ai_aggregate_map(fit, labels)

  expect_equal(sum(aggregated$mass), sum(data$mass), tolerance = 1e-12)
  expect_equal(sum(aggregated$mass * aggregated$x),
               sum(data$mass * data$x), tolerance = 1e-12)
  expect_equal(sum(aggregated$mass * aggregated$y),
               sum(data$mass * data$y), tolerance = 1e-12)
  expect_equal(nrow(aggregated), 4)
  expect_equal(
    aggregated$x[[1]],
    sum(data$mass[1:2] * data$x[1:2]) / sum(data$mass[1:2]),
    tolerance = 1e-12
  )
})

test_that("deterministic merge refits preserve nuisance controls", {
  varying = ai_example_grid(3)
  centers = sf::st_coordinates(sf::st_centroid(sf::st_geometry(varying)))
  varying$mass = seq_len(nrow(varying))
  varying$x = centers[, 1L] + 0.37 * centers[, 2L]
  varying$z = as.numeric(centers[, 1L] > 0.5)
  varying$y = 3 + 2 * varying$x + 5 * varying$z
  labels = c(1, 1, 2, 3, 3, 2, 4, 4, 2)
  varying_fit = ai_fit(
    y ~ x, varying, mass = "mass", controls = ~ z
  )
  varying_aggregate = arealinfill:::.ai_aggregate_map(varying_fit, labels)

  expect_equal(
    sum(varying_aggregate$mass * varying_aggregate$z),
    sum(varying$mass * varying$z),
    tolerance = 1e-12
  )

  data = ai_example_grid(3)
  data$z = 1
  fit = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)

  aggregated = arealinfill:::.ai_aggregate_map(fit, labels)
  coarsened = arealinfill:::.ai_one_coarsened_fit(fit, labels)
  merged = arealinfill:::.ai_one_merged_fit(fit, 1L, 2L)

  expect_equal(unname(aggregated$z), rep(1, 4), tolerance = 1e-12)
  expect_identical(coarsened$controls, "z")
  expect_identical(coarsened$regressors, c("x", "z"))
  expect_identical(merged$controls, "z")
  expect_identical(merged$regressors, c("x", "z"))
  expect_identical(names(coef(coarsened)), "x")
  expect_identical(names(coef(merged)), "x")
})

test_that("overlapping regional interiors are rejected", {
  data = ai_example_grid(3)
  geometry = sf::st_geometry(data)
  geometry[[2]] = geometry[[1]]
  data = sf::st_set_geometry(data, geometry)
  expect_error(ai_fit(y ~ x, data, mass = "mass"), "mutually disjoint")
})
