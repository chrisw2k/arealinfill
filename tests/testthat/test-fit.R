test_that("the scalar local-difference estimator recovers a constant slope", {
  data = ai_example_grid(4)
  data$y = 5 + 3 * data$x
  fit = ai_fit(y ~ x, data, mass = ~ mass)

  expect_s3_class(fit, "ai_fit")
  expect_equal(unname(coef(fit)), 3, tolerance = 1e-9)
  expect_equal(as.numeric(fit$local_coefficients), rep(3, nrow(data)),
               tolerance = 1e-9)
  expect_equal(sum(fit$mass), 1, tolerance = 1e-12)
})

test_that("the vector estimator recovers constant local coefficients", {
  data = ai_example_grid(4, multiple = TRUE)
  data$y = 4 + 2 * data$x1 - data$x2
  fit = ai_fit(y ~ x1 + x2, data, mass = "mass")

  expect_equal(unname(coef(fit)), c(2, -1), tolerance = 1e-8)
  expect_true(all(fit$diagnostics$local_target_ranks == 2L))
})

test_that("constant unidentified controls do not block target estimation", {
  data = ai_example_grid(4)
  data$y = 5 + 3 * data$x
  data$z = 1

  uncontrolled = ai_fit(y ~ x, data, mass = "mass")
  controlled = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)

  expect_equal(coef(controlled), coef(uncontrolled), tolerance = 1e-12)
  expect_equal(
    controlled$local_coefficients,
    uncontrolled$local_coefficients,
    tolerance = 1e-12
  )
  expect_identical(names(coef(controlled)), "x")
  expect_identical(colnames(controlled$local_coefficients), "x")
  expect_identical(controlled$targets, "x")
  expect_identical(controlled$controls, "z")
  expect_identical(controlled$regressors, c("x", "z"))
  expect_true(all(controlled$diagnostics$local_control_ranks == 0L))
})

test_that("an unidentifiable regressor can be declared a nuisance control", {
  data = ai_example_grid(4, multiple = TRUE)
  data$x2 = 1
  data$y = 4 + 2 * data$x1 + 7 * data$x2

  expect_error(
    ai_fit(y ~ x1 + x2, data, mass = "mass"),
    "x2.*no usable local variation"
  )

  fit = ai_fit(y ~ x1, data, mass = "mass", controls = ~ x2)
  expect_equal(unname(coef(fit)), 2, tolerance = 1e-12)
  expect_identical(names(coef(fit)), "x1")
  expect_identical(fit$controls, "x2")
})

test_that("a binary control may be locally constant without losing the target", {
  data = ai_example_grid(6)
  centers = sf::st_coordinates(sf::st_centroid(sf::st_geometry(data)))
  data$x = centers[, 1L] + 0.37 * centers[, 2L]
  data$z = as.numeric(centers[, 1L] > 0.5)
  data$y = 3 + 2 * data$x + 5 * data$z
  neighbors = ai_adjacency(data, "rook")
  control_constant = vapply(seq_len(nrow(data)), function(i) {
    all(data$z[i] == data$z[neighbors[[i]]])
  }, logical(1L))

  expect_true(any(control_constant))
  expect_true(any(!control_constant))

  controlled = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)
  uncontrolled = ai_fit(y ~ x, data, mass = "mass")

  expect_equal(unname(coef(controlled)), 2, tolerance = 1e-10)
  expect_equal(
    as.numeric(controlled$local_coefficients),
    rep(2, nrow(data)),
    tolerance = 1e-10
  )
  expect_gt(abs(unname(coef(uncontrolled)) - 2), 0.1)
  expect_true(any(controlled$diagnostics$local_control_ranks == 0L))
  expect_true(any(controlled$diagnostics$local_control_ranks == 1L))
})

test_that("redundant nuisance controls are allowed and unit invariant", {
  data = ai_example_grid(6)
  centers = sf::st_coordinates(sf::st_centroid(sf::st_geometry(data)))
  data$x = centers[, 1L] + 0.37 * centers[, 2L]
  data$z = as.numeric(centers[, 1L] > 0.5)
  data$z2 = 2 * data$z
  data$zsmall = 1e-8 * data$z
  data$y = 3 + 2 * data$x + 5 * data$z

  one_control = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)
  redundant = ai_fit(y ~ x, data, mass = "mass", controls = ~ z + z2)
  rescaled = ai_fit(y ~ x, data, mass = "mass", controls = ~ zsmall)

  expect_equal(coef(redundant), coef(one_control), tolerance = 1e-10)
  expect_equal(
    redundant$local_coefficients,
    one_control$local_coefficients,
    tolerance = 1e-10
  )
  expect_equal(coef(rescaled), coef(one_control), tolerance = 1e-10)
  expect_equal(
    rescaled$local_coefficients,
    one_control$local_coefficients,
    tolerance = 1e-10
  )
  expect_true(all(redundant$diagnostics$local_control_ranks <= 1L))
})

test_that("a target collinear with a nuisance control is rejected", {
  data = ai_example_grid(4)
  data$z = data$x
  data$y = 2 * data$x

  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ z),
    "not locally separable from the controls"
  )
})

test_that("mass scale does not change the target", {
  data = ai_example_grid(4)
  fit1 = ai_fit(y ~ x, data, mass = "mass")
  data$population = 10000 * data$mass
  fit2 = ai_fit(y ~ x, data, mass = "population")

  expect_equal(coef(fit1), coef(fit2), tolerance = 1e-12)
})

test_that("invalid analysis tables fail rather than silently dropping cells", {
  data = ai_example_grid(3)
  data$y[1] = NA_real_
  expect_error(ai_fit(y ~ x, data, mass = "mass"), "missing values")

  data = ai_example_grid(3)
  data$x = 1
  expect_error(ai_fit(y ~ x, data, mass = "mass"), "no usable local variation")

  data = ai_example_grid(3)
  data$x[1] = Inf
  expect_error(ai_fit(y ~ x, data, mass = "mass"), "nonfinite")

  data = ai_example_grid(3, multiple = TRUE)
  data$x2 = 2 * data$x1
  expect_error(ai_fit(y ~ x1 + x2, data, mass = "mass"), "not locally separable")
})

test_that("point fits do not silently supply inference", {
  data = ai_example_grid(4)
  fit = ai_fit(y ~ x, data, mass = "mass")
  expect_error(vcov(fit), "ai_coarsen")
  expect_error(confint(fit), "ai_coarsen")
})

test_that("formula transformations are rejected because merges are not additive", {
  data = ai_example_grid(3)
  data$z = seq_len(nrow(data))
  data$label = letters[seq_len(nrow(data))]
  expect_error(ai_fit(y ~ log(x), data, mass = "mass"), "bare numeric columns")
  expect_error(ai_fit(y ~ x, data, mass = ~ log(mass)), "one-sided formula")
  expect_error(ai_fit(y ~ y, data, mass = "mass"), "outcome column")
  expect_error(ai_fit(y ~ x, data, mass = "x"), "mass column")
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ log(z)),
    "bare numeric columns"
  )
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ x),
    "both an effect of interest and a control"
  )
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ y),
    "outcome column"
  )
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ mass),
    "mass column"
  )
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ missing_control),
    "Control column.*not found"
  )
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ label),
    "must be numeric"
  )

  data$z[1] = NA_real_
  expect_error(
    ai_fit(y ~ x, data, mass = "mass", controls = ~ z),
    "missing values"
  )
})

test_that("an empty character control declaration behaves like no controls", {
  data = ai_example_grid(4)
  first = ai_fit(y ~ x, data, mass = "mass")
  second = ai_fit(y ~ x, data, mass = "mass", controls = character())

  expect_equal(coef(second), coef(first), tolerance = 1e-12)
  expect_length(second$controls, 0L)
})

test_that("rank tolerance is a proper relative tolerance", {
  data = ai_example_grid(4)
  expect_error(ai_fit(y ~ x, data, mass = "mass", rank_tol = 0),
               "strictly between zero and one")
  expect_error(ai_fit(y ~ x, data, mass = "mass", rank_tol = 1),
               "strictly between zero and one")
})

test_that("the scalar formula matches a direct calculation with unequal masses", {
  data = ai_example_grid(3)
  data$mass = seq_len(nrow(data))
  data$x = c(0.1, 0.8, 1.4, 0.3, 1.1, 2.0, 0.6, 1.5, 2.6)
  data$y = c(0.4, 1.0, 2.1, 0.2, 1.8, 3.3, 0.7, 2.8, 5.0)
  neighbors = ai_adjacency(data, "rook")
  local = vapply(seq_len(nrow(data)), function(i) {
    dx = data$x[i] - data$x[neighbors[[i]]]
    dy = data$y[i] - data$y[neighbors[[i]]]
    sum(dx * dy) / sum(dx^2)
  }, numeric(1L))
  expected = sum(data$mass * local) / sum(data$mass)

  fit = ai_fit(y ~ x, data, mass = "mass")
  expect_equal(unname(coef(fit)), expected, tolerance = 1e-12)
})
