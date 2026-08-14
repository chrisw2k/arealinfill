test_that("merge-influence covariance implements the stated L-squared formula", {
  data = ai_example_grid(6)
  data$z = 1
  fit = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)
  result = ai_influence(fit, separation = 1, max_sites = 8, B = 0)

  expected = crossprod(result$centered_influences) / result$L^2
  expect_s3_class(result, "ai_influence")
  expect_equal(vcov(result), expected, tolerance = 1e-12)
  expect_equal(ai_se(result), sqrt(diag(expected)), tolerance = 1e-12)
  expect_identical(names(coef(result)), "x")
  expect_identical(colnames(result$merged_estimates), "x")
  expect_identical(ai_tidy(result)$term, "x")
  expect_error(ai_test(result, contrast = c(z = 1)), "Unknown contrast")
  expect_error(confint(result, parm = "z"), "Unknown coefficient")
})

test_that("Rademacher inference is reproducible and returns valid probabilities", {
  data = ai_example_grid(6)
  fit = ai_fit(y ~ x, data, mass = "mass")
  first = ai_influence(fit, separation = 1, max_sites = 8, B = 199, seed = 22)
  second = ai_influence(fit, separation = 1, max_sites = 8, B = 199, seed = 22)

  expect_equal(first$simulation_statistics, second$simulation_statistics)
  test = ai_test(first, reference = "simulation")
  expect_true(test$p_value >= 0 && test$p_value <= 1)
  expect_true(all(is.finite(confint(first, reference = "simulation"))))
})

test_that("overlapping explicit sites are rejected", {
  data = ai_example_grid(5)
  fit = ai_fit(y ~ x, data, mass = "mass")
  sites = matrix(c(1, 2, 2, 3), ncol = 2, byrow = TRUE)
  expect_error(ai_influence(fit, sites = sites, separation = 1), "overlaps")
})

test_that("one multiplier draw is rejected", {
  data = ai_example_grid(5)
  fit = ai_fit(y ~ x, data, mass = "mass")
  expect_error(ai_influence(fit, B = 1), "zero or an integer of at least 2")
})
