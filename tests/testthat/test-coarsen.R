test_that("coarsening is reproducible and uses the paper's scaling", {
  data = ai_example_grid(5)
  data$z = 1
  fit = ai_fit(y ~ x, data, mass = "mass", controls = ~ z)

  expect_warning(
    first <- ai_coarsen(fit, m = 12, B = 12, seed = 41),
    "Fewer than 199"
  )
  expect_warning(
    second <- ai_coarsen(fit, m = 12, B = 12, seed = 41),
    "Fewer than 199"
  )
  expect_equal(first$draws, second$draws)
  expect_identical(names(coef(first)), "x")
  expect_identical(colnames(first$draws), "x")
  expect_identical(first$fit$controls, "z")
  expect_equal(first$diagnostics$scale_ratio, sqrt(12 / 25), tolerance = 1e-12)
  expect_equal(
    unname(vcov(first)),
    (12 / 25) * stats::var(as.numeric(first$draws)),
    tolerance = 1e-10
  )
})

test_that("the coarsening result provides intervals and empirical p-values", {
  data = ai_example_grid(5)
  fit = ai_fit(y ~ x, data, mass = "mass")
  result = suppressWarnings(ai_coarsen(fit, m = 12, B = 30, seed = 7))
  test = ai_test(result, null = 0)

  expect_s3_class(result, "ai_coarsen")
  expect_true(is.finite(ai_se(result)))
  expect_true(test$p_value >= 0 && test$p_value <= 1)
  expect_true(test$confidence_interval[[1]] <= test$confidence_interval[[2]])
  expect_equal(ai_pvalue(result), test$p_value)
})

test_that("a local seed does not alter the caller's random stream", {
  data = ai_example_grid(5)
  fit = ai_fit(y ~ x, data, mass = "mass")
  set.seed(101)
  before = .Random.seed
  suppressWarnings(ai_coarsen(fit, m = 12, B = 4, seed = 9))
  expect_identical(.Random.seed, before)
})

test_that("coarsening intervals use empirical basic quantiles", {
  fake = structure(
    list(
      coefficients = c(x = 10),
      covariance = matrix(1, 1, 1, dimnames = list("x", "x")),
      simulation_statistics = matrix(c(-4, -1, 2, 7), ncol = 1,
                                     dimnames = list(NULL, "x")),
      rate_n = 2
    ),
    class = c("ai_coarsen", "ai_inference")
  )
  result = ai_test(fake, null = 5, level = 0.5, reference = "simulation")

  expect_equal(unname(result$confidence_interval), c(9, 12))
  expect_equal(result$p_value, 0.4)
})

test_that("invalid cross-resolution rates are rejected", {
  data = ai_example_grid(5)
  fit = ai_fit(y ~ x, data, mass = "mass")
  expect_error(
    ai_coarsen(fit, m = 12, B = 199, rate = function(k) 1, seed = 1),
    "r_m/r_n"
  )
})

test_that("merge membership is outcome blind", {
  data1 = ai_example_grid(5)
  data2 = data1
  data2$y = rev(data2$y) + 10
  fit1 = ai_fit(y ~ x, data1, mass = "mass")
  fit2 = ai_fit(y ~ x, data2, mass = "mass")
  first = suppressWarnings(ai_coarsen(
    fit1, m = 12, B = 4, seed = 18, keep_membership = TRUE
  ))
  second = suppressWarnings(ai_coarsen(
    fit2, m = 12, B = 4, seed = 18, keep_membership = TRUE
  ))

  expect_identical(first$membership, second$membership)
})
