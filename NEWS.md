# arealinfill 0.2.0

- Adds a `controls` argument to `ai_fit()`. The main formula now lists effects
  to estimate and report, while nuisance controls are partialled out locally.
- Allows controls to be constant, duplicated, or otherwise rank deficient.
  Reported effects must remain locally separable after controls are partialled
  out.
- Carries the same target/control declaration through every coarsening and
  one-boundary merge refit. Coefficients, confidence intervals, and p-values
  contain reported effects only.

# arealinfill 0.1.0

- Implements the scalar and multiple-treatment local-difference estimator.
- Adds an `m`-out-of-`n` geographic coarsening bootstrap.
- Adds one-boundary merge-influence standard errors and Rademacher inference.
- Accepts polygon and multipolygon data stored as `sf` objects.
