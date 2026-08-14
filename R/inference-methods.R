#' Test a prespecified average-effect contrast
#'
#' `ai_test()` reports a standard error, confidence interval, and p-value for a
#' scalar contrast of an `ai_coarsen` or `ai_influence` result. Coarsening and
#' multiplier p-values use equal-tail inversion of the stored simulation law;
#' this is a package convention consistent with the paper's intervals.
#'
#' @param object An `ai_coarsen` or `ai_influence` object.
#' @param contrast Numeric contrast. Named entries are matched to the reported
#'   effect names. Controls are not available for inference. Omit only for a
#'   scalar target.
#' @param null Null value for the contrast.
#' @param alternative `"two.sided"`, `"less"`, or `"greater"`.
#' @param level Confidence level.
#' @param reference `"auto"`, `"normal"`, or `"simulation"`.
#' @return An object of class `ai_test`.
#' @export
ai_test <- function(object, contrast = NULL, null = 0,
                    alternative = c("two.sided", "less", "greater"),
                    level = 0.95,
                    reference = c("auto", "normal", "simulation")) {
  if (!inherits(object, "ai_inference")) {
    .ai_abort("`object` must be returned by `ai_coarsen()` or `ai_influence()`.")
  }
  alternative = match.arg(alternative)
  reference = .ai_reference_choice(object, reference[[1L]])
  if (!.ai_is_finite_number(null)) .ai_abort("`null` must be finite.")
  if (!.ai_is_finite_number(level) || level <= 0 || level >= 1) {
    .ai_abort("`level` must lie strictly between zero and one.")
  }
  contrast = .ai_contrast(contrast, names(object$coefficients))
  estimate = sum(contrast * object$coefficients)
  variance = as.numeric(t(contrast) %*% object$covariance %*% contrast)
  standard_error = sqrt(max(variance, 0))
  if (!is.finite(standard_error) || standard_error <= 0) {
    .ai_abort("The requested contrast has zero or nonfinite estimated variance.")
  }
  alpha = 1 - level

  if (reference == "normal") {
    statistic = (estimate - null) / standard_error
    p_value = switch(
      alternative,
      less = stats::pnorm(statistic),
      greater = stats::pnorm(statistic, lower.tail = FALSE),
      two.sided = 2 * stats::pnorm(-abs(statistic))
    )
    critical = stats::qnorm(1 - alpha / 2)
    confidence = c(estimate - critical * standard_error,
                   estimate + critical * standard_error)
  } else {
    simulation = as.numeric(object$simulation_statistics %*% contrast)
    if (inherits(object, "ai_coarsen")) {
      observed = object$rate_n * (estimate - null)
      confidence = c(
        estimate - .ai_quantile(simulation, 1 - alpha / 2) / object$rate_n,
        estimate - .ai_quantile(simulation, alpha / 2) / object$rate_n
      )
      statistic = observed
    } else {
      observed = estimate - null
      confidence = c(
        estimate - .ai_quantile(simulation, 1 - alpha / 2),
        estimate - .ai_quantile(simulation, alpha / 2)
      )
      statistic = observed / standard_error
    }
    p_value = .ai_empirical_p(simulation, observed, alternative)
  }

  result = list(
    estimate = estimate,
    null = null,
    standard_error = standard_error,
    statistic = statistic,
    p_value = p_value,
    confidence_interval = stats::setNames(confidence, c("lower", "upper")),
    level = level,
    alternative = alternative,
    reference = reference,
    contrast = contrast,
    method = if (inherits(object, "ai_coarsen")) {
      "m-out-of-n geographic coarsening"
    } else {
      "one-boundary merge influence"
    }
  )
  class(result) = "ai_test"
  result
}

#' @export
print.ai_test <- function(x, ...) {
  cat(sprintf("%s test (%s reference)\n\n", x$method, x$reference))
  cat(sprintf("Estimate:       %.6g\n", x$estimate))
  cat(sprintf("Null value:     %.6g\n", x$null))
  cat(sprintf("Standard error: %.6g\n", x$standard_error))
  cat(sprintf("Statistic:      %.6g\n", x$statistic))
  cat(sprintf("p-value:        %.6g\n", x$p_value))
  cat(sprintf(
    "%.1f%% interval: [%.6g, %.6g]\n",
    100 * x$level, x$confidence_interval[[1L]], x$confidence_interval[[2L]]
  ))
  invisible(x)
}

#' Extract standard errors
#'
#' @param object An `ai_inference` object.
#' @param contrast Optional scalar contrast. If omitted, returns coordinate
#'   standard errors.
#' @export
ai_se <- function(object, contrast = NULL) {
  if (!inherits(object, "ai_inference")) {
    .ai_abort("`object` must be returned by `ai_coarsen()` or `ai_influence()`.")
  }
  if (is.null(contrast)) return(sqrt(diag(object$covariance)))
  contrast = .ai_contrast(contrast, names(object$coefficients))
  sqrt(as.numeric(t(contrast) %*% object$covariance %*% contrast))
}

#' Extract a p-value
#'
#' @inheritParams ai_test
#' @export
ai_pvalue <- function(object, contrast = NULL, null = 0,
                      alternative = c("two.sided", "less", "greater"),
                      reference = c("auto", "normal", "simulation")) {
  ai_test(
    object = object,
    contrast = contrast,
    null = null,
    alternative = match.arg(alternative),
    reference = reference[[1L]]
  )$p_value
}

#' Tidy an arealinfill result
#'
#' @param object An `ai_fit` or `ai_inference` object.
#' @param level Confidence level.
#' @param null Coordinate-wise null value.
#' @param reference Reference law used for inference.
#' @return A data frame containing reported target effects only.
#' @export
ai_tidy <- function(object, level = 0.95, null = 0,
                    reference = c("auto", "normal", "simulation")) {
  if (inherits(object, "ai_fit")) {
    return(data.frame(term = names(object$coefficients),
                      estimate = unname(object$coefficients),
                      row.names = NULL))
  }
  if (!inherits(object, "ai_inference")) .ai_abort("Unsupported object class.")
  coefficient_names = names(object$coefficients)
  rows = lapply(seq_along(coefficient_names), function(k) {
    contrast = numeric(length(coefficient_names))
    contrast[[k]] = 1
    coordinate_variance = object$covariance[k, k]
    if (!is.finite(coordinate_variance) || coordinate_variance <= 0) {
      return(data.frame(
        term = coefficient_names[[k]],
        estimate = object$coefficients[[k]],
        std.error = if (is.finite(coordinate_variance)) 0 else NA_real_,
        statistic = NA_real_,
        p.value = NA_real_,
        conf.low = NA_real_,
        conf.high = NA_real_,
        reference = .ai_reference_choice(object, reference[[1L]]),
        row.names = NULL
      ))
    }
    test = ai_test(
      object,
      contrast = contrast,
      null = null,
      level = level,
      reference = reference[[1L]]
    )
    data.frame(
      term = coefficient_names[[k]],
      estimate = test$estimate,
      std.error = test$standard_error,
      statistic = test$statistic,
      p.value = test$p_value,
      conf.low = test$confidence_interval[[1L]],
      conf.high = test$confidence_interval[[2L]],
      reference = test$reference,
      row.names = NULL
    )
  })
  do.call(rbind, rows)
}

#' @export
coef.ai_inference <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.ai_inference <- function(object, ...) {
  object$covariance
}

#' @export
confint.ai_inference <- function(object, parm, level = 0.95,
                                 reference = c("auto", "normal", "simulation"), ...) {
  coefficient_names = names(object$coefficients)
  if (missing(parm)) {
    selected = seq_along(coefficient_names)
  } else if (is.character(parm)) {
    unknown = setdiff(parm, coefficient_names)
    if (length(unknown)) .ai_abort("Unknown coefficient(s): %s.", paste(unknown, collapse = ", "))
    selected = match(parm, coefficient_names)
  } else {
    selected = as.integer(parm)
    if (any(is.na(selected)) || any(selected < 1L) || any(selected > length(coefficient_names))) {
      .ai_abort("`parm` contains invalid coefficient indices.")
    }
  }
  result = t(vapply(selected, function(k) {
    contrast = numeric(length(coefficient_names))
    contrast[[k]] = 1
    ai_test(object, contrast = contrast, level = level,
            reference = reference[[1L]])$confidence_interval
  }, numeric(2L)))
  rownames(result) = coefficient_names[selected]
  colnames(result) = c("lower", "upper")
  result
}

#' @export
summary.ai_inference <- function(object, level = object$level, null = 0,
                                 reference = c("auto", "normal", "simulation"), ...) {
  result = list(
    call = object$call,
    method = if (inherits(object, "ai_coarsen")) "coarsening" else "merge-influence",
    table = ai_tidy(object, level = level, null = null, reference = reference[[1L]]),
    diagnostics = object$diagnostics
  )
  class(result) = "summary_ai_inference"
  result
}

#' @export
print.summary_ai_inference <- function(x, ...) {
  cat(sprintf("Areal-infill %s inference\n\n", x$method))
  print(x$table, row.names = FALSE, digits = 5)
  cat(
    "\nUncertainty is over the maintained random-boundary law, conditional on the surfaces.\n"
  )
  invisible(x)
}
