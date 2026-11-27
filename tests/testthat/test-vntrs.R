quadratic_function <- function(Q, b = NULL, c = 0) {
  if (is.null(b)) {
    b <- rep(0, nrow(Q))
  }
  function(x) {
    x <- as.numeric(x)
    value <- 0.5 * sum(x * (Q %*% x)) + sum(b * x) + c
    gradient <- Q %*% x + b
    list(
      value = as.numeric(value), gradient = as.numeric(gradient), hessian = Q
    )
  }
}

ill_conditioned_function <- function(scale = 1) {
  function(x) {
    value <- sum(x)
    gradient <- rep(scale, length(x))
    hessian <- matrix(0, nrow = length(x), ncol = length(x))
    list(value = value, gradient = gradient, hessian = hessian)
  }
}

flat_function <- function() {
  function(x) {
    list(value = 0, gradient = rep(0, length(x)), hessian = diag(length(x)))
  }
}

sleepy <- function(x) {
  Sys.sleep(0.01)
  quadratic_function(matrix(2))(x)
}

two_optima <- function(x) {
  stopifnot(is.numeric(x), length(x) == 1)
  if (x <= 1) {
    value <- x^2
    gradient <- 2 * x
  } else {
    value <- 1 + (x - 2)^2
    gradient <- 2 * (x - 2)
  }
  list(
    value = value,
    gradient = gradient,
    hessian = matrix(2, nrow = 1, ncol = 1)
  )
}

call_trust_region <- function(
    objfun, parinit, rinit = 1, rmax = 10, iterlim = 100,
    minimize = TRUE, tol = 1e-6, relative_scale = TRUE, eta = 0.1,
    lower = rep(-Inf, length(parinit)), upper = rep(Inf, length(parinit))
) {
  vntrs:::trust_region_cpp(
    objfun = objfun,
    parinit = as.numeric(parinit),
    rinit = rinit,
    rmax = rmax,
    iterlim = as.integer(iterlim),
    minimize = minimize,
    tol = tol,
    relative_scale = relative_scale,
    eta = eta,
    lower = as.numeric(lower),
    upper = as.numeric(upper)
  )
}

call_vntrs_cpp <- function(
    f,
    npar = 1,
    minimize = TRUE,
    init_runs = 1,
    init_min = -1,
    init_max = 1,
    init_iterlim = 5,
    neighborhoods = 1,
    neighbors = 1,
    beta = 0.05,
    iterlim = 5,
    tolerance = 1e-6,
    known_optimum_radius = 0.1,
    inferior_tolerance = 1e-6,
    interruption_gradient_tolerance = 1e-3,
    relative_scale = TRUE,
    has_time_limit = FALSE,
    time_limit = 0,
    has_evaluation_limit = FALSE,
    evaluation_limit = 0,
    lower = rep(-Inf, npar),
    upper = rep(Inf, npar),
    quiet = TRUE,
    collect_all_optima = FALSE,
    gradient_tolerance = 1e-6
) {
  vntrs:::vntrs_cpp(
    f = f,
    npar = as.integer(npar),
    minimize = minimize,
    init_runs = as.integer(init_runs),
    init_min = init_min,
    init_max = init_max,
    init_iterlim = as.integer(init_iterlim),
    neighborhoods = as.integer(neighborhoods),
    neighbors = as.integer(neighbors),
    beta = beta,
    iterlim = as.integer(iterlim),
    tolerance = tolerance,
    known_optimum_radius = known_optimum_radius,
    inferior_tolerance = inferior_tolerance,
    interruption_gradient_tolerance = interruption_gradient_tolerance,
    relative_scale = relative_scale,
    has_time_limit = has_time_limit,
    time_limit = time_limit,
    has_evaluation_limit = has_evaluation_limit,
    evaluation_limit = as.integer(evaluation_limit),
    lower = as.numeric(lower),
    upper = as.numeric(upper),
    quiet = quiet,
    collect_all_optima = collect_all_optima,
    gradient_tolerance = gradient_tolerance
  )
}

valid_vntrs_args <- function() {
  list(
    f = quadratic_function(matrix(2)),
    npar = 1,
    init_runs = 1,
    init_min = 0,
    init_max = 0,
    init_iterlim = 1,
    neighborhoods = 1,
    neighbors = 1,
    beta = 0,
    iterlim = 1,
    identical_tolerance = 1e-6,
    scale = "relative",
    known_optimum_radius = 0.1,
    inferior_tolerance = 1e-6,
    interruption_gradient_tolerance = 1e-3,
    quiet = TRUE
  )
}

expect_vntrs_error <- function(...) {
  expect_error(do.call(vntrs, utils::modifyList(valid_vntrs_args(), list(...))))
}

himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2

distance_to_himmelblau_minima <- function(points) {
  minima <- rbind(
    c(3, 2),
    c(-2.805118, 3.131312),
    c(-3.779310, -3.283186),
    c(3.584428, -1.848126)
  )
  apply(points, 1, function(point) {
    min(sqrt(colSums((t(minima) - point)^2)))
  })
}

collect_warnings <- function(expression) {
  warnings <- character()
  value <- withCallingHandlers(
    expression,
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = warnings)
}

test_that("identical_tolerance defaults are comparable across scales", {
  default <- formals(vntrs)$identical_tolerance
  expect_equal(eval(default, envir = list(scale = "relative")), 1e-3)
  expect_equal(eval(default, envir = list(scale = "absolute")), 1e-3)
})

test_that("vntrs respects parameter bounds", {
  set.seed(1)
  res <- vntrs(
    f = quadratic_function(diag(2)),
    npar = 2,
    init_runs = 2,
    neighborhoods = 1,
    neighbors = 2,
    iterlim = 5,
    lower = c(-0.5, -0.5),
    upper = c(0.5, 0.5),
    quiet = TRUE
  )
  expect_s3_class(res, "data.frame")
  expect_true(all(res$p1 >= -0.5 - 1e-8 & res$p1 <= 0.5 + 1e-8))
  expect_true(all(res$p2 >= -0.5 - 1e-8 & res$p2 <= 0.5 + 1e-8))
})

test_that("vntrs marks global optimum", {
  set.seed(3)
  res <- vntrs(
    f = quadratic_function(diag(2)),
    npar = 2,
    init_runs = 1,
    neighborhoods = 1,
    neighbors = 1,
    iterlim = 5,
    quiet = TRUE
  )
  expect_s3_class(res, "data.frame")
  best_idx <- which.min(res$value)
  expect_true(res$global[best_idx])
})

test_that("documented examples return the expected optima", {
  set.seed(1)
  rosenbrock <- function(x) 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
  rosenbrock_result <- vntrs(f = rosenbrock, npar = 2)

  expect_equal(nrow(rosenbrock_result), 1L)
  expect_equal(sum(rosenbrock_result$global), 1L)

  set.seed(1)
  camel <- function(x) {
    (4 - 2.1 * x[1]^2 + x[1]^4 / 3) * x[1]^2 +
      x[1] * x[2] + (-4 + 4 * x[2]^2) * x[2]^2
  }
  camel_result <- vntrs(
    f = camel,
    npar = 2,
    lower = c(-3, -2),
    upper = c(3, 2),
    collect_all = TRUE,
    neighborhoods = 10
  )

  expect_equal(nrow(camel_result), 6L)
  expect_equal(sum(camel_result$global), 2L)
  expect_equal(sum(!camel_result$global), 4L)
})

test_that("vntrs finds minima and maxima", {
  set.seed(1)
  res_min <- vntrs(
    f = quadratic_function(diag(2) * 2),
    npar = 2,
    init_runs = 1,
    init_min = -1,
    init_max = 1,
    neighborhoods = 1,
    neighbors = 1,
    iterlim = 10,
    identical_tolerance = 1e-6,
    quiet = TRUE
  )
  expect_s3_class(res_min, "data.frame")
  expect_equal(colnames(res_min), c("p1", "p2", "value", "global"))
  expect_true(res_min$global[1])
  res_max <- vntrs(
    f = quadratic_function(diag(2) * -2),
    npar = 2,
    init_runs = 1,
    init_min = -1,
    init_max = 1,
    neighborhoods = 1,
    neighbors = 1,
    iterlim = 10,
    identical_tolerance = 1e-6,
    minimize = FALSE,
    quiet = TRUE
  )
  expect_s3_class(res_max, "data.frame")
  expect_equal(colnames(res_max), c("p1", "p2", "value", "global"))
  expect_true(res_max$global[1])
})

test_that("vntrs handles missing optima and time limits", {
  set.seed(1)
  expect_warning(
    result <- vntrs(
      f = ill_conditioned_function(),
      npar = 1,
      init_runs = 1,
      neighborhoods = 1,
      neighbors = 1,
      iterlim = 2,
      quiet = TRUE
    ),
    "No optima found"
  )
  expect_null(result)
  expect_warning(
    vntrs(
      f = sleepy,
      npar = 1,
      init_runs = 1,
      neighborhoods = 1,
      neighbors = 1,
      iterlim = 5,
      time_limit = 0.001,
      quiet = TRUE
    ),
    "time_limit"
  )
})

test_that("evaluation_limit counts and limits calls to f", {
  evaluations <- 0L
  counted_quadratic <- function(x) {
    evaluations <<- evaluations + 1L
    list(value = x[1]^2, gradient = 2 * x[1], hessian = matrix(2))
  }
  expect_warning(
    result <- vntrs(
      f = counted_quadratic,
      npar = 1,
      init_runs = 1,
      init_iterlim = 100,
      neighborhoods = 1,
      neighbors = 1,
      iterlim = 100,
      evaluation_limit = 5,
      quiet = TRUE
    ),
    "evaluation_limit"
  )
  expect_equal(evaluations, 5L)
  expect_s3_class(result, "data.frame")
  expect_equal(result$value[1], 0, tolerance = 1e-12)

  evaluations <- 0L
  counted_value <- function(x) {
    evaluations <<- evaluations + 1L
    x[1]^2
  }
  warnings <- character()
  result <- withCallingHandlers(
    vntrs(
      f = counted_value,
      npar = 1,
      init_runs = 1,
      init_iterlim = 100,
      neighborhoods = 1,
      neighbors = 1,
      iterlim = 100,
      evaluation_limit = 5,
      quiet = TRUE
    ),
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("evaluation_limit", warnings, fixed = TRUE)))
  expect_true(any(grepl("No optima found", warnings, fixed = TRUE)))
  expect_equal(evaluations, 5L)
  expect_null(result)
})

test_that("vntrs can retain all local optima", {
  set.seed(1)
  base_args <- list(
    f = two_optima,
    npar = 1,
    init_runs = 1,
    init_min = 0,
    init_max = 0,
    neighborhoods = 6,
    neighbors = 4,
    beta = 0.1,
    iterlim = 4,
    identical_tolerance = 1e-6,
    inferior_tolerance = 1e-6,
    quiet = TRUE
  )
  full_res <- do.call(vntrs, c(base_args, list(collect_all = TRUE)))
  expect_s3_class(full_res, "data.frame")
  expect_equal(nrow(full_res), 2L)
  expect_setequal(round(full_res$value, 8), c(0, 1))
  expect_true(any(full_res$global))
})

test_that("trust_region converges for convex quadratic", {
  f <- quadratic_function(diag(2) * 2)
  res <- call_trust_region(
    objfun = f, parinit = c(5, -3), rinit = 1, rmax = 5, iterlim = 100,
    minimize = TRUE
  )
  expect_true(res$converged)
  expect_true(norm(matrix(res$argument), "F") < 1e-3)
})

test_that("trust_region expands and shrinks radius appropriately", {
  f <- quadratic_function(diag(2) * 2)
  res <- call_trust_region(
    objfun = f, parinit = c(5, 5), rinit = 0.05, rmax = 1, iterlim = 50
  )
  expect_true(res$converged)

  misleading <- local({
    count <- 0
    base <- quadratic_function(diag(2) * 2)
    function(x) {
      count <<- count + 1
      out <- base(x)
      if (count == 2) {
        out$value <- out$value + 10
      }
      out
    }
  })
  res_misleading <- call_trust_region(
    objfun = misleading, parinit = c(1, 1), rinit = 0.1, rmax = 1, iterlim = 5
  )
  expect_false(res_misleading$converged)
})

test_that("trust_region validates parinit", {
  expect_error(
    call_trust_region(
      objfun = quadratic_function(matrix(2)), parinit = numeric(0)
    ),
    "parinit"
  )
})

test_that("trust_region respects bound constraints", {
  f <- quadratic_function(diag(2) * 2)
  lower <- c(1, -Inf)
  upper <- c(2, -0.5)
  res <- call_trust_region(
    objfun = f,
    parinit = c(10, 10),
    lower = lower,
    upper = upper,
    iterlim = 50
  )
  expect_true(res$converged)
  expect_equal(res$argument[1], lower[1], tolerance = 1e-8)
  expect_equal(res$argument[2], upper[2], tolerance = 1e-8)
})


test_that("vntrs validates public arguments", {
  expect_vntrs_error(f = 1)
  expect_vntrs_error(npar = 0)
  expect_vntrs_error(minimize = NA)
  expect_vntrs_error(init_runs = 0)
  expect_vntrs_error(init_min = "low")
  expect_vntrs_error(init_max = -1)
  expect_vntrs_error(init_iterlim = 0)
  expect_vntrs_error(neighborhoods = 0)
  expect_vntrs_error(neighbors = 0)
  expect_vntrs_error(beta = -1)
  expect_vntrs_error(iterlim = 0)
  expect_vntrs_error(identical_tolerance = -1)
  expect_vntrs_error(known_optimum_radius = -1)
  expect_vntrs_error(inferior_tolerance = -1)
  expect_vntrs_error(interruption_gradient_tolerance = -1)
  expect_vntrs_error(gradient_tolerance = 0)
  expect_vntrs_error(time_limit = -1)
  expect_vntrs_error(time_limit = 0)
  expect_vntrs_error(evaluation_limit = -1)
  expect_vntrs_error(evaluation_limit = 0)
  expect_vntrs_error(evaluation_limit = 1.5)
  expect_vntrs_error(evaluation_limit = .Machine$integer.max + 1)
  expect_vntrs_error(lower = c(0, 0))
  expect_vntrs_error(lower = NA_real_)
  expect_vntrs_error(upper = c(0, 0))
  expect_vntrs_error(upper = NA_real_)
  expect_vntrs_error(lower = 1, upper = 0)
  expect_vntrs_error(collect_all = NA)
  expect_vntrs_error(quiet = NA)
})

test_that("objective return values are validated", {
  expect_vntrs_error(f = function(x) NULL)
  expect_vntrs_error(f = function(x) list(gradient = 0, hessian = matrix(1)))
  expect_vntrs_error(f = function(x) c(1, 2))
  expect_vntrs_error(f = function(x) Inf)
  expect_vntrs_error(
    f = function(x) list(value = 1, gradient = "bad", hessian = matrix(1))
  )
  expect_vntrs_error(
    f = function(x) {
      list(value = 1, gradient = numeric(), hessian = matrix(1))
    }
  )
  expect_vntrs_error(
    f = function(x) {
      list(value = 1, gradient = NA_real_, hessian = matrix(1))
    }
  )
  expect_vntrs_error(
    f = function(x) list(value = 1, gradient = 0, hessian = 1)
  )
  expect_vntrs_error(
    f = function(x) {
      list(value = 1, gradient = 0, hessian = matrix(1, 2, 2))
    }
  )
  expect_vntrs_error(
    f = function(x) {
      list(value = 1, gradient = 0, hessian = matrix(NA_real_))
    }
  )
})

test_that("objectives may omit derivatives", {
  numeric_only <- function(x) sum(x^2)
  value_only <- function(x) list(value = sum(x^2))
  gradient_only <- function(x) list(value = sum(x^2), gradient = 2 * x)
  hessian_only <- function(x) {
    list(value = sum(x^2), hessian = matrix(2, nrow = 1, ncol = 1))
  }

  objectives <- list(
    numeric_only,
    value_only,
    gradient_only,
    hessian_only
  )
  for (objective in objectives) {
    res <- call_trust_region(
      objfun = objective,
      parinit = 1,
      rinit = 1,
      rmax = 2,
      iterlim = 50
    )
    expect_true(res$converged)
    expect_equal(res$value, 0, tolerance = 1e-5)
  }
})

test_that("generated Rcpp wrappers call compiled routines", {
  set.seed(11)
  res <- call_vntrs_cpp(
    f = quadratic_function(matrix(2)),
    npar = 1,
    init_min = 0,
    init_max = 0,
    iterlim = 10
  )
  expect_s3_class(res, "data.frame")
  expect_equal(colnames(res), c("p1", "value", "global"))
  expect_true(res$global[1])
})

test_that("trust_region validates bounds and supports maximization", {
  f <- quadratic_function(matrix(2))
  expect_error(call_trust_region(f, parinit = 1, lower = c(0, 0)))
  expect_error(call_trust_region(f, parinit = 1, lower = 1, upper = 0))

  concave <- quadratic_function(matrix(-2))
  res <- call_trust_region(
    objfun = concave,
    parinit = 1,
    minimize = FALSE
  )
  expect_true(res$converged)
  expect_equal(res$value, 0, tolerance = 1e-5)
})

test_that("finite differences handle non-finite starting scales", {
  constant <- function(x) 0
  res <- call_trust_region(
    objfun = constant,
    parinit = Inf,
    iterlim = 1
  )
  expect_true(res$converged)
  expect_equal(res$value, 0)
})

test_that("vntrs returns the optima as documented", {
  set.seed(1)
  res <- vntrs(
    f = himmelblau,
    npar = 2,
    lower = c(-5, -5),
    upper = c(5, 5),
    collect_all = TRUE
  )
  expect_s3_class(res, "data.frame")
  expect_identical(colnames(res), c("p1", "p2", "value", "global"))
  expect_true(is.numeric(res$p1) && is.numeric(res$p2))
  expect_true(is.numeric(res$value))
  expect_true(is.logical(res$global))
  expect_identical(rownames(res), as.character(seq_len(nrow(res))))
  expect_gte(nrow(res), 2)
  expect_true(all(distance_to_himmelblau_minima(res[, 1:2]) < 1e-4))
  expect_equal(res$value, rep(0, nrow(res)), tolerance = 1e-8)
  expect_false(is.unsorted(res$value))
  expect_equal(
    res$value, apply(res[, 1:2], 1, himmelblau),
    ignore_attr = TRUE, tolerance = 1e-12
  )
  expect_true(all(res$global))
  expect_gt(min(stats::dist(res[, 1:2])), 1)
})

test_that("vntrs is reproducible with a seed", {
  set.seed(1)
  res_1 <- vntrs(f = himmelblau, npar = 2, collect_all = TRUE)
  set.seed(1)
  res_2 <- vntrs(f = himmelblau, npar = 2, collect_all = TRUE)
  expect_identical(res_1, res_2)
})

test_that("vntrs maximizes a standard function", {
  set.seed(1)
  res <- vntrs(
    f = function(x) -himmelblau(x),
    npar = 2,
    minimize = FALSE,
    lower = c(-5, -5),
    upper = c(5, 5),
    collect_all = TRUE
  )
  expect_s3_class(res, "data.frame")
  expect_true(all(distance_to_himmelblau_minima(res[, 1:2]) < 1e-4))
  expect_equal(res$value, rep(0, nrow(res)), tolerance = 1e-8)
  expect_true(all(res$value <= 0))
  expect_false(is.unsorted(rev(res$value)))
  expect_true(res$global[1])
})

test_that("vntrs finds optima on the bounds", {
  gradient <- function(x) {
    c(
      4 * x[1] * (x[1]^2 + x[2] - 11) + 2 * (x[1] + x[2]^2 - 7),
      2 * (x[1]^2 + x[2] - 11) + 4 * x[2] * (x[1] + x[2]^2 - 7)
    )
  }
  lower <- c(-5, -5)
  upper <- c(0, 0)
  set.seed(1)
  res <- vntrs(
    f = himmelblau,
    npar = 2,
    lower = lower,
    upper = upper,
    collect_all = TRUE,
    neighborhoods = 10
  )
  expect_s3_class(res, "data.frame")
  expect_true(all(res$p1 >= lower[1] & res$p1 <= upper[1]))
  expect_true(all(res$p2 >= lower[2] & res$p2 <= upper[2]))
  expect_equal(
    c(res$p1[1], res$p2[1]), c(-3.779310, -3.283186),
    tolerance = 1e-5
  )
  expect_equal(res$value[1], 0, tolerance = 1e-8)
  expect_identical(res$global, c(TRUE, rep(FALSE, nrow(res) - 1)))
  for (row in seq_len(nrow(res))) {
    x <- c(res$p1[row], res$p2[row])
    blocked <- (x == upper & gradient(x) < 0) | (x == lower & gradient(x) > 0)
    expect_true(all(abs(gradient(x)[!blocked]) < 1e-3))
  }
  res_corner <- call_trust_region(
    objfun = himmelblau,
    parinit = c(0, 0),
    lower = lower,
    upper = upper
  )
  expect_true(res_corner$converged)
  expect_identical(as.numeric(res_corner$argument), c(0, 0))
  expect_identical(res_corner$value, 170)
  expect_identical(res_corner$iterations, 0L)
})

test_that("vntrs rejects bounds without feasible values", {
  expect_error(
    vntrs(f = himmelblau, npar = 2, lower = c(Inf, 0)),
    "Please ensure 'lower' < Inf and 'upper' > -Inf.",
    fixed = TRUE
  )
  expect_error(
    vntrs(f = himmelblau, npar = 2, upper = c(0, -Inf)),
    "Please ensure 'lower' < Inf and 'upper' > -Inf.",
    fixed = TRUE
  )
  expect_error(
    vntrs(f = himmelblau, npar = 2, lower = c(1, 0), upper = c(0, 1)),
    "Please ensure 'lower' <= 'upper'.",
    fixed = TRUE
  )
  set.seed(1)
  res <- vntrs(f = himmelblau, npar = 2, lower = c(3, -5), upper = c(3, 5))
  expect_identical(res$p1[1], 3)
  expect_equal(res$p2[1], 2, tolerance = 1e-5)
})

test_that("vntrs handles non-finite objective values", {
  himmelblau_na <- function(x) if (x[1] > 2) NA_real_ else himmelblau(x)
  set.seed(1)
  out <- collect_warnings(
    vntrs(f = himmelblau_na, npar = 2, collect_all = TRUE)
  )
  expect_true(any(grepl("non-finite", out$warnings, fixed = TRUE)))
  expect_identical(sum(grepl("non-finite", out$warnings, fixed = TRUE)), 1L)
  res <- out$value
  expect_s3_class(res, "data.frame")
  expect_true(all(res$p1 <= 2))
  expect_true(all(distance_to_himmelblau_minima(res[, 1:2]) < 1e-4))
  expect_equal(res$value, rep(0, nrow(res)), tolerance = 1e-8)
  himmelblau_inf <- function(x) if (x[1] > 2) Inf else himmelblau(x)
  set.seed(1)
  out <- collect_warnings(
    vntrs(f = himmelblau_inf, npar = 2, collect_all = TRUE)
  )
  expect_true(any(grepl("non-finite", out$warnings, fixed = TRUE)))
  expect_true(all(out$value$p1 <= 2))
  expect_error(
    call_trust_region(objfun = himmelblau_na, parinit = c(2 - 1e-9, 2)),
    "Function 'f' must return finite 'value'.",
    fixed = TRUE
  )
  expect_error(
    vntrs(f = himmelblau_na, npar = 2, lower = c(1, -5), upper = c(5, 5)),
    "Function 'f' must return finite 'value'.",
    fixed = TRUE
  )
})

test_that("vntrs forwards errors of the objective", {
  evaluations <- 0L
  f <- function(x) {
    evaluations <<- evaluations + 1L
    if (evaluations > 20L) {
      stop(
        structure(
          class = c("budget_exhausted", "error", "condition"),
          list(message = "budget exhausted", call = NULL)
        )
      )
    }
    himmelblau(x)
  }
  set.seed(1)
  expect_error(vntrs(f = f, npar = 2), class = "budget_exhausted")
  expect_identical(evaluations, 21L)
})

test_that("time_limit is checked during the initialization", {
  evaluations <- 0L
  f <- function(x) {
    evaluations <<- evaluations + 1L
    Sys.sleep(0.002)
    quadratic_function(matrix(2))(x)
  }
  evaluations_total <- integer()
  for (init_runs in c(5, 1)) {
    evaluations <- 0L
    set.seed(1)
    out <- collect_warnings(
      vntrs(f = f, npar = 1, init_runs = init_runs, time_limit = 0.001)
    )
    expect_identical(
      out$warnings, "Stopped early because 'time_limit' was reached."
    )
    expect_s3_class(out$value, "data.frame")
    expect_equal(out$value$value, 0, tolerance = 1e-12)
    evaluations_total <- c(evaluations_total, evaluations)
  }
  expect_identical(evaluations_total[1], evaluations_total[2])
  rosenbrock <- function(x) {
    Sys.sleep(0.002)
    100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
  }
  set.seed(1)
  out <- collect_warnings(
    vntrs(f = rosenbrock, npar = 2, init_iterlim = 1, time_limit = 0.001)
  )
  expect_null(out$value)
  expect_identical(
    out$warnings,
    c("Stopped early because 'time_limit' was reached.", "No optima found.")
  )
})

test_that("evaluation_limit above the largest integer is rejected", {
  expect_error(
    vntrs(
      f = himmelblau, npar = 2, evaluation_limit = .Machine$integer.max + 1
    ),
    "Please ensure 'evaluation_limit' is at most .Machine$integer.max.",
    fixed = TRUE
  )
  expect_error(
    vntrs(f = himmelblau, npar = 2, evaluation_limit = 1.5),
    "evaluation_limit"
  )
})
