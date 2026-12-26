small <- function(...) {
  given <- list(...)
  default <- list(
    tp = c(18, 25, 40), fp = c(20, 15, 60), fn = c(4, 7, 9), tn = c(80, 95, 240),
    selected = c(TRUE, TRUE, FALSE), scale = discrete_scale(0, 27, mean = 5, sd = 4), draws = 300
  )
  default[names(given)] <- given
  do.call(correct_cutoff, default)
}

test_that("results equal those of the code of the article", {
  ref <- readRDS(test_path("reference.rds"))
  scales <- list(discrete = discrete_scale(0, 27, 5, 4), continuous = continuous_scale())
  for (scale in names(scales)) for (rule in names(ref$results[[scale]])) {
    fit <- suppressWarnings(correct_cutoff(
      tp, fp, fn, tn, ref$selected, rule, scales[[scale]],
      data = ref$counts, draws = if (scale == "discrete") 1000 else 200, seed = 100
    ))
    want <- ref$results[[scale]][[rule]]
    expect_equal(as.matrix(fit$studies[c("optimism_se", "optimism_sp")]), want$optimism, ignore_attr = TRUE, tolerance = 1e-12, info = paste(scale, rule))
    expect_equal(as.matrix(fit$estimates[1:2, 3:5]), want$model, ignore_attr = TRUE, tolerance = 1e-12, info = paste(scale, rule))
    expect_equal(as.matrix(fit$estimates[3:4, 3:5]), want$t, ignore_attr = TRUE, tolerance = 1e-12, info = paste(scale, rule))
  }
})

test_that("the C-reactive protein example gives the published results", {
  skip_on_cran()
  skip_if(Sys.getenv("CUTOFFBIAS_SLOW") != "yes", "Set CUTOFFBIAS_SLOW=yes to run")
  fit <- correct_cutoff(tp, fp, fn, tn, selected, study = study, data = crp, seed = 8300, cores = 2)
  expect_equal(round(100 * unlist(fit$estimates[1, 3:5]), 1), c(59.6, 54.0, 65.1), ignore_attr = TRUE)
  expect_equal(round(100 * unlist(fit$estimates[2, 3:5]), 1), c(66.4, 62.1, 70.7), ignore_attr = TRUE)
  expect_lt(check_rule(fit, seed = 8350)$probability[5], 0.001)
})

test_that("cutoffs set in advance need no correction", {
  fit <- small(selected = FALSE)
  expect_equal(fit$studies$corrected_se, fit$studies$sensitivity)
  expect_equal(fit$studies$corrected_sp, fit$studies$specificity)
  p <- coef(fit)
  n <- fit$studies
  want <- c(sum(p[1] * (1 - p[1]) / n$diseased), sum(p[2] * (1 - p[2]) / n$healthy)) / 9
  expect_equal(diag(vcov(fit)), want, ignore_attr = TRUE)
})

test_that("results do not depend on cores or on the session, and leave its random numbers alone", {
  skip_on_cran()
  set.seed(5)
  before <- .Random.seed
  a <- small()
  expect_identical(.Random.seed, before)
  set.seed(6)
  expect_equal(small()$estimates, a$estimates)
  skip_if_not(nzchar(system.file(package = "cutoffbias")) && !"pkgload" %in% loadedNamespaces())
  expect_equal(small(cores = 2)$estimates, a$estimates)
})

test_that("arguments are found in data and in the calling function", {
  d <- data.frame(a = c(18, 25), b = c(20, 15), c = c(4, 7), d = c(80, 95))
  f <- function() {
    who <- c(TRUE, FALSE)
    correct_cutoff(a, b, c, d, who, data = d, scale = discrete_scale(0, 27, 5, 4), draws = 200)
  }
  expect_equal(f()$studies$selected, c(TRUE, FALSE))
})

test_that("extreme tables and a single study give finite results", {
  fit <- suppressWarnings(small(tp = c(1, 0, 5), fn = c(0, 1, 0), fp = c(0, 1, 0), tn = c(1, 0, 7), selected = TRUE))
  expect_true(all(is.finite(as.matrix(fit$estimates[1:2, 3:5]))))
  one <- suppressWarnings(small(tp = 18, fp = 20, fn = 4, tn = 80, selected = TRUE))
  expect_true(all(is.finite(as.matrix(one$estimates[1:2, 3:5]))))
  expect_true(is.na(one$estimates$lower[3]))
  expect_output(print(one), "1 study")
  for (rule in c("corner", "sensitivity")) for (scale in list(continuous_scale(), discrete_scale(0, 3, 1, 1))) {
    fit <- suppressWarnings(small(tp = 2, fn = 0, fp = 1, tn = 1, selected = TRUE, rule = rule, scale = scale, draws = 3000))
    expect_true(all(is.finite(as.matrix(fit$estimates[1:2, 3:5]))))
  }
})

test_that("an equation that repeated substitution cannot solve is still solved", {
  fit <- suppressWarnings(correct_cutoff(3, 2, 0, 8, scale = discrete_scale(0, 4, 2, 0.5)))
  q <- fit$tables[[1]]
  expect_true(all(diff(q[, 3]) > 0))
  gap <- function(J) J + approx(q[, 3], q[, 1] + q[, 2], J, rule = 2)$y - 0.8
  root <- uniroot(gap, c(-2, 2), tol = 1e-13)$root
  expect_equal(sum(coef(fit)) - 1, root, tolerance = 1e-8)
  expect_gt(fit$lowest_slope, -1)
})

test_that("all solutions of the pooled equation are found", {
  q <- cbind(c(0, 3, 0), 0, c(0.1, 0.2, 0.3), 1, 1, 0)
  grid <- c(0.2, 0.4, 0.6)
  expect_length(solve_optimism(0.675, 0.675, TRUE, list(q), grid)$roots, 3)
  expect_null(solve_optimism(0.675, 0.675, TRUE, list(q), grid)$e)
  one <- solve_optimism(0.625, 0.625, TRUE, list(q), grid)
  expect_equal(0.25 - sum(one$e), one$roots)
  line <- function(J) J - 0.2
  expect_equal(pooled_roots(line, c(0.1, 0.2, 0.3)), 0.2)
  expect_equal(pooled_roots(line, c(0.3, 0.4)), 0.2)
  expect_equal(pooled_roots(line, c(0, 0.1)), 0.2)
})

test_that("an analysis with three solutions stops and names them", {
  expect_error(
    correct_cutoff(40, 11, 10, 89, rule = "sensitivity", min_sensitivity = 0.5, scale = discrete_scale(0, 4, 0, 1)),
    "3 solutions.*0.6753, 0.6797, 0.6889"
  )
})

test_that("an analysis stops when the index falls as the separation grows", {
  expect_error(
    correct_cutoff(89, 10, 11, 90, rule = "sensitivity", min_sensitivity = 0.6, scale = discrete_scale(0, 5, 2, 1), study = "Jump"),
    "cannot be matched.*Jump"
  )
  q <- cbind(0, 0, c(0.1, 0.5, 0.4, 0.7))
  expect_equal(vapply(c(0.3, 0.45, 0.55, 0.699), unsettled, NA, q = q, grid = 1:4), c(FALSE, TRUE, TRUE, FALSE))
})

test_that("the fitted separation gives back the fitted index", {
  for (rule in rule_names) {
    fit <- small(tp = c(46, 60), fp = c(20, 15), fn = c(4, 6), tn = c(80, 95), selected = TRUE, rule = rule, draws = 2000)
    J <- sum(coef(fit)) - 1
    for (q in fit$tables) expect_equal(read_at(q, 3, J, fit$grid), J, tolerance = 0.005, info = rule)
  }
})

test_that("the simulated optimism under a limit on sensitivity equals the exact value", {
  exact <- function(d, edge, n, m) {
    p <- pnorm(d - edge)
    reach <- c(1, pbinom(m - 1, n, p[-1], lower.tail = FALSE), 0)
    c(sum(-diff(p) * p[-1] * dbinom(m - 1, n - 1, p[-1])), sum(-diff(reach) * (p + pnorm(edge) - 1)))
  }
  q <- with_seed(2, optimism_table(50, 100, discrete_scale(0, 4, 0, 1), "sensitivity", 0.5, 20000, c(1, 2, 3)))
  want <- t(vapply(c(1, 2, 3), exact, numeric(2), edge = 1:4 - 0.5, n = 50, m = 25))
  expect_lt(max(abs(q[, c(1, 3)] - want)), 0.004)
})

test_that("the estimate and its covariance follow from the tables by a direct calculation", {
  fit <- small(tp = c(18, 25, 40, 31), fp = c(20, 15, 60, 44), fn = c(4, 7, 9, 3), tn = c(80, 95, 240, 156), selected = c(TRUE, TRUE, FALSE, TRUE), draws = 1000)
  s <- fit$studies
  who <- which(s$selected)
  read <- function(i, col, J) approx(fit$tables[[i]][, 3], fit$tables[[i]][, col], J, rule = 2)$y
  for (i in who) expect_true(all(diff(fit$tables[[i]][, 3]) > 0))
  part <- function(col, J) sum(vapply(who, read, 0, col = col, J = J)) / 4
  J <- uniroot(function(J) J + part(1, J) + part(2, J) - mean(s$sensitivity + s$specificity - 1), c(-1, 2), tol = 1e-13)$root
  m <- c(mean(s$sensitivity) - part(1, J), mean(s$specificity) - part(2, J))
  expect_equal(unname(coef(fit)), m, tolerance = 1e-7)
  V <- matrix(c(part(4, J), part(6, J), part(6, J), part(5, J)), 2) / 4 + diag(m * (1 - m) / c(s$diseased[3], s$healthy[3])) / 16
  slope <- c(part(1, J + 0.05) - part(1, J - 0.05), part(2, J + 0.05) - part(2, J - 0.05)) / 0.1
  A <- solve(diag(2) + slope %*% t(c(1, 1)))
  expect_equal(unname(vcov(fit)), A %*% V %*% t(A), tolerance = 1e-6)
})

test_that("a score with one cutoff has no optimism", {
  fit <- suppressWarnings(small(scale = discrete_scale(0, 1, 0.4, 0.4), selected = TRUE))
  expect_equal(fit$studies$optimism_se, rep(0, 3))
  expect_equal(fit$studies$optimism_sp, rep(0, 3))
})

test_that("the limit on sensitivity leaves specificity without error on a discrete score", {
  fit <- small(tp = c(20, 30), fp = c(20, 15), fn = c(2, 3), tn = c(80, 95), selected = TRUE, rule = "sensitivity", draws = 20000) |> suppressWarnings()
  expect_true(all(abs(fit$studies$optimism_sp) < 0.002))
})

test_that("a scale that does not fit names the study", {
  expect_error(small(tp = 180, fp = 30, fn = 20, tn = 170, selected = TRUE, scale = discrete_scale(0, 10, 0, 0.01)), "Study 1")
})

test_that("only grid points where the index rises serve to find the separation", {
  q <- cbind(c(0.1, 0.4, 0.02), 0, c(0.1, 0.09, 0.3))
  grid <- c(1, 2, 3)
  expect_equal(d_at(q, 0.2, grid), 2)
  expect_equal(read_at(q, 1, 0.2, grid), 0.4)
})

test_that("tables that cannot come from the rule are found", {
  smooth <- continuous_scale()
  whole <- discrete_scale(0, 27, 5, 4)
  expect_match(rule_conflict(10, 10, 4, 10, "sensitivity", smooth, 0.9), "higher cutoff")
  expect_true(is.na(rule_conflict(9, 10, 4, 10, "sensitivity", smooth, 0.9)))
  expect_true(is.na(rule_conflict(10, 10, 4, 10, "sensitivity", whole, 0.9)))
  expect_true(is.na(rule_conflict(8, 10, 4, 10, "sensitivity", whole, 0.9)))
  expect_match(rule_conflict(8, 10, 4, 10, "sensitivity", smooth, 0.9), "below the limit")
  expect_match(rule_conflict(2, 10, 3, 10, "corner", smooth, 0.9), "corner")
  expect_match(rule_conflict(2, 10, 3, 10, "youden", smooth, 0.9), "below zero")
  expect_true(is.na(rule_conflict(2, 10, 2, 10, "youden", discrete_scale(0, 1, 0.4, 0.4), 0.9)))
  expect_true(is.na(rule_conflict(3, 10, 7, 10, "youden", smooth, 0.9)))
})

test_that("simulated studies never conflict with their own rule", {
  for (rule in rule_names) {
    z <- with_seed(4, replicate(300, draw_continuous(9, 14, 0.4, rule, 0.9)))
    expect_true(all(is.na(mapply(rule_conflict, z[1, ], 9, z[2, ], 14, MoreArgs = list(rule = rule, scale = continuous_scale(), floor = 0.9)))), info = rule)
    whole <- discrete_scale(0, 27, 5, 4)
    y <- with_seed(4, draw_discrete(300, 10, 10, curves(0.2, whole), rule, 0.9))
    expect_true(all(is.na(mapply(rule_conflict, y$tp, 10, y$tn, 10, MoreArgs = list(rule = rule, scale = whole, floor = 0.9)))), info = rule)
  }
})

test_that("warnings are kept and printed", {
  expect_warning(fit <- correct_cutoff(10, 30, 0, 40, rule = "sensitivity", draws = 100), "does not fit") |> suppressWarnings()
  expect_true(any(grepl("does not fit", fit$notes)))
  expect_output(print(fit), "Warnings")
  expect_warning(correct_cutoff(tp, fp, fn, tn, data = data.frame(tp = 30, fp = 20, fn = 15, tn = 80, selected = FALSE), draws = 300), "was not named")
  expect_length(small()$notes, 0)
})

test_that("a preset study needs no rule", {
  expect_no_warning(small(rule = c("youden", "corner", NA)))
  expect_no_warning(small(selected = FALSE, rule = NA))
})

test_that("a sensitivity below the limit on a discrete score gives a warning and stays possible", {
  expect_warning(fit <- small(rule = "sensitivity"), "below `min_sensitivity`")
  expect_true(all(check_rule(fit, draws = 50)$possible))
})

test_that("no interval is given when the slope makes it undefined", {
  q <- cbind(c(0.2, 0.1, 0), 0, c(0.1, 0.2, 0.3), 0.01, 0.01, 0)
  expect_true(all(is.na(model_covariance(0.6, 0.6, 10, 10, TRUE, list(q), c(0.2, 0.4, 0.6)))))
})

test_that("one steep study does not stop a pooled equation with one solution", {
  steep <- cbind(c(0, 0.2, 0.08), 0, c(0.1, 0.2, 0.3), 1, 1, 0)
  flat <- cbind(c(0, 0.05, 0.1), 0, c(0.1, 0.2, 0.3), 1, 1, 0)
  grid <- c(0.2, 0.4, 0.6)
  expect_lt(lowest_slope(steep, grid), -1)
  expect_gt((lowest_slope(steep, grid) + lowest_slope(flat, grid)) / 2, -1)
  raw <- 0.15 + (0.1 + 0.025) / 2
  one <- solve_optimism(rep((1 + raw) / 2, 2), rep((1 + raw) / 2, 2), c(TRUE, TRUE), list(steep, flat), grid)
  expect_equal(one$roots, 0.15)
  expect_equal(raw - mean(rowSums(one$e)), 0.15, tolerance = 1e-7)
})

test_that("values that the search treats as tied are not a conflict", {
  expect_true(is.na(rule_conflict(320, 320, 0, 320, "youden", continuous_scale(), 0.9)))
  expect_true(is.na(rule_conflict(319, 320, 1, 321, "youden", continuous_scale(), 0.9)))
})

test_that("wrong input is refused", {
  expect_error(correct_cutoff(1, 1, 1, 1, data = 1:5), "data frame")
  expect_error(small(tp = c(1.5, 2, 3)), "whole number")
  expect_error(small(tp = c(NA, 2, 3)), "whole number")
  expect_error(small(tp = c(-1, 2, 3)), "whole number")
  expect_error(small(fp = 1:2), "each study")
  expect_error(small(tp = c(0, 2, 3), fn = c(0, 1, 1)), "people with")
  expect_error(small(selected = c(1, 0, 1)), "selected")
  expect_error(small(rule = "best"), "rule")
  expect_error(small(scale = "0-27"), "scale")
  expect_error(small(level = 95), "level")
  expect_error(small(tp = c(Inf, 2, 3)), "whole number")
  expect_error(small(level = NA), "level")
  for (bad in c(0, 5, 100.5, Inf)) expect_error(small(draws = bad), "draws")
  for (bad in list(-1, Inf, .Machine$integer.max)) expect_error(small(seed = bad), "seed")
  expect_error(small(cores = Inf), "cores")
  expect_error(discrete_scale(0, 0, 1, 1), "max")
  expect_error(discrete_scale(0, 5, 1, 0), "sd")
})
