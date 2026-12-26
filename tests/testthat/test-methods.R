fit <- correct_cutoff(c(18, 25), c(20, 15), c(4, 7), c(80, 95), scale = discrete_scale(0, 27, 5, 4), draws = 300)

test_that("methods agree with the stored results", {
  expect_equal(unname(coef(fit)), fit$estimates$estimate[1:2])
  expect_equal(unname(confint(fit)), unname(as.matrix(fit$estimates[1:2, 4:5])))
  expect_lt(diff(confint(fit, level = 0.8)[1, ]), diff(confint(fit)[1, ]))
  expect_output(print(fit), "Uncorrected")
  expect_output(summary(fit), "one solution")
  expect_output(print(continuous_scale()), "Continuous")
  pdf(NULL)
  on.exit(dev.off())
  expect_identical(plot(fit, xlim = c(0, 60)), fit)
})

test_that("the rule check gives one probability for each selected study", {
  p <- check_rule(fit, draws = 200)
  expect_equal(nrow(p), 2)
  expect_true(all(p$probability >= 0 & p$probability <= 1))
  expect_error(check_rule(1), "correct_cutoff")
  expect_equal(p$hits / 200, p$probability)
  expect_true(all(p$lower <= p$probability & p$probability <= p$upper))
  for (bad in c(0, 1.5, Inf)) expect_error(check_rule(fit, draws = bad), "draws")
  expect_error(check_rule(fit, seed = NA), "seed")
  impossible <- suppressWarnings(correct_cutoff(10, 6, 0, 4, rule = "sensitivity", draws = 100))
  expect_false(check_rule(impossible, draws = 100)$possible)
  none <- suppressWarnings(correct_cutoff(18, 20, 4, 80, FALSE))
  expect_equal(nrow(check_rule(none)), 0)
  expect_type(check_rule(none)$lower, "double")
})

test_that("the plot shows the estimates with their sign", {
  low <- suppressWarnings(correct_cutoff(0, 0, 10, 10, draws = 100))
  at <- plot_points(low)
  expect_lt(coef(low)[["sensitivity"]], 0)
  expect_equal(at$pooled_corrected, unname(100 * c(1 - coef(low)[2], coef(low)[1])))
  expect_equal(at$pooled_corrected, at$corrected[1, ])
  pdf(NULL)
  on.exit(dev.off())
  plot(low)
  box <- par("usr")
  expect_lt(box[3], at$pooled_corrected[2])
  expect_gt(box[2], at$pooled_corrected[1])
})

test_that("confint picks measures and checks its level", {
  expect_equal(confint(fit, "sensitivity"), confint(fit)["sensitivity", , drop = FALSE])
  expect_equal(confint(fit, 2), confint(fit)["specificity", , drop = FALSE])
  expect_error(confint(fit, "accuracy"), "parm")
  expect_error(confint(fit, 1.5), "parm")
  for (bad in c(95, -0.95, NA)) expect_error(confint(fit, level = bad), "level")
})

test_that("the summary says that single studies outside the range are contributions", {
  low <- suppressWarnings(correct_cutoff(c(0, 8), c(0, 2), c(10, 2), c(10, 8), scale = discrete_scale(0, 27, 5, 4), draws = 300))
  expect_output(suppressWarnings(summary(low)), "contributions")
})

test_that("the interval is far too narrow in very small studies, as the help says", {
  covers <- vapply(0:10, function(x) {
    first <- min(x, 5)
    tp <- c(first, x - first)
    ci <- confint(suppressWarnings(correct_cutoff(tp, c(1, 1), 5 - tp, c(4, 4), FALSE)))[1, ]
    ci[1] <= 0.9 && ci[2] >= 0.9
  }, NA)
  expect_equal(sum(dbinom(0:10, 10, 0.9)[covers]), 0.65, tolerance = 0.01)
})
