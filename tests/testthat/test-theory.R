test_that("the formula splits the optimism by the share without the disease", {
  e <- expected_optimism(100, 900, 1.6)
  expect_equal(e$sensitivity / e$sum, 0.9)
  expect_equal(e$sensitivity + e$specificity, e$sum)
  expect_equal(expected_optimism(800, 7200, 1.6)$sum / e$sum, 8^(-2 / 3))
  expect_error(expected_optimism(0, 1, 1), "above zero")
  expect_error(expected_optimism(Inf, 1, 1), "finite")
  expect_error(expected_optimism(numeric(), 1, 1), "finite")
  expect_error(expected_optimism(10.5, 10, 1), "whole")
  expect_error(expected_optimism(1:2, 1:3, 1), "same number")
  expect_warning(expected_optimism(10, 10, 0.001), "impossible")
  expect_true(all(is.finite(unlist(expected_optimism(10, 10, 100)))))
})

test_that("the formula agrees with simulated large studies", {
  z <- with_seed(3, replicate(3000, draw_continuous(1000, 9000, 1.6, "youden", 0.9)))
  got <- c(mean(z[1, ] / 1000 - z[3, ]), mean(z[2, ] / 9000 - z[4, ]))
  want <- expected_optimism(1000, 9000, 1.6)
  expect_lt(abs(sum(got) / want$sum - 1), 0.1)
  expect_lt(abs(got[1] / sum(got) - 0.9), 0.03)
})

test_that("the count sampler agrees with scores drawn one by one", {
  scale <- discrete_scale(0, 27, 5, 4)
  f <- curves(1.6, scale)
  a <- with_seed(1, draw_discrete(20000, 25, 90, f, "youden", 0.9))
  b <- with_seed(2, t(replicate(4000, {
    x <- round(rnorm(25, 5 + 4 * 1.6, 4))
    w <- round(rnorm(90, 5, 4))
    s <- vapply(1:27, function(k) mean(x >= k), 0)
    q <- vapply(1:27, function(k) mean(w < k), 0)
    k <- pick(t(s), t(q), "youden", 0.9)
    c(s[k] - 1 + f$F1[k], q[k] - f$F0[k])
  })))
  gap <- c(mean(a$tp / 25 - a$true_se), mean(a$tn / 90 - a$true_sp)) - colMeans(b)
  expect_true(all(abs(gap) < 4 * 1.2 * apply(b, 2, sd) / sqrt(4000)))
})

test_that("the correction removes the error when the model holds", {
  scale <- discrete_scale(0, 27, 5, 4)
  f <- curves(1.6, scale)
  z <- with_seed(9, draw_discrete(400, 20, 80, f, "youden", 0.9))
  fit <- correct_cutoff(z$tp[1:400], 80 - z$tn, 20 - z$tp, z$tn, scale = scale, draws = 300)
  truth <- c(mean(z$true_se), mean(z$true_sp))
  raw <- c(mean(z$tp / 20), mean(z$tn / 80)) - truth
  left <- coef(fit) - truth
  expect_gt(raw[1], 0.04)
  expect_lt(abs(left[1]), 0.02)
  expect_lt(abs(left[2]), 0.01)
})
