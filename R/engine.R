rule_names <- c("youden", "corner", "sensitivity")

curves <- function(d, scale) {
  x <- scale$edges
  list(F0 = stats::pnorm(x, scale$mean, scale$sd), F1 = stats::pnorm(x, scale$mean + scale$sd * d, scale$sd))
}

pick <- function(se, sp, rule, floor) {
  if (rule == "sensitivity") return(pmax(rowSums(se >= floor - 1e-9), 1L))
  score <- if (rule == "youden") se + sp else -(1 - se)^2 - (1 - sp)^2
  max.col(round(score, 10), ties.method = "random")
}

best_cut <- function(f, rule, floor) {
  if (rule == "sensitivity") return(max(which(1 - f$F1 >= floor), 1L))
  which.max(if (rule == "corner") -f$F1^2 - (1 - f$F0)^2 else f$F0 - f$F1)
}

draw_discrete <- function(M, n1, n0, f, rule, floor) {
  above <- function(n, F) {
    x <- stats::rmultinom(M, n, diff(c(0, F, 1)))
    n - t(matrix(apply(x, 2, cumsum), ncol = M)[seq_along(F), , drop = FALSE])
  }
  tp <- above(n1, f$F1)
  fp <- above(n0, f$F0)
  k <- pick(tp / n1, 1 - fp / n0, rule, floor)
  i <- cbind(seq_len(M), k)
  list(tp = tp[i], tn = n0 - fp[i], true_se = 1 - f$F1[k], true_sp = f$F0[k], all_tp = tp, all_fp = fp)
}

draw_continuous <- function(n1, n0, d, rule, floor) {
  x <- c(stats::rnorm(n1, d), stats::rnorm(n0))
  o <- order(x)
  case <- o <= n1
  se <- 1 - cumsum(c(FALSE, case)) / n1
  sp <- cumsum(c(FALSE, !case)) / n0
  k <- pick(t(se), t(sp), rule, floor) - 1
  cut <- if (k == 0) x[o[1]] - 1e-9 else mean(x[o[c(k, min(k + 1, n1 + n0))]])
  c(sum(x[seq_len(n1)] > cut), sum(x[-seq_len(n1)] <= cut), stats::pnorm(d - cut), stats::pnorm(cut))
}

optimism_table <- function(n1, n0, scale, rule, floor, M, grid) {
  t(vapply(grid, function(d) {
    if (is.null(scale$edges)) {
      z <- replicate(M, draw_continuous(n1, n0, d, rule, floor))
      a <- z[1, ] / n1 - z[3, ]
      b <- z[2, ] / n0 - z[4, ]
      return(c(mean(a), mean(b), mean(z[3, ] + z[4, ]) - 1, stats::var(a), stats::var(b), stats::cov(a, b)))
    }
    f <- curves(d, scale)
    z <- draw_discrete(M, n1, n0, f, rule, floor)
    a <- z$tp / n1 - z$true_se
    b <- z$tn / n0 - z$true_sp
    k <- best_cut(f, rule, floor)
    fixed_se <- mean(z$all_tp[, k]) / n1 - 1 + f$F1[k]
    fixed_sp <- 1 - mean(z$all_fp[, k]) / n0 - f$F0[k]
    c(mean(a) - fixed_se, mean(b) - fixed_sp, mean(z$true_se + z$true_sp) - 1, stats::var(a), stats::var(b), stats::cov(a, b))
  }, numeric(6)))
}

rising <- function(q) q[, 3] > c(-Inf, cummax(q[, 3])[-nrow(q)])

d_at <- function(q, J, grid) {
  up <- rising(q)
  stats::approx(q[up, 3], grid[up], J, rule = 2)$y
}

read_at <- function(q, cols, J, grid) {
  d <- d_at(q, J, grid)
  vapply(cols, function(j) stats::approx(grid, q[, j], d)$y, 0)
}

knots <- function(q, grid) {
  up <- rising(q)
  stats::approx(grid[up], q[up, 3], grid)$y
}

lowest_slope <- function(q, grid) {
  min(diff(q[, 1] + q[, 2]) / diff(knots(q, grid)), na.rm = TRUE)
}

unsettled <- function(q, J, grid, tol = 0.005) {
  before <- cummax(q[, 3])
  if (any(before - q[, 3] > tol & q[, 3] <= J & J <= before)) return(TRUE)
  J >= q[1, 3] && J <= max(q[, 3]) && abs(read_at(q, 3, J, grid) - J) > tol
}

pooled_roots <- function(gap, at) {
  at <- sort(unique(at))
  g <- vapply(at, gap, 0)
  g[abs(g) < 1e-12] <- 0
  n <- length(at)
  roots <- at[g == 0]
  if (g[1] > 0) roots <- c(roots, at[1] - g[1])
  if (g[n] < 0) roots <- c(roots, at[n] - g[n])
  cross <- which(g[-n] * g[-1] < 0)
  sort(c(roots, at[cross] - g[cross] * (at[cross + 1] - at[cross]) / (g[cross + 1] - g[cross])))
}

solve_optimism <- function(se, sp, selected, tabs, grid) {
  e <- matrix(0, length(se), 2)
  if (!any(selected)) return(list(e = e, roots = mean(se + sp - 1)))
  at <- function(J) {
    for (i in which(selected)) e[i, ] <- read_at(tabs[[i]], 1:2, J, grid)
    e
  }
  raw <- mean(se + sp - 1)
  bends <- unlist(lapply(tabs[selected], knots, grid = grid))
  roots <- pooled_roots(function(J) J + mean(rowSums(at(J))) - raw, bends[!is.na(bends)])
  if (length(roots) != 1) return(list(e = NULL, roots = roots))
  J <- raw
  for (r in 1:30) {
    e <- at(J)
    new <- raw - mean(rowSums(e))
    if (abs(new - J) < 1e-8) return(list(e = e, roots = roots))
    J <- new
  }
  list(e = at(roots), roots = roots)
}

model_covariance <- function(cse, csp, n1, n0, selected, tabs, grid) {
  K <- length(cse)
  m <- c(mean(cse), mean(csp))
  p <- pmin(pmax(m, 0.01), 0.99)
  J <- sum(m) - 1
  V <- matrix(0, 2, 2)
  slope <- c(0, 0)
  for (i in seq_len(K)) {
    if (selected[i]) {
      v <- read_at(tabs[[i]], 4:6, J, grid)
      V <- V + matrix(v[c(1, 3, 3, 2)], 2)
      slope <- slope + (read_at(tabs[[i]], 1:2, J + 0.05, grid) - read_at(tabs[[i]], 1:2, J - 0.05, grid)) / 0.1
    } else {
      V <- V + diag(p * (1 - p) / c(n1[i], n0[i]))
    }
  }
  slope <- slope / K
  ends <- vapply(tabs[selected], function(q) unsettled(q, J - 0.05, grid) || unsettled(q, J + 0.05, grid), NA)
  if (any(ends)) return(matrix(NA_real_, 2, 2))
  if (1 + sum(slope) <= 1e-8) return(matrix(NA_real_, 2, 2))
  A <- diag(2) - outer(slope, c(1, 1)) / (1 + sum(slope))
  A %*% (V / K^2) %*% t(A)
}

t_interval <- function(y, level) {
  k <- length(y)
  h <- if (k > 1) stats::qt((1 + level) / 2, k - 1) * stats::sd(y) / sqrt(k) else NA_real_
  c(mean(y), mean(y) - h, mean(y) + h)
}

with_seed <- function(seed, code) {
  old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
  kind <- RNGkind()
  on.exit({
    RNGkind(kind[1], kind[2], kind[3])
    if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv())
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  code
}

each <- function(index, f, cores) {
  cores <- min(cores, length(index))
  if (cores <= 1) return(lapply(index, f))
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, .libPaths, .libPaths())
  parallel::parLapplyLB(cl, index, f, chunk.size = 1)
}

is_number <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
is_whole <- function(x, low) is_number(x) && x == round(x) && x >= low && x <= .Machine$integer.max
is_share <- function(x) is_number(x) && x > 0 && x < 1

rule_conflict <- function(tp, n1, tn, n0, rule, scale, floor) {
  if (!is.null(scale$edges)) return(NA_character_)
  se <- tp / n1
  sp <- tn / n0
  if (rule == "sensitivity") {
    if (se < floor - 1e-9) return("sensitivity below the limit")
    if (tp > ceiling((floor - 1e-9) * n1)) return("a higher cutoff also meets the limit")
  } else if (rule == "youden") {
    if (se + sp < 1 - 3e-5) return("Youden index below zero")
  } else if ((1 - se)^2 + (1 - sp)^2 > 1 + 3e-5) {
    return("further from the corner than the ends of the curve")
  }
  NA_character_
}
