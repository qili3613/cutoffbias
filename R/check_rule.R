check_rule <- function(fit, draws = 4000, seed = 1) {
  if (!inherits(fit, "cutoffbias")) stop("`fit` must come from correct_cutoff().", call. = FALSE)
  if (!is_whole(draws, 1)) stop("`draws` must be a whole number of at least 1.", call. = FALSE)
  if (!is_whole(seed, 0)) stop("`seed` must be a whole number, zero or above.", call. = FALSE)
  s <- fit$studies
  who <- which(s$selected)
  J <- mean(s$corrected_se + s$corrected_sp - 1)
  sums <- function(i) {
    n1 <- s$diseased[i]
    n0 <- s$healthy[i]
    d <- d_at(fit$tables[[i]], J, fit$grid)
    if (is.null(fit$scale$edges)) {
      z <- replicate(draws, draw_continuous(n1, n0, d, s$rule[i], fit$min_sensitivity)[1:2])
      return(z[1, ] / n1 + z[2, ] / n0)
    }
    z <- draw_discrete(draws, n1, n0, curves(d, fit$scale), s$rule[i], fit$min_sensitivity)
    z$tp / n1 + z$tn / n0
  }
  hits <- with_seed(seed, vapply(who, function(i) sum(sums(i) <= s$sensitivity[i] + s$specificity[i] + 1e-9), 0))
  data.frame(
    study = s$study[who], rule = s$rule[who], youden = s$sensitivity[who] + s$specificity[who] - 1,
    possible = is.na(s$conflict[who]), conflict = s$conflict[who],
    hits = hits, probability = hits / draws,
    lower = stats::qbeta(0.025, hits, draws - hits + 1),
    upper = stats::qbeta(0.975, hits + 1, draws - hits)
  )
}
