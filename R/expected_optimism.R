expected_optimism <- function(n1, n0, d) {
  all_given <- list(n1, n0, d)
  good <- vapply(all_given, function(x) is.numeric(x) && length(x) > 0 && all(is.finite(x)) && all(x > 0), NA)
  if (!all(good)) stop("`n1`, `n0` and `d` must be finite numbers above zero.", call. = FALSE)
  if (any(c(n1, n0) != round(c(n1, n0)))) stop("`n1` and `n0` must be whole numbers.", call. = FALSE)
  size <- max(lengths(all_given))
  if (!all(lengths(all_given) %in% c(1, size))) stop("`n1`, `n0` and `d` must have one value or the same number of values.", call. = FALSE)
  total <- 1.328257 * (1 / n1 + 1 / n0)^(2 / 3) * (stats::dnorm(d / 2) / d)^(1 / 3)
  if (any(total > 1)) warning("A sum above 1 is impossible, so the formula does not hold for these values.", call. = FALSE)
  share <- n0 / (n1 + n0)
  data.frame(n1 = n1, n0 = n0, d = d, sensitivity = share * total, specificity = (1 - share) * total, sum = total)
}
