discrete_scale <- function(min, max, mean, sd) {
  one <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
  if (!one(min) || !one(max) || min != round(min) || max != round(max) || max <= min) {
    stop("`min` and `max` must be whole numbers with `max` above `min`.", call. = FALSE)
  }
  if (!one(mean) || !one(sd) || sd <= 0) stop("`mean` and `sd` must be numbers, with `sd` above zero.", call. = FALSE)
  structure(list(edges = seq(min + 1, max) - 0.5, mean = mean, sd = sd, min = min, max = max), class = "cutoff_scale")
}

continuous_scale <- function() {
  structure(list(edges = NULL, mean = 0, sd = 1), class = "cutoff_scale")
}

print.cutoff_scale <- function(x, ...) {
  cat(describe_scale(x), "\n", sep = "")
  invisible(x)
}

describe_scale <- function(x) {
  if (is.null(x$edges)) return("Continuous score")
  sprintf("Whole scores from %g to %g, mean %g and standard deviation %g without the disease", x$min, x$max, x$mean, x$sd)
}
