print.cutoffbias <- function(x, digits = 1, ...) {
  s <- x$studies
  cat(sprintf("Pooled accuracy of %d %s, %d with a cutoff selected in the study data\n", nrow(s), if (nrow(s) == 1) "study" else "studies", sum(s$selected)))
  used <- table(factor(s$rule[s$selected], rule_names))
  used <- used[used > 0]
  if (length(used)) cat("Selection rule ", paste0(names(used), " (", used, ")", collapse = ", "), "\n", sep = "")
  if ("sensitivity" %in% names(used)) cat(sprintf("Lowest sensitivity allowed by the rule %g%%\n", 100 * x$min_sensitivity))
  cat(describe_scale(x$scale), "\n\n", sep = "")
  e <- x$estimates
  pct <- function(v) formatC(100 * v, format = "f", digits = digits)
  text <- ifelse(is.na(e$lower), pct(e$estimate), sprintf("%s (%s to %s)", pct(e$estimate), pct(e$lower), pct(e$upper)))
  out <- matrix(text, ncol = 2, byrow = TRUE, dimnames = list(unique(e$method), c("Sensitivity", "Specificity")))
  print(out, quote = FALSE, right = TRUE)
  cat(sprintf("\nValues are percentages with approximate %g%% intervals.\n", 100 * x$level))
  if (length(x$notes)) cat("\nWarnings\n", paste0(strwrap(x$notes, 90, prefix = "  ", initial = "- "), "\n"), sep = "")
  invisible(x)
}

summary.cutoffbias <- function(object, digits = 1, ...) {
  print(object, digits = digits)
  s <- object$studies
  if (all(is.na(s$conflict))) s$conflict <- NULL
  num <- c("sensitivity", "specificity", "optimism_se", "optimism_sp", "corrected_se", "corrected_sp")
  s[num] <- lapply(s[num], function(v) round(100 * v, digits))
  cat("\nStudies, in percent\n")
  print(s, row.names = FALSE)
  if (any(object$studies[c("corrected_se", "corrected_sp")] < 0 | object$studies[c("corrected_se", "corrected_sp")] > 1)) {
    cat("\nSome corrected studies lie outside 0 to 100%. They are contributions to the average and not estimates for one study.\n")
  }
  if (!is.na(object$lowest_slope)) {
    cat(sprintf("\nLower bound for the slope of the average optimism %.2f. A value above -1 means that the correction has one solution.\n", object$lowest_slope))
  }
  invisible(object)
}

plot.cutoffbias <- function(x, ...) {
  ink <- "#1d1d1b"
  grey <- "#8a9299"
  blue <- "#5790FC"
  red <- "#E42536"
  at <- plot_points(x)
  set <- utils_defaults(list(...), list(
    xlim = range(0, 50, at$reported[, 1], at$corrected[, 1], at$pooled_corrected[1]),
    ylim = range(50, 100, at$reported[, 2], at$corrected[, 2], at$pooled_corrected[2]),
    xlab = "100 minus specificity (%)", ylab = "Sensitivity (%)", bty = "l", las = 1
  ))
  do.call(graphics::plot, c(list(x = NA_real_, y = NA_real_), set))
  graphics::segments(at$reported[, 1], at$reported[, 2], at$corrected[, 1], at$corrected[, 2], col = grey)
  graphics::points(at$reported, pch = 1, col = grey)
  graphics::points(at$corrected, pch = 16, col = blue, cex = 0.8)
  graphics::points(rbind(at$pooled_reported), pch = 5, col = ink, cex = 1.5, lwd = 1.5)
  graphics::points(rbind(at$pooled_corrected), pch = 18, col = red, cex = 2)
  graphics::legend("bottomright",
    c("Study, reported", "Study, corrected", "Pooled, uncorrected", "Pooled, corrected"),
    pch = c(1, 16, 5, 18), col = c(grey, blue, ink, red), bty = "n"
  )
  invisible(x)
}

plot_points <- function(x) {
  s <- x$studies
  place <- function(se, sp) unname(cbind(100 * (1 - sp), 100 * se))
  list(
    reported = place(s$sensitivity, s$specificity),
    corrected = place(s$corrected_se, s$corrected_sp),
    pooled_reported = place(mean(s$sensitivity), mean(s$specificity))[1, ],
    pooled_corrected = place(mean(s$corrected_se), mean(s$corrected_sp))[1, ]
  )
}

utils_defaults <- function(given, default) {
  default[names(given)] <- given
  default
}

coef.cutoffbias <- function(object, ...) {
  stats::setNames(object$estimates$estimate[1:2], c("sensitivity", "specificity"))
}

vcov.cutoffbias <- function(object, ...) object$covariance

confint.cutoffbias <- function(object, parm, level = object$level, ...) {
  if (!is_share(level)) stop("`level` must lie between 0 and 1.", call. = FALSE)
  m <- coef.cutoffbias(object)
  if (missing(parm)) parm <- names(m)
  if (is.numeric(parm)) parm <- names(m)[match(parm, 1:2)]
  if (!length(parm) || !all(parm %in% names(m))) stop("`parm` must be \"sensitivity\", \"specificity\" or both.", call. = FALSE)
  h <- stats::qnorm((1 + level) / 2) * sqrt(diag(object$covariance))
  p <- paste(format(100 * c(1 - level, 1 + level) / 2, trim = TRUE, digits = 3), "%")
  matrix(c(m - h, m + h), 2, dimnames = list(names(m), p))[parm, , drop = FALSE]
}
