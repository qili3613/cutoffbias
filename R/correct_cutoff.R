correct_cutoff <- function(tp, fp, fn, tn, selected = TRUE, rule = "youden", scale = continuous_scale(),
                           study = NULL, data = NULL, min_sensitivity = 0.9, level = 0.95,
                           draws = NULL, seed = 1, cores = 1) {
  call <- match.call()
  unused <- missing(selected) && "selected" %in% names(data)
  here <- parent.frame()
  if (!is.null(data) && !is.list(data)) stop("`data` must be a data frame.", call. = FALSE)
  get_arg <- function(x) eval(x, data, here)
  tp <- get_arg(substitute(tp))
  fp <- get_arg(substitute(fp))
  fn <- get_arg(substitute(fn))
  tn <- get_arg(substitute(tn))
  selected <- get_arg(substitute(selected))
  rule <- get_arg(substitute(rule))
  study <- get_arg(substitute(study))

  K <- length(tp)
  counts <- list(tp = tp, fp = fp, fn = fn, tn = tn)
  for (name in names(counts)) {
    x <- counts[[name]]
    if (!is.numeric(x) || length(x) != K || K == 0 || anyNA(x) || !all(is.finite(x)) || any(x < 0) || any(x != round(x))) {
      stop("`", name, "` must hold one whole number, zero or above, for each study.", call. = FALSE)
    }
  }
  tp <- as.numeric(tp)
  tn <- as.numeric(tn)
  n1 <- tp + fn
  n0 <- tn + fp
  if (any(n1 == 0) || any(n0 == 0)) stop("Every study needs people with and people without the disease.", call. = FALSE)
  if (!is.logical(selected) || anyNA(selected) || !length(selected) %in% c(1, K)) {
    stop("`selected` must be TRUE or FALSE for each study.", call. = FALSE)
  }
  if (is.logical(rule) && all(is.na(rule))) rule <- as.character(rule)
  if (!is.character(rule) || !length(rule) %in% c(1, K)) stop("`rule` must hold one name, or one for each study.", call. = FALSE)
  selected <- rep_len(selected, K)
  rule <- rep_len(rule, K)
  if (!all(rule[selected] %in% rule_names)) {
    stop("`rule` must be one of ", paste0("\"", rule_names, "\"", collapse = ", "), ".", call. = FALSE)
  }
  rule[!selected] <- NA
  if (!inherits(scale, "cutoff_scale")) stop("`scale` must come from discrete_scale() or continuous_scale().", call. = FALSE)
  if (!is_share(level)) stop("`level` must lie between 0 and 1.", call. = FALSE)
  if (!is_share(min_sensitivity)) stop("`min_sensitivity` must lie between 0 and 1.", call. = FALSE)
  if (!is.null(draws) && !is_whole(draws, 10)) stop("`draws` must be a whole number of at least 10.", call. = FALSE)
  if (!is_whole(seed, 0) || seed > .Machine$integer.max - K) stop("`seed` must be a whole number, zero or above, and not too large.", call. = FALSE)
  if (!is_whole(cores, 1)) stop("`cores` must be a whole number of at least 1.", call. = FALSE)
  if (is.null(study)) study <- paste("Study", seq_len(K))
  if (length(study) != K) stop("`study` must hold one name for each study.", call. = FALSE)
  study <- as.character(study)

  se <- tp / n1
  sp <- tn / n0
  notes <- character()
  note <- function(...) {
    notes <<- c(notes, paste0(...))
    warning(..., call. = FALSE)
  }
  if (unused) note("All studies count as selected, as the column `selected` of `data` was not named in the call.")
  conflict <- rep(NA_character_, K)
  for (i in which(selected)) conflict[i] <- rule_conflict(tp[i], n1[i], tn[i], n0[i], rule[i], scale, min_sensitivity)
  if (any(!is.na(conflict))) {
    who <- which(!is.na(conflict))
    note("A table does not fit the stated rule. Check ", paste0(study[who], " (", conflict[who], ")", collapse = ", "), ".")
  }
  low <- selected & rule %in% "sensitivity" & !is.null(scale$edges) & se < min_sensitivity - 1e-9
  if (any(low)) {
    note("A reported sensitivity is below `min_sensitivity`, which the rule gives only if no cutoff reaches it. Check ", paste(study[low], collapse = ", "), ".")
  }
  if (min(sum(tp), sum(fn), sum(tn), sum(fp)) < 10) {
    note("A cell of the summed table holds fewer than 10 people, so the intervals can be far too narrow.")
  }

  M <- if (!is.null(draws)) rep(draws, K) else if (!is.null(scale$edges)) rep(20000, K) else ifelse(n1 + n0 > 200, 2000, 8000)
  grid <- seq(0.2, 3.4, 0.2)
  tabs <- vector("list", K)
  tabs[selected] <- each(which(selected), function(i) {
    with_seed(seed + i, optimism_table(n1[i], n0[i], scale, rule[i], min_sensitivity, M[i], grid))
  }, cores)

  flat <- vapply(tabs, function(q) !is.null(q) && sum(rising(q)) < 2, NA)
  if (any(flat)) {
    stop("The simulated Youden index does not rise with the separation in ", paste(study[flat], collapse = ", "),
      ". Check that `scale` fits the score.", call. = FALSE)
  }
  slope <- if (any(selected)) sum(vapply(tabs[selected], lowest_slope, 0, grid = grid)) / K else NA_real_
  solved <- solve_optimism(se, sp, selected, tabs, grid)
  if (is.null(solved$e)) {
    stop("The correction has ", length(solved$roots), " solutions, with a pooled Youden index of ",
      paste(format(round(solved$roots, 4)), collapse = ", "), ". No single result can be given for these studies and this scale and rule.", call. = FALSE)
  }
  e <- solved$e
  cse <- se - e[, 1]
  csp <- sp - e[, 2]
  pooled <- mean(cse + csp - 1)
  jumps <- vapply(tabs, function(q) !is.null(q) && unsettled(q, pooled, grid), NA)
  if (any(jumps)) {
    stop("The accuracy cannot be matched to the pooled Youden index in ", paste(study[jumps], collapse = ", "),
      ". The simulated index falls near this value as the separation grows, as the usual cutoff jumps between scores.",
      " The correction does not support this study size, scale and rule.", call. = FALSE)
  }
  outside <- vapply(tabs[selected], function(q) {
    ends <- range(q[rising(q), 3])
    pooled < ends[1] || pooled > ends[2]
  }, NA)
  if (any(outside)) note("The pooled Youden index lies outside the range that was simulated, so the nearest value was used.")
  if (any(c(mean(cse), mean(csp)) < 0 | c(mean(cse), mean(csp)) > 1)) note("A corrected average lies outside 0 to 100%. The correction is not reliable here.")

  V <- model_covariance(cse, csp, n1, n0, selected, tabs, grid)
  if (anyNA(V)) note("The model-based interval could not be calculated.")
  dimnames(V) <- rep(list(c("sensitivity", "specificity")), 2)
  m <- c(mean(cse), mean(csp))
  h <- stats::qnorm((1 + level) / 2) * sqrt(diag(V))
  rows <- rbind(cbind(m, m - h, m + h), t_interval(cse, level), t_interval(csp, level), t_interval(se, level), t_interval(sp, level))
  estimates <- data.frame(
    method = rep(c("Corrected, model-based interval", "Corrected, t interval", "Uncorrected"), each = 2),
    measure = rep(c("sensitivity", "specificity"), 3),
    estimate = rows[, 1], lower = rows[, 2], upper = rows[, 3], row.names = NULL
  )
  studies <- data.frame(
    study = study, diseased = n1, healthy = n0, selected = selected, rule = rule,
    sensitivity = se, specificity = sp, optimism_se = e[, 1], optimism_sp = e[, 2],
    corrected_se = cse, corrected_sp = csp, conflict = conflict
  )
  structure(list(
    estimates = estimates, studies = studies, covariance = V, lowest_slope = slope, notes = notes,
    scale = scale, min_sensitivity = min_sensitivity, level = level, seed = seed, draws = M,
    tables = tabs, grid = grid, call = call
  ), class = "cutoffbias")
}
