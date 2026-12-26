source(file.path("..", "diagnostic-cutoff-optimism-code", "sim", "core.R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
x <- list(tp = c(18, 25, 40, 9), fp = c(20, 15, 60, 30), fn = c(4, 7, 9, 1), tn = c(80, 95, 240, 70))
selected <- c(TRUE, TRUE, FALSE, TRUE)
n1 <- x$tp + x$fn
n0 <- x$tn + x$fp
reference <- lapply(c(discrete = "0-27", continuous = "continuous"), function(scale) {
  lapply(c(youden = "best sum", corner = "corner", sensitivity = "sens 90"), function(rule) {
    tabs <- lapply(1:4, function(i) {
      set.seed(100 + i)
      excess_table(n1[i], n0[i], scale, rule, if (scale == "0-27") 1000 else 200)
    })
    se <- x$tp / n1
    sp <- x$tn / n0
    e <- excess(se, sp, selected, tabs)
    list(optimism = e, model = noise_range(se - e[, 1], sp - e[, 2], n1, n0, selected, tabs), t = rbind(t_pool(se - e[, 1]), t_pool(sp - e[, 2])))
  })
})
saveRDS(list(counts = x, selected = selected, results = reference, r_version = R.version.string), file.path("tests", "testthat", "reference.rds"), version = 2)
