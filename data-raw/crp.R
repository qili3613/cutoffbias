x <- read.csv(file.path("data-raw", "crp.csv"))
crp <- data.frame(x[c("study", "tp", "fp", "fn", "tn", "cutoff")], selected = x$own_cutoff == "yes")
save(crp, file = file.path("data", "crp.rda"), version = 2)
