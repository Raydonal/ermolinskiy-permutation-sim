# =====================================================================
# sim/timing.R  --  computation time per procedure (critique, ADEMP P5)
# ---------------------------------------------------------------------
# Mean milliseconds per call over 300 baseline data sets (s/tau = 1,
# delta = 0) at n = 5, 10 and 20, single core. Run on an idle machine.
# Writes results/timing.csv.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
source("R/00_dgm.R"); source("R/01_methods.R")
FUN <- c(METHODS, fuzzy = p_fuzzy)
g <- make_grid("core"); set.seed(77)
res <- do.call(rbind, lapply(c(5L, 10L, 20L), function(nn) {
  cell <- g[g$n == nn & g$ratio == 1 & g$delta == 0, ][1, ]
  dats <- lapply(1:300, function(i) gen_one(cell))
  do.call(rbind, lapply(names(FUN), function(m) {
    tot <- system.time(for (d in dats) FUN[[m]](d$x, d$sx, d$y, d$sy))[["elapsed"]]
    data.frame(n = nn, method = m, ms = 1000 * tot / length(dats))
  }))
}))
write.csv(res, "results/timing.csv", row.names = FALSE)
print(reshape(res, idvar = "method", timevar = "n", direction = "wide"), digits = 3)
