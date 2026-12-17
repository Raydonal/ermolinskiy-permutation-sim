# =====================================================================
# sim/summarise.R  --  cell files -> one tidy summary table
# ---------------------------------------------------------------------
# For every cell x procedure x alpha in {.05, .01}: rejection rate, 95%
# BCa interval (exact for proportions; Clopper-Pearson where BCa is
# undefined), Monte Carlo SE and Bradley classification (H0 cells).
# Also: DL boundary-truncation frequency per cell, and the smallest
# focal-test p-value observed at each n (used by Figure 4).
# Also: per-cell p-value agreement between procedures that coincide in
# theory (KH and the restricted bootstrap against the paired t), which
# needs the raw p-values and so is computed here.
# Writes results/summary.csv, results/truncation.csv, results/erm_floor.csv,
# results/pdiff.csv.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
source("R/02_summaries.R")

files <- list.files("results/cells", pattern = "\\.rds$", full.names = TRUE)
cat(length(files), "cell files\n")
PV <- c("erm", "mcprop", "ttest", "signflip", "wilcox", "midp", "yuen", "pboot",
        "fe", "dl", "kh", "khboot")

rows <- list(); tr <- list(); fl <- list(); pd <- list()
for (f in files) {
  z <- readRDS(f); cell <- z$cell; P <- z$p; N <- nrow(P)
  if (cell$design == "core")
    fl[[length(fl) + 1]] <- data.frame(n = cell$n, min_p_erm = min(P[, "erm"]))
  for (a in c(.05, .01)) {
    rej <- cbind(P[, PV] <= a, fuzzy_med = P[, "fuzzy_med"] <= a)
    for (m in colnames(rej)) {
      k <- sum(rej[, m], na.rm = TRUE); Nv <- sum(!is.na(rej[, m]))
      ci <- bca_prop(k, Nv)
      rows[[length(rows) + 1]] <- data.frame(cell, method = m, alpha = a,
        rate = k / Nv, lo = ci[["lo"]], hi = ci[["hi"]],
        ci = c("Clopper-Pearson", "BCa")[ci[["type"]] + 1],
        mcse = sqrt(k / Nv * (1 - k / Nv) / Nv), n_valid = Nv)
    }
    ## randomised fuzzy rule: rejection probability pi_alpha per replicate
    pcol <- if (a == .05) "fuzzy_pi05" else "fuzzy_pi01"
    ci <- bca_mean(P[, pcol])
    rows[[length(rows) + 1]] <- data.frame(cell, method = "fuzzy_rand", alpha = a,
      rate = mean(P[, pcol]), lo = ci[["lo"]], hi = ci[["hi"]],
      ci = if (ci[["type"]] == 2) "degenerate" else "BCa",
      mcse = sd(P[, pcol]) / sqrt(N), n_valid = N)
  }
  tr[[length(tr) + 1]] <- data.frame(cell, trunc = mean(P[, "trunc"]))
  pd[[length(pd) + 1]] <- data.frame(cell, n_rep = N,
    max_kh_t     = max(abs(P[, "kh"] - P[, "ttest"])),
    max_khboot_t = max(abs(P[, "khboot"] - P[, "ttest"])),
    yuen_eq_t    = mean(abs(P[, "yuen"] - P[, "ttest"]) < 1e-12))
}
S <- do.call(rbind, rows)
S$bradley <- ifelse(S$delta == 0, bradley(S$rate, S$alpha), NA)
write.csv(S, "results/summary.csv", row.names = FALSE)
write.csv(do.call(rbind, tr), "results/truncation.csv", row.names = FALSE)
write.csv(do.call(rbind, pd), "results/pdiff.csv", row.names = FALSE)
fl <- do.call(rbind, fl)
write.csv(aggregate(min_p_erm ~ n, data = fl, FUN = min),
          "results/erm_floor.csv", row.names = FALSE)
cat(sprintf("summary: %d rows (%d cells x %d procedures x 2 alphas)\n",
            nrow(S), length(files), length(unique(S$method))))
