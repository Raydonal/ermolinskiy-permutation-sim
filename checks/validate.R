# =====================================================================
# checks/validate.R  --  every implementation against its reference
# ---------------------------------------------------------------------
#  1  focal test reproduces both worked examples of Ermolinskiy (2024)
#  2  t, Wilcoxon, sign-flip match stats:: / brute force
#  3  Yuen matches WRS2::yuend (run when WRS2 is installed)
#  4  FE, DL, KH reproduce metafor::rma
#  5  Knapp-Hartung == paired t when reported SDs are homogeneous
#  6  restricted bootstrap agrees with the t reference when it should
#  7  exact BCa for proportions agrees with boot::boot.ci
#  8  data-generating mechanism: moments of the standardised deviates
#  9  percentile bootstrap on the trimmed mean (C++) == an R reference
#     that draws the same resamples (same RNG stream), and its p-value
#     rule == the rule of WRS2::onesampb
# Output: checks/validate_results.txt
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(here)
source("../R/00_dgm.R"); source("../R/01_methods.R"); source("../R/02_summaries.R")
suppressMessages(library(metafor))
out <- character(); say <- function(...) { s <- sprintf(...); out <<- c(out, s); cat(s, "\n") }
ok <- function(cond, msg) { say("%s  %s", if (cond) "PASS" else "FAIL", msg); invisible(cond) }

## 1 ---------------------------------------------------------------------------
x <- c(20, 33, 20, 24); y <- c(21, 34, 22, 25)
r1 <- permu_test_SD_cpp(x, rep(2, 4), y, rep(2, 4), 2L, FALSE)
r2 <- permu_test_SD_cpp(x, rep(.5, 4), y, rep(.5, 4), 2L, FALSE)
ok(abs(r1$p.value - 0.1874809) < 1e-7 && r1$total == 18^4,
   sprintf("Ermolinskiy example 1: p = %.7f over %d grid points (paper: 0.1874809)", r1$p.value, r1$total))
ok(round(r2$p.value, 3) == 0.045, sprintf("Ermolinskiy example 2: p = %.4f (paper: 0.045)", r2$p.value))

## 2 ---------------------------------------------------------------------------
set.seed(1)
e <- replicate(500, { n <- sample(4:10, 1); x <- rnorm(n, 100, 10); y <- x + rnorm(n, 1, 6)
  c(abs(p_ttest(x, 0, y, 0) - t.test(y, x, paired = TRUE)$p.value),
    abs(p_wilcox(x, 0, y, 0) - wilcox.test(y, x, paired = TRUE, exact = TRUE)$p.value),
    p_midp(x, 0, y, 0) <= p_wilcox(x, 0, y, 0) + 1e-12) })
ok(max(e[1, ]) < 1e-12, sprintf("paired t == t.test (max diff %.1e)", max(e[1, ])))
ok(max(e[2, ]) < 1e-12, sprintf("Wilcoxon == wilcox.test exact (max diff %.1e)", max(e[2, ])))
ok(all(e[3, ] == 1), "mid-p never exceeds the exact Wilcoxon p")
e <- replicate(200, { n <- sample(4:8, 1); d <- rnorm(n, 1, 4)
  F <- t(as.matrix(expand.grid(rep(list(c(-1, 1)), n))))
  abs(p_signflip(rep(0, n), 0, d, 0) - mean(abs(colMeans(F * d)) >= abs(mean(d)) - 1e-10)) })
ok(max(e) < 1e-12, "sign-flip == brute-force enumeration")

## 3 ---------------------------------------------------------------------------
# Yuen's dependent-samples test is implemented directly (R/01_methods.R);
# it is checked against WRS2::yuend when that package is installed.
if (requireNamespace("WRS2", quietly = TRUE)) {
  set.seed(7)
  e <- replicate(2000, {
    n <- sample(c(4, 5, 6, 8, 10, 20), 1)
    x <- rnorm(n, 100, 10); y <- x + rnorm(n, 2, 8)
    abs(p_yuen(x, 0, y, 0) - WRS2::yuend(x, y, tr = 0.2)$p.value) })
  ok(max(e) < 1e-10, sprintf("Yuen == WRS2::yuend on 2000 data sets (max diff %.1e)", max(e)))
} else say("SKIP  Yuen check: install WRS2 (install.packages('WRS2')) to run it")

## 4 / 5 -----------------------------------------------------------------------
set.seed(2)
e <- replicate(400, { n <- sample(4:10, 1); het <- runif(1) < .5
  sx <- if (het) runif(n, 1, 12) else rep(6, n); sy <- if (het) runif(n, 1, 12) else sx
  x <- rnorm(n, 100, 10); y <- x + rnorm(n, 2, 8); d <- y - x; v <- sx^2 + sy^2
  c(abs(p_fe(x, sx, y, sy) - rma(yi = d, vi = v, method = "FE")$pval),
    abs(p_dl(x, sx, y, sy) - rma(yi = d, vi = v, method = "DL")$pval),
    abs(p_kh(x, sx, y, sy) - rma(yi = d, vi = v, method = "DL", test = "knha")$pval),
    if (!het) abs(p_kh(x, sx, y, sy) - p_ttest(x, sx, y, sy)) else NA) })
ok(max(e[1:3, ]) < 1e-8, sprintf("FE, DL, KH == metafor::rma (max diff %.1e)", max(e[1:3, ])))
ok(max(e[4, ], na.rm = TRUE) < 1e-12,
   sprintf("KH == paired t under homogeneous SDs (max diff %.1e)", max(e[4, ], na.rm = TRUE)))

## 6 ---------------------------------------------------------------------------
set.seed(3)
pp <- t(replicate(300, { x <- rnorm(8, 100, 10); y <- x + rnorm(8, 0, 9)
  c(p_khboot(x, rep(5, 8), y, rep(5, 8), B = 1999L), p_ttest(x, 0, y, 0)) }))
ok(cor(pp[, 1], pp[, 2]) > .99 && mean(abs(pp[, 1] - pp[, 2])) < .02,
   sprintf("restricted bootstrap ~ t under homogeneous SDs (r = %.4f, mean |diff| = %.4f)",
           cor(pp[, 1], pp[, 2]), mean(abs(pp[, 1] - pp[, 2]))))

## 7 ---------------------------------------------------------------------------
set.seed(4)
e <- sapply(c(3, 25, 100, 250), function(k) {
  z <- c(rep(1, k), rep(0, 2000 - k)); b <- boot::boot(z, function(d, i) mean(d[i]), R = 9999)
  mc <- boot::boot.ci(b, type = "bca")$bca[4:5]; ex <- bca_prop(k, 2000)[1:2]
  max(abs(mc - ex)) })
ok(max(e) < 0.004, sprintf("exact BCa vs boot::boot.ci (R = 9999): max |diff| = %.4f", max(e)))

## 8 ---------------------------------------------------------------------------
set.seed(5)
for (dd in c("skew", "heavy")) { z <- rlatent(2e6, dd)
  ok(abs(mean(z)) < .01 && abs(sd(z) - 1) < .02,
     sprintf("latent '%s' deviates: mean %.4f, sd %.4f", dd, mean(z), sd(z))) }

## 9 ---------------------------------------------------------------------------
# pbtrim_cpp draws index floor(U * n) with U = unif_rand(), resample by
# resample. The R reference below draws the same indices from the same
# seed and applies the p-value rule of WRS2::onesampb to the 20% trimmed
# mean: p = 2 min(A, 1 - A), A = mean(est > 0) + 0.5 mean(est == 0).
pb_ref <- function(d, tr = 0.2, nboot = 599L) {
  n <- length(d); U <- runif(n * nboot)
  idx <- matrix(floor(U * n) + 1, n, nboot)
  est <- apply(idx, 2, function(j) mean(d[j], trim = tr))
  A <- mean(est > 0) + 0.5 * mean(est == 0)
  min(1, 2 * min(A, 1 - A))
}
e <- sapply(1:500, function(r) {
  set.seed(9000 + r); n <- sample(c(4, 5, 6, 10, 20), 1); d <- rnorm(n, 1, 5)
  set.seed(r); a <- pbtrim_cpp(d, tr = 0.2, nboot = 599L)
  set.seed(r); b <- pb_ref(d)
  abs(a - b) })
ok(max(e) == 0, sprintf("percentile bootstrap (C++) == R reference on 500 data sets (max diff %.1e)", max(e)))

writeLines(out, "validate_results.txt")
cat(sprintf("\n%d checks, %d failures\n", sum(grepl("^(PASS|FAIL)", out)), sum(grepl("^FAIL", out))))
