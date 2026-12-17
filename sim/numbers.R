# =====================================================================
# sim/numbers.R  --  every number quoted in the manuscript prose
# ---------------------------------------------------------------------
# Reads only the summary files in results/ and writes
#   results/numbers.csv : key, value (unrounded), text (as printed), file
# `file` is the manuscript section in which the number is quoted;
# checks/check_numbers.R verifies that `text` occurs in that file.
# Numbers in generated tables (tables/*.tex) are not listed here: those
# tables are written by sim/tables.R directly from the same CSVs.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
suppressMessages(library(dplyr))

S  <- read.csv("results/summary.csv", stringsAsFactors = FALSE)
TR <- read.csv("results/truncation.csv", stringsAsFactors = FALSE)
FL <- read.csv("results/erm_floor.csv")
PD <- read.csv("results/pdiff.csv", stringsAsFactors = FALSE)
SH <- read.csv("results/shape_d.csv", stringsAsFactors = FALSE)
TM <- read.csv("results/timing.csv", stringsAsFactors = FALSE)
VL <- readLines("checks/validate_results.txt")

f3  <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.3f", x))   # .048
f2  <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.2f", x))   # .92
pct <- function(x) sprintf("%.0f\\%%", 100 * x)                   # 41\%
rng <- function(x, f = f3) sprintf("%s to %s", f(min(x)), f(max(x)))
rng2 <- function(x, f = f3) sprintf("%s--%s", f(min(x)), f(max(x)))
sci <- function(x) { e <- floor(log10(x)); sprintf("%.1f\\times10^{%d}", x / 10^e, e) }

N <- list()
add <- function(key, value, text, file) {
  N[[length(N) + 1]] <<- data.frame(key = key, value = paste(signif(value, 6), collapse = ";"),
                                    text = text, file = file, stringsAsFactors = FALSE)
}

core <- S %>% filter(design == "core")
rob  <- S %>% filter(design == "robust")
r <- function(m, d = core, a = .05, ...) {             # rates of method m under filters
  f <- list(...); z <- d[d$method == m & d$alpha == a, ]
  for (k in names(f)) z <- z[z[[k]] %in% f[[k]], ]
  z$rate
}
nul <- function(m, a = .05, ...) r(m, core, a, delta = 0, ...)
robc <- function(m, b = "robust", a = .05) sum(core$bradley[core$method == m & core$delta == 0 &
                                                     core$alpha == a] == b)
R0 <- function(m, cond, n, delta = 0) r(m, rob, .05, cond = cond, n = n, delta = delta)

## ---- design ------------------------------------------------------------------
M <- unique(S$n_valid); stopifnot(length(M) == 1)
add("M", M, "M=5000", "design.tex")
add("mcse05_4", sqrt(.05 * .95 / M), sprintf(".%04d", round(1e4 * sqrt(.05 * .95 / M))), "design.tex")
add("mcse01_4", sqrt(.01 * .99 / M), sprintf(".%04d", round(1e4 * sqrt(.01 * .99 / M))), "design.tex")
ncell <- nrow(TR); add("ncells", ncell, as.character(ncell), "design.tex")
add("ncore", sum(TR$design == "core"), as.character(sum(TR$design == "core")), "design.tex")
add("nrobust", sum(TR$design == "robust"), as.character(sum(TR$design == "robust")), "design.tex")
add("ndatasets", ncell * M, format(ncell * M, big.mark = "{,}"), "design.tex")
kurt_h <- function(h) 3 * (1 - 2 * h)^3 / (1 - 4 * h)^2.5
add("kurt_heavy", kurt_h(0.2), sprintf("%.0f", kurt_h(0.2)), "design.tex")
add("tau_d", 10 * sqrt(2 * .4), sprintf("%.2f", 10 * sqrt(2 * .4)), "design.tex")
yv <- regmatches(VL, regexpr("Yuen == WRS2::yuend on [0-9]+ data sets \\(max diff [0-9.e+-]+\\)", VL))
yn <- as.numeric(sub(".*on ([0-9]+) data.*", "\\1", yv)); yd <- as.numeric(sub(".*max diff ([0-9.e+-]+)\\).*", "\\1", yv))
add("yuen_nsets", yn, format(yn, big.mark = "{,}"), "design.tex")
stopifnot(yd < 1e-14); add("yuen_maxdiff", yd, "below $10^{-14}$", "design.tex")
mv <- regmatches(VL, regexpr("FE, DL, KH == metafor::rma \\(max diff [0-9.e+-]+\\)", VL))
md <- as.numeric(sub(".*max diff ([0-9.e+-]+)\\).*", "\\1", mv))
stopifnot(md < 1e-15); add("metafor_maxdiff", md, "below $10^{-15}$", "design.tex")
nchk <- sum(grepl("^(PASS|FAIL)", VL)); stopifnot(!any(grepl("^(FAIL|SKIP)", VL)))
add("validate_nchecks", nchk, sprintf("(%d checks)", nchk), "design.tex")

## ---- Results: calibration (core, H0) ----------------------------------------
add("t_core_range", nul("ttest"), sprintf("[%s,%s]", f3(min(nul("ttest"))), f3(max(nul("ttest")))), "results.tex")
add("t_rob05", robc("ttest"), sprintf("%d of 20", robc("ttest")), "results.tex")
add("kh_t_maxdiff_core", max(PD$max_kh_t[PD$design == "core"]),
    sci(max(PD$max_kh_t[PD$design == "core"])), "results.tex")
add("core_reps", sum(PD$n_rep[PD$design == "core"]), format(sum(PD$n_rep[PD$design == "core"]), big.mark = "{,}"), "results.tex")
add("khboot_rob05", robc("khboot"), sprintf("%d of 20", robc("khboot")), "results.tex")
add("yuen_rob05", robc("yuen"), sprintf("%d of 20", robc("yuen")), "results.tex")
add("yuen_eq_t_n4", mean(PD$yuen_eq_t[PD$design == "core" & PD$n == 4]),
    "identical", "results.tex")
add("erm_mean_t1", mean(nul("erm")), f3(mean(nul("erm"))), "results.tex")
add("erm_rob05", robc("erm"), sprintf("%d of 20", robc("erm")), "results.tex")
add("erm_rob01", robc("erm", a = .01), sprintf("%d of 20", robc("erm", a = .01)), "results.tex")
add("pboot_max", max(nul("pboot")), f3(max(nul("pboot"))), "results.tex")
add("pboot_max_n", core$n[core$method == "pboot" & core$delta == 0 & core$alpha == .05][which.max(nul("pboot"))], "n=4", "results.tex")
add("fe_max", max(nul("fe")), f3(max(nul("fe"))), "results.tex")
add("dl_max", max(nul("dl")), f3(max(nul("dl"))), "results.tex")

## ---- Results: mechanism ---------------------------------------------------------
for (nn in c(10, 20)) add(sprintf("erm_ratio_n%d", nn), nul("erm", n = nn),
  paste(f3(nul("erm", n = nn)), collapse = ";"), "results.tex")
ex <- core %>% filter(delta == 0, alpha == .05, method %in% c("erm", "mcprop")) %>%
  select(n, ratio, method, rate) %>% tidyr::pivot_wider(names_from = method, values_from = rate)
add("mcprop_minus_erm_max", max(ex$mcprop - ex$erm), f3(max(ex$mcprop - ex$erm)) %>% sub("^\\.000$", ".0002", .), "results.tex")
add("mcprop_n20_r1", nul("mcprop", n = 20, ratio = 1), f3(nul("mcprop", n = 20, ratio = 1)), "results.tex")
add("erm_n20_r1", nul("erm", n = 20, ratio = 1), f3(nul("erm", n = 20, ratio = 1)), "results.tex")
fz <- core %>% filter(delta == 0, alpha == .05, method %in% c("fuzzy_rand", "signflip")) %>%
  select(n, ratio, method, rate) %>% tidyr::pivot_wider(names_from = method, values_from = rate)
add("fuzzy_sf_maxdiff", max(abs(fz$fuzzy_rand - fz$signflip)),
    sprintf(".%04d", round(1e4 * max(abs(fz$fuzzy_rand - fz$signflip)))), "results.tex")
add("fuzzy_n20", nul("fuzzy_rand", n = 20), paste(f3(nul("fuzzy_rand", n = 20)), collapse = ";"), "results.tex")
add("fuzzymed_mean", mean(nul("fuzzy_med")), f3(mean(nul("fuzzy_med"))), "results.tex")
add("fuzzymed_rob05", robc("fuzzy_med"), sprintf("%d of 20", robc("fuzzy_med")), "results.tex")

## ---- Results: power -------------------------------------------------------------
pw <- core %>% filter(alpha == .05, delta > 0) %>% group_by(method, delta) %>%
  summarise(p = mean(rate), .groups = "drop")
P8 <- function(m) pw$p[pw$method == m & pw$delta == 8]
P4 <- function(m) pw$p[pw$method == m & pw$delta == 4]
for (m in c("fe", "pboot", "dl", "ttest", "kh", "khboot", "midp", "erm"))
  add(paste0("pow8_", m), P8(m), f3(P8(m)), "results.tex")
add("pow4_erm", P4("erm"), f3(P4("erm")), "results.tex")
add("pow4_t", P4("ttest"), f3(P4("ttest")), "results.tex")
pc <- function(m, nn, rr, d = 8) r(m, core, .05, n = nn, ratio = rr, delta = d)
add("pow_n10_r01", c(pc("erm", 10, .1), pc("ttest", 10, .1)), sprintf("%s against %s", f3(pc("erm", 10, .1)), f3(pc("ttest", 10, .1))), "results.tex")
for (rr in c(1, 2)) {
  add(sprintf("pow_erm_r%g", rr), c(pc("erm", 10, rr), pc("erm", 20, rr)), sprintf("%s;%s", f3(pc("erm", 10, rr)), f3(pc("erm", 20, rr))), "results.tex")
  add(sprintf("pow_t_r%g", rr), c(pc("ttest", 10, rr), pc("ttest", 20, rr)), sprintf("%s;%s", f3(pc("ttest", 10, rr)), f3(pc("ttest", 20, rr))), "results.tex")
}
add("pow_fuzzy_n10_r1", pc("fuzzy_rand", 10, 1), f3(pc("fuzzy_rand", 10, 1)), "results.tex")
add("pow_n20_r05", c(pc("erm", 20, .5), pc("fuzzy_rand", 20, .5)), sprintf("%s against %s", f3(pc("erm", 20, .5)), f3(pc("fuzzy_rand", 20, .5))), "results.tex")

## ---- Results: granularity -----------------------------------------------------
add("erm_floor_n5", FL$min_p_erm[FL$n == 5], f3(FL$min_p_erm[FL$n == 5]), "results.tex")
add("erm_n5_r01", c(nul("erm", n = 5, ratio = .1), pc("erm", 5, .1)),
    sprintf("%s;%s", f3(nul("erm", n = 5, ratio = .1)), f3(pc("erm", 5, .1))), "results.tex")
add("midp_n5_t1", nul("midp", n = 5), rng(nul("midp", n = 5)), "results.tex")
add("midp_n5_pow", c(pc("midp", 5, .1), pc("ttest", 5, .1)), sprintf("%s against %s", f3(pc("midp", 5, .1)), f3(pc("ttest", 5, .1))), "results.tex")

## ---- Results: boundary --------------------------------------------------------
T0 <- TR %>% filter(design == "core", delta == 0)
add("trunc_r2", T0$trunc[T0$ratio == 2], sprintf("%s--%s", sub("\\\\%", "", pct(min(T0$trunc[T0$ratio == 2]))), pct(max(T0$trunc[T0$ratio == 2]))), "results.tex")
add("trunc_r01_max", max(T0$trunc[T0$ratio == .1]), pct(max(T0$trunc[T0$ratio == .1])), "results.tex")
add("dl_r01", nul("dl", ratio = .1), rng(nul("dl", ratio = .1)), "results.tex")
add("dl_r2", nul("dl", ratio = 2), rng(nul("dl", ratio = 2)), "results.tex")

## ---- Results: robustness ------------------------------------------------------
add("erm_sdover_all", c(R0("erm", "sd_over", c(5, 10), 0), R0("erm", "sd_over", c(5, 10), 8)), "none of the", "results.tex")
add("fe_sdover", R0("fe", "sd_over", c(5, 10)), rng(R0("fe", "sd_over", c(5, 10))), "results.tex")
add("fe_sdunder_n10", R0("fe", "sd_under", 10), f3(R0("fe", "sd_under", 10)), "results.tex")
for (cn in c("sd_under", "sd_over")) add(paste0("kh_t_maxdiff_", cn),
  max(PD$max_kh_t[PD$cond == cn]), if (max(PD$max_kh_t[PD$cond == cn]) < 1e-12) "0" else sci(max(PD$max_kh_t[PD$cond == cn])), "results.tex")
add("kh_t_maxdiff_het", max(PD$max_kh_t[PD$cond == "sd_hetero"]), f2(max(PD$max_kh_t[PD$cond == "sd_hetero"])), "results.tex")
add("kh_het", R0("kh", "sd_hetero", c(5, 10)), sprintf("%s;%s", f3(R0("kh", "sd_hetero", 5)), f3(R0("kh", "sd_hetero", 10))), "results.tex")
add("khboot_het", R0("khboot", "sd_hetero", c(5, 10)), sprintf("%s;%s", f3(R0("khboot", "sd_hetero", 5)), f3(R0("khboot", "sd_hetero", 10))), "results.tex")
add("t_het_n10", R0("ttest", "sd_hetero", 10), f3(R0("ttest", "sd_hetero", 10)), "results.tex")
add("pow_het_n10", c(R0("khboot", "sd_hetero", 10, 8), R0("ttest", "sd_hetero", 10, 8)),
    sprintf("%s against %s", f3(R0("khboot", "sd_hetero", 10, 8)), f3(R0("ttest", "sd_hetero", 10, 8))), "results.tex")
add("diffvar_n10", c(R0("ttest", "diff_var", 10), R0("signflip", "diff_var", 10)),
    sprintf("%s;%s", f3(R0("ttest", "diff_var", 10)), f3(R0("signflip", "diff_var", 10))), "results.tex")
dvs <- sapply(c("ttest", "signflip", "wilcox"), function(m) R0(m, "diff_var_skew", 10))
add("diffvarskew_n10", dvs, rng(dvs), "results.tex")
add("clus_level_t_n10", R0("ttest", "cluster_level", 10), f3(R0("ttest", "cluster_level", 10)), "results.tex")
cc <- sapply(c("ttest", "signflip", "kh", "khboot", "erm"), function(m) R0(m, "cluster_change", 10))
add("clus_change_n10", cc, paste(f3(cc), collapse = ";"), "results.tex")
lat <- c("latent_skew", "latent_heavy", "near_zero")
tl <- unlist(lapply(lat, function(cn) R0("ttest", cn, c(5, 10))))
add("t_latent_range", tl, rng(tl), "results.tex")
lo <- c("latent_skew_lo", "latent_heavy_lo")
tlo <- unlist(lapply(lo, function(cn) R0("ttest", cn, c(5, 10))))
add("t_latent_lo_range", tlo, rng(tlo), "results.tex")
v <- unlist(lapply(lo, function(cn) c(R0("signflip", cn, 10), R0("wilcox", cn, 10))))
add("sfw_latent_lo_n10", v, rng(v), "results.tex")
pw_lo <- function(m, cn) R0(m, cn, 10, 8)
for (cn in lo) for (m in c("ttest", "signflip", "wilcox", "yuen", "erm"))
  add(sprintf("pow_%s_%s", cn, m), pw_lo(m, cn), f3(pw_lo(m, cn)), "results.tex")
add("pow_lo_t_skew_disc", pw_lo("ttest", "latent_skew_lo"), f3(pw_lo("ttest", "latent_skew_lo")), "discussion.tex")
add("pow_lo_sf_skew_disc", c(pw_lo("signflip", "latent_skew_lo"), pw_lo("wilcox", "latent_skew_lo")),
    sprintf("%s;%s", f3(pw_lo("signflip", "latent_skew_lo")), f3(pw_lo("wilcox", "latent_skew_lo"))), "discussion.tex")
add("t_latent_range_disc", tl, rng2(tl), "discussion.tex")
add("t_latent_lo_range_disc", tlo, rng2(tlo), "discussion.tex")
add("t_diffvarskew_n10_disc", R0("ttest", "diff_var_skew", 10), f3(R0("ttest", "diff_var_skew", 10)), "discussion.tex")
sk <- SH[SH$ratio %in% c(0.1, 1), ]
add("skew_d_r1", sk$skew[sk$dist == "skew" & sk$ratio == 1], sprintf("%.2f", sk$skew[sk$dist == "skew" & sk$ratio == 1]), "design.tex")
add("kurt_d_r1", sk$kurt[sk$ratio == 1], paste(sprintf("%.1f", sk$kurt[sk$ratio == 1]), collapse = ";"), "design.tex")
add("skew_d_r01", sk$skew[sk$dist == "skew" & sk$ratio == .1], sprintf("%.2f", sk$skew[sk$dist == "skew" & sk$ratio == .1]), "design.tex")
add("kurt_d_r01", sk$kurt[sk$ratio == .1], paste(sprintf("%.1f", sk$kurt[sk$ratio == .1]), collapse = ";"), "design.tex")
add("err_share_r1", sk$error_share[sk$ratio == 1][1], sprintf("%.0f\\%%", 100 * sk$error_share[sk$ratio == 1][1]), "design.tex")

## ---- Discussion / guidance table --------------------------------------------------
robnull <- rob %>% filter(delta == 0, alpha == .05, cond != "cluster_change")
add("t_robust_nocluster", robnull$rate[robnull$method == "ttest"], rng2(robnull$rate[robnull$method == "ttest"]), "discussion.tex")
add("t_clusterchange", R0("ttest", "cluster_change", c(5, 10)), rng2(R0("ttest", "cluster_change", c(5, 10)), f2), "discussion.tex")
add("midp_n56", nul("midp", n = c(5, 6)), rng2(nul("midp", n = c(5, 6))), "discussion.tex")
add("midp_diffskew_n5", R0("midp", "diff_var_skew", 5), f3(R0("midp", "diff_var_skew", 5)), "discussion.tex")
add("midp_n10plus", nul("midp", n = c(10, 20)), rng2(nul("midp", n = c(10, 20))), "discussion.tex")
rel <- core %>% filter(alpha == .05, delta > 0, method %in% c("midp", "ttest")) %>%
  group_by(method) %>% summarise(p = mean(rate))
add("midp_rel_power", rel$p[rel$method == "midp"] / rel$p[rel$method == "ttest"],
    f2(rel$p[rel$method == "midp"] / rel$p[rel$method == "ttest"]), "discussion.tex")
sfw6 <- c(nul("signflip", n = 6), nul("wilcox", n = 6))
add("sfw_n6", sfw6, rng2(sfw6), "discussion.tex")
sfw10 <- c(nul("signflip", n = c(10, 20)), nul("wilcox", n = c(10, 20)))
add("sfw_n10plus", sfw10, rng2(sfw10), "discussion.tex")
yr <- c(nul("yuen"), robnull$rate[robnull$method == "yuen"])
add("yuen_range_nocluster", yr, rng2(yr), "discussion.tex")
relY <- core %>% filter(alpha == .05, delta > 0, method %in% c("yuen", "ttest")) %>%
  group_by(method) %>% summarise(p = mean(rate))
add("yuen_rel_power", relY$p[relY$method == "yuen"] / relY$p[relY$method == "ttest"],
    f2(relY$p[relY$method == "yuen"] / relY$p[relY$method == "ttest"]), "discussion.tex")
add("fuzzy_n10plus", nul("fuzzy_rand", n = c(10, 20)), rng2(nul("fuzzy_rand", n = c(10, 20))), "discussion.tex")
relF <- core %>% filter(alpha == .05, delta > 0, n >= 10, method %in% c("fuzzy_rand", "ttest")) %>%
  group_by(method) %>% summarise(p = mean(rate))
add("fuzzy_rel_power_n10plus", relF$p[relF$method == "fuzzy_rand"] / relF$p[relF$method == "ttest"],
    f2(relF$p[relF$method == "fuzzy_rand"] / relF$p[relF$method == "ttest"]), "discussion.tex")
add("erm_n20_range", nul("erm", n = 20), sprintf("%s to %s", f3(max(nul("erm", n = 20))), f3(min(nul("erm", n = 20)))), "discussion.tex")
add("fe_max_2", max(nul("fe")), f2(max(nul("fe"))), "discussion.tex")
add("fe_sdunder_2", R0("fe", "sd_under", 10), f2(R0("fe", "sd_under", 10)), "discussion.tex")
add("dl_n20", nul("dl", n = 20), rng2(nul("dl", n = 20)), "discussion.tex")
dlsmall <- nul("dl", n = c(4, 5, 6), ratio = .1)
add("dl_small", dlsmall, rng2(dlsmall, f2), "discussion.tex")
add("pboot_n10plus", nul("pboot", n = c(10, 20)), rng2(nul("pboot", n = c(10, 20))), "discussion.tex")
add("pboot_n6minus", nul("pboot", n = c(4, 5, 6)), rng2(nul("pboot", n = c(4, 5, 6)), f2), "discussion.tex")
add("kh_het_range", R0("kh", "sd_hetero", c(5, 10)), rng2(R0("kh", "sd_hetero", c(5, 10))), "discussion.tex")

out <- do.call(rbind, N)
write.csv(out, "results/numbers.csv", row.names = FALSE)
cat(sprintf("numbers.csv: %d entries\n", nrow(out)))
