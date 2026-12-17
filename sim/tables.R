# =====================================================================
# sim/tables.R  --  LaTeX tables generated from the results
# ---------------------------------------------------------------------
#   tables/tab_methods.tex   procedures, statistics, sources, runtime
#   tables/tab_core.tex      level and power, core design
#   tables/tab_robust.tex    Type I error under violated assumptions
#   tables/tab_trunc.tex     frequency of tau-hat^2 = 0 (boundary)
#   (numbers quoted in the prose: sim/numbers.R -> results/numbers.csv)
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
suppressMessages(library(dplyr))
dir.create("tables", showWarnings = FALSE)
S  <- read.csv("results/summary.csv", stringsAsFactors = FALSE)
TM <- if (file.exists("results/timing.csv")) read.csv("results/timing.csv") else NULL
f3 <- function(x) sub("^(-?)0\\.", "\\1.", sprintf("%.3f", x))

## ---- Table: procedures ------------------------------------------------------
ms <- function(m) if (is.null(TM)) "--" else {
  v <- TM$ms[TM$method == m & TM$n == 10]; if (v < 1) sprintf("%.2f", v) else sprintf("%.1f", v) }
R <- list(
 c("\\multicolumn{6}{@{}l}{\\textbf{Propagate the reported SD into the analysis}}"),
 c("Ermolinskiy (focal)", "yes", "$T=\\frac{100}{n}\\sum_i\\frac{d_i}{x_i}$; null values $T^{*}=\\frac{100}{n}\\sum_i\\varepsilon_i\\frac{(y_i+\\kappa^{y}_i\\hat s_{\\mathrm{post},i})-(x_i+\\kappa^{x}_i\\hat s_{\\mathrm{pre},i})}{x_i+\\kappa^{x}_i\\hat s_{\\mathrm{pre},i}}$", "all $18^{n}$ $(\\kappa^{x},\\kappa^{y},\\varepsilon)$; sampled for $n\\ge6$", "\\citealp{ermolinskiy2024}", ms("erm")),
 c("MC error propagation", "yes", "as focal, with $x^{*}_i\\sim N(x_i,\\hat s^2_{\\mathrm{pre},i})$, $y^{*}_i\\sim N(y_i,\\hat s^2_{\\mathrm{post},i})$; observed $T$ unperturbed", "2000 draws", "\\citealp{jcgm101}", ms("mcprop")),
 c("Symmetric propagation", "yes", "draw $d^{(b)}_i=y^{*}_i-x^{*}_i$, $b=1..B$; $p^{(b)}$ = sign-flip $p$ on $d^{(b)}$; randomized rule rejects w.p.\\ $\\pi_\\alpha=B^{-1}\\sum_b\\mathbb 1(p^{(b)}\\le\\alpha)$; median rule rejects if $\\mathrm{med}_b\\,p^{(b)}\\le\\alpha$", "$B=200$; $2^{n}$ flips ($n\\le12$)", "this paper; \\citealp{geyer2005}", ms("fuzzy")),
 c("\\multicolumn{6}{@{}l}{\\textbf{Ignore the reported SD}}"),
 c("Paired $t$", "no", "$t=\\bar d/(s_d/\\sqrt n)$", "$t_{n-1}$", "Student", ms("ttest")),
 c("Sign-flip permutation", "no", "$\\bar d$; $T^{*}=n^{-1}\\sum_i\\varepsilon_i d_i$", "all $2^{n}$ flips ($n\\le12$)", "\\citealp{good2005}", ms("signflip")),
 c("Wilcoxon, exact", "no", "$W=\\sum_i\\mathbb 1(d_i>0)R_i$", "exact; floor $2/2^{n}$", "\\citealp{wilcoxon1945}", ms("wilcox")),
 c("Wilcoxon, mid-$p$", "no", "$2\\min\\{\\Pr(W\\le w)-\\tfrac12\\Pr(W=w),\\ \\Pr(W\\ge w)-\\tfrac12\\Pr(W=w)\\}$", "exact; floor $1/2^{n}$", "\\citealp{lancaster1961}", ms("midp")),
 c("Yuen, 20\\% trim", "no", "$(\\bar x_{\\mathrm t}-\\bar y_{\\mathrm t})/\\sqrt{(q_x+q_y-2q_{xy})/\\{h(h-1)\\}}$; $q$ Winsorized (co)variances $\\times(n-1)$", "$t_{h-1}$", "\\citealp{yuen1974,mair2020}", ms("yuen")),
 c("Percentile bootstrap", "no", "$A=B^{-1}\\sum_b\\mathbb 1(\\bar d^{*}_{\\mathrm t,b}>0)$; $p=2\\min(A,1-A)$", "$B=599$", "\\citealp{wilcox2022}", ms("pboot")),
 c("\\multicolumn{6}{@{}l}{\\textbf{Use the reported SD as a known variance (each subject a ``study'')}}"),
 c("Fixed effect", "yes", "$w_i=1/v_i$; $z=\\hat\\delta\\sqrt{\\sum_i w_i}$, $\\hat\\delta=\\sum_i w_id_i/\\sum_i w_i$", "$N(0,1)$", "\\citealp{hedges1985}", ms("fe")),
 c("Random effects, DL", "yes", "$\\hat\\tau^2_{d}=\\max\\{0,(Q-n+1)/C\\}$; $w_i=1/(v_i+\\hat\\tau^2_{d})$; $z$ as above", "$N(0,1)$", "\\citealp{dersimonian1986}", ms("dl")),
 c("Random effects, KH", "yes", "as DL; $\\widehat{\\mathrm{se}}^2=\\sum_i w_i(d_i-\\hat\\delta)^2/\\{(n-1)\\sum_i w_i\\}$", "$t_{n-1}$", "\\citealp{knapp2003}", ms("kh")),
 c("KH, restricted bootstrap", "yes", "KH $t$; null model $d^{*}_i\\sim N(0,v_i+\\tilde\\tau^2_{d})$, $\\tilde\\tau^2_{d}=\\max\\{0,(\\sum_i w_id_i^2-n)/\\sum_i w_i\\}$ (fitted under $H_0$)", "$B=499$", "this paper; cf.\\ \\citealp{cavaliere2022}", ms("khboot")))
body <- vapply(R, function(r) if (length(r) == 1) paste0(r, "\\\\") else
  paste0(paste(r, collapse = " & "), " \\\\"), "")
RR <- ">{\\raggedright\\arraybackslash}"
writeLines(c("\\begin{table}[tp]", "\\centering", "\\footnotesize",
  "\\setlength{\\tabcolsep}{3pt}\\renewcommand{\\arraystretch}{1.12}",
  "\\caption{The 13 procedures. SD: takes the reported per-value SDs as input. ms: mean time per call at $n=10$ on one core. Notation as in Table~\\ref{tab:notation}; $\\varepsilon_i\\in\\{-1,1\\}$ is a sign flip and $\\kappa_i\\in\\{-1,0,1\\}$ a three-point perturbation index.}\\label{tab:methods}",
  paste0("\\begin{tabular}{@{}", RR, "p{2.2cm}>{\\centering\\arraybackslash}p{0.5cm}", RR, "p{6.1cm}", RR,
         "p{2.4cm}", RR, "p{2.3cm}>{\\raggedleft\\arraybackslash}p{0.6cm}@{}}"),
  "\\toprule Procedure & SD & Statistic / decision rule & Reference & Source & ms\\\\ \\midrule",
  body, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "tables/tab_methods.tex")

## ---- Table: core design summary ---------------------------------------------
ORD <- c("erm", "mcprop", "fuzzy_rand", "fuzzy_med", "ttest", "signflip", "wilcox", "midp",
         "yuen", "pboot", "fe", "dl", "kh", "khboot")
LAB <- c(erm = "Ermolinskiy (focal)", mcprop = "MC error propagation",
         fuzzy_rand = "Symmetric, randomized", fuzzy_med = "Symmetric, median $p$",
         ttest = "Paired $t$", signflip = "Sign-flip", wilcox = "Wilcoxon, exact",
         midp = "Wilcoxon, mid-$p$", yuen = "Yuen", pboot = "Percentile bootstrap",
         fe = "Fixed effect", dl = "Random effects, DL", kh = "Random effects, KH",
         khboot = "KH, restricted bootstrap")
core <- S %>% filter(design == "core")
tc <- core %>% group_by(method) %>% summarise(
  t1 = mean(rate[delta == 0 & alpha == .05]),
  t1min = min(rate[delta == 0 & alpha == .05]), t1max = max(rate[delta == 0 & alpha == .05]),
  rob05 = sum(bradley[delta == 0 & alpha == .05] == "robust"),
  rob01 = sum(bradley[delta == 0 & alpha == .01] == "robust"),
  pw4 = mean(rate[delta == 4 & alpha == .05]), pw8 = mean(rate[delta == 8 & alpha == .05]),
  .groups = "drop")
tc <- tc[match(ORD, tc$method), ]
grp <- c(erm = "Propagate the SD", ttest = "Ignore the SD", fe = "Inverse variance")
lines <- character()
for (i in seq_len(nrow(tc))) {
  m <- tc$method[i]
  if (m %in% names(grp)) lines <- c(lines, if (length(lines)) "\\addlinespace[2pt]",
                                    sprintf("\\multicolumn{7}{@{}l}{\\emph{%s}}\\\\", grp[[m]]))
  lines <- c(lines, sprintf("%s & %s & [%s, %s] & %d & %d & %s & %s \\\\", LAB[[m]],
    f3(tc$t1[i]), f3(tc$t1min[i]), f3(tc$t1max[i]), tc$rob05[i], tc$rob01[i], f3(tc$pw4[i]), f3(tc$pw8[i])))
}
writeLines(c("\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
  " & \\multicolumn{4}{c}{Type I error, $\\delta=0$ (20 cells)} & \\multicolumn{2}{c}{Power, $\\alpha=.05$}\\\\",
  "\\cmidrule(lr){2-5}\\cmidrule(l){6-7}",
  "Procedure & mean & [min, max] & robust & robust & $\\delta=4$ & $\\delta=8$\\\\",
  " & \\multicolumn{2}{c}{$\\alpha=.05$} & $\\alpha=.05$ & $\\alpha=.01$ & & \\\\", "\\midrule",
  lines, "\\bottomrule", "\\end{tabular}"), "tables/tab_core.tex")

## ---- Table: robustness design (n = 10, alpha = .05, H0) ----------------------
COND <- c(baseline = "Baseline (classical error)", sd_under = "Reported SD halved",
          sd_over = "Reported SD doubled", sd_hetero = "Heterogeneous SDs (5:1)",
          diff_var = "Differential variance (5:1)", diff_var_skew = "Differential, skewed errors",
          cluster_level = "Clusters, shared level", cluster_change = "Clusters, shared change",
          latent_skew = "Skewed latent values", latent_heavy = "Heavy-tailed latent values",
          near_zero = "Near zero ($\\mu_0=10$)",
          latent_skew_lo = "Skewed latent, $s/\\tau=0.1$",
          latent_heavy_lo = "Heavy-tailed latent, $s/\\tau=0.1$")
K5 <- c("erm", "fuzzy_rand", "ttest", "signflip", "midp", "yuen", "fe", "kh", "khboot")
HD <- c("Focal", "Sym.", "$t$", "Sign-flip", "mid-$p$", "Yuen", "FE", "KH", "KH-boot")
rb <- S %>% filter(design == "robust", delta == 0, alpha == .05)
cellfmt <- function(c5, c10) {
  fmt <- function(r) { s <- f3(r); if (r >= .025 && r <= .075) s else sprintf("\\textbf{%s}", s) }
  sprintf("%s\\,/\\,%s", fmt(c5), fmt(c10)) }
lines <- vapply(names(COND), function(cn) {
  v <- vapply(K5, function(m) {
    a <- rb$rate[rb$cond == cn & rb$method == m & rb$n == 5]
    b <- rb$rate[rb$cond == cn & rb$method == m & rb$n == 10]
    if (length(a) && length(b)) cellfmt(a, b) else "--" }, "")
  paste0(COND[[cn]], " & ", paste(v, collapse = " & "), " \\\\") }, "")
writeLines(c("\\begin{tabular}{@{}l*{9}{c}@{}}", "\\toprule",
  paste0("Condition & ", paste(HD, collapse = " & "), " \\\\"), "\\midrule",
  lines, "\\bottomrule", "\\end{tabular}"), "tables/tab_robust.tex")

## ---- Table: boundary truncation -----------------------------------------------
T <- read.csv("results/truncation.csv") %>% filter(design == "core", delta == 0)
tt <- sapply(c(.1, .5, 1, 2), function(r) sapply(c(4, 5, 6, 10, 20), function(n) {
  v <- T$trunc[T$n == n & T$ratio == r]; if (length(v)) v else NA }))
lines <- sprintf("%d & %s \\\\", c(4, 5, 6, 10, 20),
                 apply(tt, 1, function(z) paste(sprintf("%.0f\\%%", 100 * z), collapse = " & ")))
writeLines(c("\\begin{tabular}{@{}lcccc@{}}", "\\toprule",
  "$n$ & $s/\\tau=0.1$ & $0.5$ & $1$ & $2$ \\\\", "\\midrule", lines, "\\bottomrule",
  "\\end{tabular}"), "tables/tab_trunc.tex")
cat("tables written\n")
