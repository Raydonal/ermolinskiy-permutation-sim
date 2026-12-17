# =====================================================================
# sim/figures.R  --  the five manuscript figures (PDF + PNG preview)
# ---------------------------------------------------------------------
# Conventions: dot plots with the cell-level observations overlaid; each
# summary point is a mean with a 95% BCa interval (cells resampled for
# across-cell means; exact binomial BCa within a cell). No bar plots.
# Colour encodes method FAMILY only (three validated slots); method
# identity is carried by axis labels, so colour is never the sole code.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
suppressMessages({ library(ggplot2); library(dplyr) })
source("R/02_summaries.R")
LABELS <- c(erm = "Ermolinskiy (focal)", mcprop = "MC error propagation",
            fuzzy_rand = "Symmetric propagation, randomized",
            fuzzy_med = "Symmetric propagation, median p",
            ttest = "Paired t", signflip = "Sign-flip permutation",
            wilcox = "Wilcoxon, exact", midp = "Wilcoxon, mid-p",
            yuen = "Yuen, 20% trim", pboot = "Percentile bootstrap, trim",
            fe = "Inverse-variance, fixed effect", dl = "Random effects, DL (z)",
            kh = "Random effects, Knapp-Hartung",
            khboot = "Knapp-Hartung, restricted bootstrap")
FAM <- c(erm = "P", mcprop = "P", fuzzy_rand = "P", fuzzy_med = "P",
         ttest = "I", signflip = "I", wilcox = "I", midp = "I", yuen = "I", pboot = "I",
         fe = "V", dl = "V", kh = "V", khboot = "V")
FAM_LAB <- c(P = "Propagates the reported SD", I = "Ignores the reported SD",
             V = "Inverse-variance (uses the SD)")
FAM_COL <- c("Propagates the reported SD" = "#eb6834",
             "Ignores the reported SD" = "#2a78d6",
             "Inverse-variance (uses the SD)" = "#1baf7a")
ORDER <- names(LABELS)                     # display order, top to bottom

S <- read.csv("results/summary.csv", stringsAsFactors = FALSE)
S$family <- factor(FAM_LAB[FAM[S$method]], levels = FAM_LAB)
S$label  <- factor(LABELS[S$method], levels = rev(LABELS[ORDER]))

theme_set(theme_bw(base_size = 9) + theme(
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(linewidth = .25, colour = "grey92"),
  strip.background = element_rect(fill = "grey96", colour = NA),
  strip.text = element_text(face = "bold", size = 8),
  legend.position = "bottom", legend.location = "plot", legend.key.height = unit(8, "pt"),
  legend.margin = margin(t = -4)))
save_fig <- function(name, p, w, h) {
  dir.create("figures", showWarnings = FALSE)
  ggsave(sprintf("figures/%s.pdf", name), p, width = w, height = h, device = cairo_pdf)
  ggsave(sprintf("figures/%s.png", name), p, width = w, height = h, dpi = 200, bg = "white")
}
sqrt_x <- scale_x_sqrt(breaks = c(0, .01, .05, .15, .3, .5, .8),
                       labels = c("0", ".01", ".05", ".15", ".30", ".50", ".80"))
## mean across cells with a 95% BCa interval (cells are the observations)
cell_mean <- function(d, by) d %>% group_by(across(all_of(by))) %>%
  summarise(m = mean(rate), lo = bca_mean(rate)[["lo"]], hi = bca_mean(rate)[["hi"]],
            .groups = "drop")
bradley_band <- function(a) data.frame(alpha = a, xmin = .5 * a, xmax = 1.5 * a)
alab <- function(a) paste0('alpha == "', sub("^0", "", format(a)), '"')

core <- S %>% filter(design == "core")

## ---- Figure 1: calibration overview (core design, H0) --------------------
d1 <- core %>% filter(delta == 0) %>% mutate(alpha_f = factor(alab(alpha), alab(c(.05, .01))))
m1 <- cell_mean(d1, c("label", "family", "alpha_f"))
bb <- bradley_band(c(.05, .01)) %>% mutate(alpha_f = factor(alab(alpha), alab(c(.05, .01))))
f1 <- ggplot(d1, aes(rate, label)) +
  geom_rect(data = bb, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey88", alpha = .6) +
  geom_vline(data = bb, aes(xintercept = alpha), linetype = 2, linewidth = .3, colour = "grey30") +
  geom_point(aes(colour = family), position = position_jitter(height = .18, width = 0, seed = 1),
             size = 1, alpha = .45) +
  geom_errorbarh(data = m1, aes(y = label, xmin = lo, xmax = hi), inherit.aes = FALSE, height = 0, linewidth = .5) +
  geom_point(data = m1, aes(x = m, fill = family), shape = 21, size = 2.2, stroke = .4) +
  sqrt_x + scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_fill_manual(values = FAM_COL, guide = "none") +
  facet_wrap(~alpha_f, nrow = 1, scales = "free_x", labeller = label_parsed) +
  labs(x = "Achieved Type I error (square-root scale)", y = NULL)
save_fig("fig1_calibration", f1, 6.7, 4.2)

## ---- Figure 2: the mechanism -- response to measurement error ------------
keep2 <- c(ttest = "Paired t", erm = "Ermolinskiy (focal)", mcprop = "MC error propagation",
           fuzzy_rand = "Symmetric propagation, randomized")
d2 <- core %>% filter(delta == 0, alpha == .05, method %in% names(keep2)) %>%
  mutate(series = factor(keep2[method], keep2))
f2 <- ggplot(d2, aes(ratio, rate, colour = series, shape = series, linetype = series)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = .025, ymax = .075, fill = "grey88", alpha = .6) +
  geom_hline(yintercept = .05, linetype = 2, linewidth = .3, colour = "grey30") +
  geom_line(linewidth = .5) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = .35, linetype = 1) +
  geom_point(size = 1.8, fill = "white") +
  scale_x_continuous(trans = "log2", breaks = c(.1, .5, 1, 2), labels = c("0.1", "0.5", "1", "2")) +
  scale_colour_manual(values = c("#2a78d6", "#eb6834", "#eb6834", "#4a3aa7"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 0, 18), name = NULL) +
  scale_linetype_manual(values = c(1, 1, 2, 1), name = NULL) +
  facet_wrap(~n, nrow = 1, labeller = labeller(n = function(x) paste0("n = ", x))) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = expression("Measurement-error ratio " * s/tau * " (log scale)"),
       y = expression("Type I error at " * alpha * " = .05"))
save_fig("fig2_mechanism", f2, 6.7, 2.8)

## ---- Figure 3: level and power side by side ---------------------------------
d3 <- core %>% filter(alpha == .05) %>%
  mutate(panel = factor(ifelse(delta == 0, "Type~I~error~(delta == 0)",
                               paste0("Power~(delta == ", delta, ")")),
                        c("Type~I~error~(delta == 0)", "Power~(delta == 4)", "Power~(delta == 8)")))
m3 <- cell_mean(d3, c("label", "family", "panel"))
bb3 <- data.frame(panel = factor("Type~I~error~(delta == 0)", levels(d3$panel)))
f3 <- ggplot(d3, aes(rate, label)) +
  geom_rect(data = bb3, aes(xmin = .025, xmax = .075, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey88", alpha = .6) +
  geom_point(aes(colour = family), position = position_jitter(height = .18, width = 0, seed = 2),
             size = .9, alpha = .4) +
  geom_errorbarh(data = m3, aes(y = label, xmin = lo, xmax = hi), inherit.aes = FALSE, height = 0, linewidth = .5) +
  geom_point(data = m3, aes(x = m, fill = family), shape = 21, size = 2.1, stroke = .4) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_fill_manual(values = FAM_COL, guide = "none") +
  scale_x_continuous(breaks = c(0, .25, .5, .75), labels = c("0", ".25", ".50", ".75")) +
  facet_wrap(~panel, nrow = 1, scales = "free_x", labeller = label_parsed) +
  theme(panel.spacing.x = unit(10, "pt")) +
  labs(x = expression("Rejection rate at " * alpha * " = .05 (each small point is one design cell)"), y = NULL)
save_fig("fig3_level_power", f3, 6.7, 4.2)

## ---- Figure 4: granularity of exact reference distributions ---------------
nn <- 4:12
g4 <- rbind(
  data.frame(n = nn, floor = 2 / 2^nn, series = "Sign-flip / Wilcoxon, exact"),
  data.frame(n = nn, floor = 1 / 2^nn, series = "Wilcoxon, mid-p"))
obs <- read.csv("results/erm_floor.csv") %>%        # written by summarise.R
  filter(n <= 5) %>%                         # exact enumeration only (n >= 6 is sampled)
  transmute(n, floor = min_p_erm) %>%
  mutate(series = "Ermolinskiy, smallest observed p (exact grid)")
g4 <- rbind(g4, obs) %>% mutate(series = factor(series, c("Sign-flip / Wilcoxon, exact",
                                                        "Wilcoxon, mid-p",
                                                        "Ermolinskiy, smallest observed p (exact grid)")))
f4 <- ggplot(g4, aes(n, floor, colour = series, shape = series, linetype = series)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = .05, ymax = Inf, fill = "#f6d7c7", alpha = .5) +
  annotate("text", x = 12, y = .2, label = 'cannot~reject~at~alpha == ".05"', parse = TRUE, hjust = 1, size = 2.8) +
  geom_hline(yintercept = c(.05, .01), linetype = c(2, 3), linewidth = .3, colour = "grey30") +
  geom_line(linewidth = .5) + geom_point(size = 1.8) +
  scale_y_log10(breaks = c(1e-5, 1e-4, .001, .01, .05, .1, .5),
                labels = c("1e-5", "1e-4", ".001", ".01", ".05", ".10", ".50")) +
  scale_x_continuous(breaks = 4:12) +
  scale_colour_manual(values = c("#2a78d6", "#2a78d6", "#eb6834"), name = NULL) +
  scale_shape_manual(values = c(16, 2, 17), name = NULL) +
  scale_linetype_manual(values = c(1, 2, 1), name = NULL) +
  guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Number of pairs, n", y = "Smallest attainable two-sided p (log scale)")
save_fig("fig4_granularity", f4, 4.6, 3.4)

## ---- Figure 5: robustness to violated assumptions --------------------------
COND <- c(baseline = "Baseline (classical error)", sd_under = "Reported SD halved",
          sd_over = "Reported SD doubled", sd_hetero = "Heterogeneous SDs (5:1)",
          diff_var = "Differential error variance (5:1)",
          diff_var_skew = "Differential + skewed errors",
          cluster_level = "Clustered pairs, shared level",
          cluster_change = "Clustered pairs, shared change",
          latent_skew = "Skewed latent values", latent_heavy = "Heavy-tailed latent values",
          near_zero = "Data near zero (mean 10)",
          latent_skew_lo = "Skewed latent, s/\u03c4 = 0.1",
          latent_heavy_lo = "Heavy-tailed latent, s/\u03c4 = 0.1")
keep5 <- c("erm", "fuzzy_rand", "ttest", "signflip", "midp", "yuen", "fe", "kh", "khboot")
SHORT5 <- c(erm = "Ermolinskiy (focal)", fuzzy_rand = "Symmetric, randomized", ttest = "Paired t",
            signflip = "Sign-flip", midp = "Wilcoxon mid-p", yuen = "Yuen", fe = "Fixed effect",
            kh = "Knapp-Hartung", khboot = "KH, restricted bootstrap")
d5 <- S %>% filter(design == "robust", delta == 0, alpha == .05, method %in% keep5) %>%
  mutate(cond_f = factor(COND[cond], rev(COND)),
         meth = factor(SHORT5[method], SHORT5[keep5]), n_f = factor(paste0("n = ", n), c("n = 5", "n = 10")))
f5 <- ggplot(d5, aes(rate, cond_f, colour = family, shape = n_f)) +
  annotate("rect", xmin = .025, xmax = .075, ymin = -Inf, ymax = Inf, fill = "grey88", alpha = .6) +
  geom_vline(xintercept = .05, linetype = 2, linewidth = .3, colour = "grey30") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .35,
                 position = position_dodge(width = .55)) +
  geom_point(size = 1.6, position = position_dodge(width = .55)) +
  scale_x_sqrt(breaks = c(0, .01, .05, .15, .3, .5, .8), labels = c("0", ".01", ".05", ".15", ".30", ".50", ".80")) +
  scale_colour_manual(values = FAM_COL, name = NULL) +
  scale_shape_manual(values = c(1, 16), name = NULL) +
  facet_wrap(~meth, ncol = 3) +
  guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(nrow = 1, order = 2)) +
  theme(legend.box = "vertical") +
  labs(x = expression("Type I error at " * alpha * " = .05 (square-root scale)"), y = NULL)
save_fig("fig5_robustness", f5, 6.9, 7.2)
cat("figures written\n")
