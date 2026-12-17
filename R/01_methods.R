# =====================================================================
# R/01_methods.R  --  the 13 procedures evaluated (one interface)
# ---------------------------------------------------------------------
# Every function takes (x, sx, y, sy): observed pre/post values and the
# REPORTED measurement SDs, and returns a two-sided p-value. The fuzzy
# procedure returns three summaries (see below). All are vectorised where
# it matters for speed.
#
#   family          key          procedure
#   focal           erm          Ermolinskiy 3-point SD permutation
#   error-propag.   mcprop       Monte Carlo error propagation into the null
#                   fuzzy        symmetric propagation (fuzzy p-value)
#   classical       ttest        paired t
#                   signflip     exact sign-flip permutation (the ablation)
#                   wilcox       exact Wilcoxon signed-rank
#                   midp         Wilcoxon signed-rank, mid-p
#   robust          yuen         Yuen dependent-samples trimmed means
#                   pboot        percentile bootstrap, 20% trimmed mean of d
#   inverse-var.    fe           fixed effect ("subject = study")
#                   dl           random effects, DerSimonian-Laird, z
#                   kh           random effects, DL + Knapp-Hartung, t
#                   khboot       KH statistic, null-restricted parametric
#                                bootstrap (new; addresses the tau^2
#                                boundary concern)
# =====================================================================

suppressMessages(library(Rcpp))
.src <- function(f) {
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
  file.path(here, "..", "src", f)
}
sourceCpp(.src("ermolinskiy_permu_test_SD.cpp"))   # author's code (stests)
sourceCpp(.src("tierB_bootstraps.cpp"))            # pbtrim_cpp (WRS2 port)

TOL <- 1e-10                                       # ties in |T*| >= |T|

## ---- sign-flip sets: exact (n <= 12) or Monte Carlo ------------------------
.flips <- new.env()
flip_set <- function(n) {
  key <- as.character(n)
  if (is.null(.flips[[key]]))
    .flips[[key]] <- t(as.matrix(expand.grid(rep(list(c(-1, 1)), n),
                                             KEEP.OUT.ATTRS = FALSE)))
  .flips[[key]]
}
EXACT_MAX <- 12L; K_MC <- 9999L

## p-values for the columns of D (n x B) with the sign-flip mean statistic
sf_pvals <- function(D, K = K_MC) {
  n <- nrow(D); t0 <- abs(colMeans(D))
  if (n <= EXACT_MAX) {
    tn <- abs(crossprod(flip_set(n), D)) / n           # identity included
    colMeans(tn >= rep(t0, each = nrow(tn)) - TOL)
  } else {
    F <- matrix(sample(c(-1, 1), n * K, TRUE), n, K)
    tn <- abs(crossprod(F, D)) / n
    (1 + colSums(tn >= rep(t0, each = K) - TOL)) / (K + 1)
  }
}

## ---- focal and error-propagation family ------------------------------------
p_erm <- function(x, sx, y, sy)
  if (length(x) <= 5) {
    permu_test_SD_cpp(x, sx, y, sy, alt_code = 0L, standard_convention = TRUE)$p.value
  } else {
    permu_test_SD_mc_cpp(x, sx, y, sy, alt_code = 0L, n_sim = 20000L)$p.value
  }

p_mcprop <- function(x, sx, y, sy, B = 2000L) {
  n <- length(x); T0 <- mean(y / x * 100 - 100)
  Xp <- matrix(rnorm(n * B, x, sx), n, B); Yp <- matrix(rnorm(n * B, y, sy), n, B)
  Fl <- matrix(sample(c(-1, 1), n * B, TRUE), n, B)
  tn <- 100 * colMeans(Fl * (Yp - Xp) / Xp)
  (1 + sum(abs(tn) >= abs(T0) - TOL)) / (B + 1)
}

## Symmetric propagation: perturb the DATA (not only the null), draw B
## plausible error-free data sets x* ~ N(x, sx^2), y* ~ N(y, sy^2), and
## compute a valid sign-flip p-value on each. Summaries:
##   pi05, pi01 : fraction of realisations with p <= alpha. Its mean over
##                replications is the size of the randomised rule
##                "reject with probability pi_alpha", which is <= alpha
##                because every component p-value is valid.
##   pmed       : median p; the non-randomised rule rejects if pmed <= alpha
##                (equivalently pi_alpha >= 1/2).
p_fuzzy <- function(x, sx, y, sy, B = 200L) {
  n <- length(x)
  D <- matrix(rnorm(n * B, y, sy) - rnorm(n * B, x, sx), n, B)
  pb <- sf_pvals(D, K = 1999L)
  c(pi05 = mean(pb <= .05), pi01 = mean(pb <= .01), pmed = median(pb))
}

## ---- classical ---------------------------------------------------------------
p_ttest <- function(x, sx, y, sy) {
  d <- y - x; n <- length(d)
  2 * pt(-abs(mean(d) / (sd(d) / sqrt(n))), n - 1)
}
p_signflip <- function(x, sx, y, sy) sf_pvals(matrix(y - x))
.W <- function(d) sum(rank(abs(d))[d > 0])
p_wilcox <- function(x, sx, y, sy) {           # = wilcox.test(exact = TRUE)
  d <- y - x; n <- length(d); w <- .W(d)
  min(1, 2 * min(psignrank(w, n), psignrank(w - 1, n, lower.tail = FALSE)))
}
p_midp <- function(x, sx, y, sy) {
  d <- y - x; n <- length(d); w <- .W(d); h <- 0.5 * dsignrank(w, n)
  min(1, 2 * min(psignrank(w, n) - h, psignrank(w, n, lower.tail = FALSE) + h))
}

## ---- robust ------------------------------------------------------------------
## Yuen (1974) for dependent groups, as WRS2::yuend: trimmed means of x and
## y, Winsorised variances and covariance, t on h - 1 df.
.wins <- function(z, g) { s <- sort(z); n <- length(z)
  pmin(pmax(z, s[g + 1]), s[n - g]) }
p_yuen <- function(x, sx, y, sy, tr = 0.2) {
  n <- length(x); g <- floor(tr * n); h <- n - 2 * g
  xw <- .wins(x, g); yw <- .wins(y, g)
  q <- (n - 1) * (var(xw) + var(yw) - 2 * cov(xw, yw))
  se <- sqrt(q / (h * (h - 1)))
  2 * pt(-abs((mean(x, trim = tr) - mean(y, trim = tr)) / se), h - 1)
}
p_pboot <- function(x, sx, y, sy) pbtrim_cpp(y - x, tr = 0.2, nboot = 599L)

## ---- inverse-variance family -------------------------------------------------
.dl_tau2 <- function(d, w) {
  mu <- sum(w * d) / sum(w); Q <- sum(w * (d - mu)^2)
  max(0, (Q - (length(d) - 1)) / (sum(w) - sum(w^2) / sum(w)))
}
p_fe <- function(x, sx, y, sy) {
  d <- y - x; w <- 1 / (sx^2 + sy^2)
  2 * pnorm(-abs(sum(w * d) / sqrt(sum(w))))
}
p_dl <- function(x, sx, y, sy) {
  d <- y - x; v <- sx^2 + sy^2; w <- 1 / (v + .dl_tau2(d, 1 / v))
  2 * pnorm(-abs(sum(w * d) / sqrt(sum(w))))
}
kh_t <- function(d, v) {
  w <- 1 / (v + .dl_tau2(d, 1 / v)); mu <- sum(w * d) / sum(w)
  mu / sqrt(sum(w * (d - mu)^2) / ((length(d) - 1) * sum(w)))
}
p_kh <- function(x, sx, y, sy) {
  d <- y - x; 2 * pt(-abs(kh_t(d, sx^2 + sy^2)), length(d) - 1)
}
## Null-restricted parametric bootstrap of the KH statistic. tau^2 is
## estimated with mu FIXED at 0 (H0 imposed; truncated at the boundary
## 0), data are regenerated from the fitted null model, and the full KH
## procedure -- including its own boundary-truncated DL step -- is
## re-applied to every bootstrap sample. The reference distribution thus
## carries the boundary behaviour of tau-hat^2 instead of assuming t_{n-1}.
p_khboot <- function(x, sx, y, sy, B = 499L) {
  d <- y - x; n <- length(d); v <- sx^2 + sy^2; w <- 1 / v
  t_obs <- kh_t(d, v)
  tau2_0 <- max(0, (sum(w * d^2) - n) / sum(w))          # E[Q0] = n + tau2 sum(w)
  D <- matrix(rnorm(n * B, 0, sqrt(v + tau2_0)), n, B)
  mu_fe <- colSums(w * D) / sum(w)
  Q <- colSums(w * (D - rep(mu_fe, each = n))^2)
  t2 <- pmax(0, (Q - (n - 1)) / (sum(w) - sum(w^2) / sum(w)))
  W <- matrix(1 / (v + rep(t2, each = n)), n, B)
  mu <- colSums(W * D) / colSums(W)
  se <- sqrt(colSums(W * (D - rep(mu, each = n))^2) / ((n - 1) * colSums(W)))
  (1 + sum(abs(mu / se) >= abs(t_obs) - TOL)) / (B + 1)
}

## Boundary diagnostic recorded alongside the tests: is DL tau-hat^2 = 0?
trunc_dl <- function(x, sx, y, sy) {
  v <- sx^2 + sy^2; as.numeric(.dl_tau2(y - x, 1 / v) == 0)
}

## ---- registry -----------------------------------------------------------------
METHODS <- list(erm = p_erm, mcprop = p_mcprop, ttest = p_ttest,
                signflip = p_signflip, wilcox = p_wilcox, midp = p_midp,
                yuen = p_yuen, pboot = p_pboot, fe = p_fe, dl = p_dl,
                kh = p_kh, khboot = p_khboot)
## output columns of one replicate (fuzzy contributes three)
COLS <- c(names(METHODS), "fuzzy_pi05", "fuzzy_pi01", "fuzzy_med", "trunc")

run_one <- function(dat) {
  p <- vapply(METHODS, function(f) f(dat$x, dat$sx, dat$y, dat$sy), numeric(1))
  c(p, setNames(p_fuzzy(dat$x, dat$sx, dat$y, dat$sy), c("fuzzy_pi05", "fuzzy_pi01", "fuzzy_med")),
    trunc = trunc_dl(dat$x, dat$sx, dat$y, dat$sy))
}

LABELS <- c(erm = "Ermolinskiy (focal)", mcprop = "MC error propagation",
            fuzzy_rand = "Symmetric propagation (randomised)",
            fuzzy_med = "Symmetric propagation (median p)",
            ttest = "Paired t", signflip = "Sign-flip permutation",
            wilcox = "Wilcoxon (exact)", midp = "Wilcoxon (mid-p)",
            yuen = "Yuen (20% trim)", pboot = "Percentile bootstrap (trim)",
            fe = "Inverse-variance, FE", dl = "Random effects, DL (z)",
            kh = "Random effects, Knapp-Hartung",
            khboot = "Knapp-Hartung, restricted bootstrap")
FAMILY <- c(erm = "SD-aware: propagation", mcprop = "SD-aware: propagation",
            fuzzy_rand = "SD-aware: propagation", fuzzy_med = "SD-aware: propagation",
            ttest = "Ignores SD", signflip = "Ignores SD", wilcox = "Ignores SD",
            midp = "Ignores SD", yuen = "Ignores SD", pboot = "Ignores SD",
            fe = "SD-aware: inverse variance", dl = "SD-aware: inverse variance",
            kh = "SD-aware: inverse variance", khboot = "SD-aware: inverse variance")
