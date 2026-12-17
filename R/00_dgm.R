# =====================================================================
# R/00_dgm.R  --  data-generating mechanism (one function for every cell)
# ---------------------------------------------------------------------
# Notation (identical to Table 1 of the manuscript):
#   n                 number of pairs (subjects), i = 1..n
#   T_pre,i, T_post,i latent (error-free) values
#   mu0, delta        baseline mean; latent treatment effect (H0: delta = 0)
#   tau, rho          latent between-subject SD; corr(T_pre, T_post)
#   tau_d             SD of the latent change, tau * sqrt(2 (1 - rho))
#   s_pre,i, s_post,i TRUE measurement-error SDs of x_i and y_i
#   e_1i, e_2i        measurement errors, mean 0, SDs s_pre,i and s_post,i
#   x_i, y_i          observed values: x = T_pre + e_1, y = T_post + e_2
#   d_i = y_i - x_i   observed change
#   shat_pre,i, shat_post,i  REPORTED SDs handed to SD-aware methods
#   s                 nominal error SD; the design factor is s / tau
#
# Classical error (the core design): e_1i, e_2i ~ N(0, s^2) independent of
# everything, s_pre,i = s_post,i = s, reported SDs equal to the true SDs.
# Each robustness condition relaxes exactly one of these (see make_grid()).
# =====================================================================

MU0 <- 100; TAU <- 10; RHO <- 0.6
TAU_D <- TAU * sqrt(2 * (1 - RHO))          # 8.944

## ---- standardised latent deviates (mean 0, variance 1) ----------------
# g-and-h (Hoaglin 1985). Moments in closed form, so no simulation-based
# standardisation (which would consume random numbers) is needed.
#   skew : g = 0.5, h = 0   W = (exp(gZ) - 1) / g
#   heavy: g = 0,   h = 0.2 W = Z exp(h Z^2 / 2);  E W^2 = (1 - 2h)^(-3/2)
# h = 0.2 is used rather than 0.5 because the g-and-h variance is
# infinite for h >= 0.5, so an h = 0.5 variable cannot be standardised.
.G <- 0.5
.SKEW_MEAN <- (exp(.G^2 / 2) - 1) / .G
.SKEW_SD   <- sqrt((exp(2 * .G^2) - 2 * exp(.G^2 / 2) + 1) / .G^2 - .SKEW_MEAN^2)
.H <- 0.2
.HEAVY_SD  <- (1 - 2 * .H)^(-3 / 4)

rlatent <- function(n, dist) switch(dist,
  normal = rnorm(n),
  skew   = ((exp(.G * rnorm(n)) - 1) / .G - .SKEW_MEAN) / .SKEW_SD,
  heavy  = { z <- rnorm(n); z * exp(.H * z^2 / 2) / .HEAVY_SD },
  stop("unknown latent distribution: ", dist))

## ---- measurement errors (mean 0, SD = sd) -----------------------------
rerror <- function(n, sd, law) switch(law,
  normal = rnorm(n, 0, sd),
  skew   = sd * (rexp(n) - 1),               # right-skewed, mean 0, sd 1
  stop("unknown error law: ", law))

## ---- per-subject SD profile at matched mean error variance ------------
sd_profile <- function(n, het) {
  if (het == 1) return(rep(1, n))
  u <- seq(1, het, length.out = n)
  u / sqrt(mean(u^2))                         # mean(u^2) == 1
}

## ---- one data set -------------------------------------------------------
gen_one <- function(cell) {
  n <- cell$n
  z1 <- rlatent(n, cell$dist); z2 <- rlatent(n, cell$dist)
  t_pre  <- cell$mu0 + TAU * z1
  t_post <- cell$mu0 + cell$delta + TAU * (RHO * z1 + sqrt(1 - RHO^2) * z2)

  s <- cell$ratio * TAU
  ## sampling plan: pairs of subjects in clusters of size 2
  if (cell$clus != "none") {
    k <- rep(seq_len(ceiling(n / 2)), each = 2)[seq_len(n)]
    if (cell$clus == "level") {               # shared level: cancels in d
      L <- rnorm(max(k), 0, TAU)[k]
      t_pre <- t_pre + L; t_post <- t_post + L
    } else {                                  # shared change: ICC(d) = .5
      C <- rnorm(max(k), 0, sqrt(TAU_D^2 + 2 * s^2))[k]
      t_post <- t_post + C
    }
  }
  ## error SDs: heterogeneity across subjects (het) and differential
  ## between occasions (diffr = s_post / s_pre), both at matched mean
  ## error variance so that only the shape of the error changes.
  u      <- sd_profile(n, cell$het)
  s_pre  <- s * u * sqrt(2 / (1 + cell$diffr^2))
  s_post <- cell$diffr * s_pre
  list(x = t_pre  + rerror(n, s_pre,  cell$err),
       y = t_post + rerror(n, s_post, cell$err),
       sx = cell$cmis * s_pre,                # reported SDs
       sy = cell$cmis * s_post)
}

## ---- the two designs ----------------------------------------------------
# core  : classical error; n x s/tau x delta, 5 x 4 x 3 = 60 cells.
# robust: one assumption relaxed at a time, n in {5, 10}, s/tau = 1 (0.1 for the two *_lo conditions),
#         delta in {0, 8}; 13 conditions x 2 x 2 = 52 cells.
BASE <- list(mu0 = MU0, dist = "normal", err = "normal", diffr = 1,
             het = 1, cmis = 1, clus = "none")

make_grid <- function(design) {
  if (design == "core") {
    g <- expand.grid(n = c(4L, 5L, 6L, 10L, 20L), ratio = c(0.1, 0.5, 1, 2),
                     delta = c(0, 4, 8), KEEP.OUT.ATTRS = FALSE)
    g <- cbind(g, as.data.frame(BASE, stringsAsFactors = FALSE),
               cond = "baseline", stringsAsFactors = FALSE)
  } else if (design == "robust") {
    conds <- list(
      baseline        = list(),
      sd_under        = list(cmis = 0.5),
      sd_over         = list(cmis = 2),
      sd_hetero       = list(het = 5),
      diff_var        = list(diffr = 5),
      diff_var_skew   = list(diffr = 5, err = "skew"),
      cluster_level   = list(clus = "level"),
      cluster_change  = list(clus = "change"),
      latent_skew     = list(dist = "skew"),
      latent_heavy    = list(dist = "heavy"),
      near_zero       = list(mu0 = 10),
      ## v3: the latent-shape conditions repeated at s/tau = 0.1. At
      ## s/tau = 1 normal measurement error carries 71% of Var(d), so the
      ## changes are close to normal (skewness .17, kurtosis 3.3-4.8);
      ## at s/tau = 0.1 they keep the latent shape (skewness 1.06,
      ## kurtosis 6.8-24.5; see sim/shape_d.R). Appended last, so ids and seeds of cells 1-44
      ## are unchanged.
      latent_skew_lo  = list(dist = "skew",  ratio = 0.1),
      latent_heavy_lo = list(dist = "heavy", ratio = 0.1))
    g <- do.call(rbind, lapply(names(conds), function(cn) {
      b <- modifyList(BASE, conds[[cn]])
      r <- if (is.null(b$ratio)) 1 else b$ratio; b$ratio <- NULL
      e <- expand.grid(n = c(5L, 10L), ratio = r, delta = c(0, 8),
                       KEEP.OUT.ATTRS = FALSE)
      cbind(e, as.data.frame(b, stringsAsFactors = FALSE), cond = cn,
            stringsAsFactors = FALSE)
    }))
  } else stop("design must be 'core' or 'robust'")
  g$design <- design
  g$id <- seq_len(nrow(g))
  g
}
