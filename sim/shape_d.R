# =====================================================================
# sim/shape_d.R  --  exact skewness and kurtosis of the observed change
# d = (T_post - T_pre) + (e_2 - e_1) under the latent non-normal
# conditions, by error ratio s/tau (supports the v3 conditions
# latent_skew_lo and latent_heavy_lo). Closed form, no simulation:
# T_post - T_pre = a Z1 + b Z2 with a = tau (rho - 1), b = tau sqrt(1 - rho^2),
# Z standardised g-and-h; cumulants add over independent terms and the
# normal errors add variance 2 s^2 only.
# Writes results/shape_d.csv.
# =====================================================================
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
setwd(file.path(here, ".."))
source("R/00_dgm.R")

## standardised third and fourth cumulants of the latent deviates
cum_skew <- function(g = .G) {                 # W = (exp(gZ) - 1)/g
  raw <- function(k) sum(choose(k, 0:k) * (-1)^(k - 0:k) * exp((0:k)^2 * g^2 / 2)) / g^k
  m <- raw(1); v <- raw(2) - m^2
  mu3 <- raw(3) - 3 * m * raw(2) + 2 * m^3
  mu4 <- raw(4) - 4 * m * raw(3) + 6 * m^2 * raw(2) - 3 * m^4
  c(k3 = mu3 / v^1.5, k4 = mu4 / v^2 - 3)
}
cum_heavy <- function(h = .H)                  # W = Z exp(h Z^2 / 2)
  c(k3 = 0, k4 = 3 * (1 - 2 * h)^3 / (1 - 4 * h)^2.5 - 3)

a <- TAU * (RHO - 1); b <- TAU * sqrt(1 - RHO^2)
res <- do.call(rbind, lapply(c("skew", "heavy"), function(dist) {
  k <- if (dist == "skew") cum_skew() else cum_heavy()
  do.call(rbind, lapply(c(0, 0.1, 0.5, 1, 2), function(r) {
    v <- a^2 + b^2 + 2 * (r * TAU)^2
    data.frame(dist = dist, ratio = r,
               skew = k[["k3"]] * (a^3 + b^3) / v^1.5,
               kurt = 3 + k[["k4"]] * (a^4 + b^4) / v^2,
               error_share = 2 * (r * TAU)^2 / v)
  }))
}))
write.csv(res, "results/shape_d.csv", row.names = FALSE)
print(res, digits = 3)
