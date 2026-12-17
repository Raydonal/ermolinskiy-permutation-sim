# =====================================================================
# R/02_summaries.R  --  rejection rates with 95% BCa intervals
# ---------------------------------------------------------------------
# For a rejection rate p-hat = k/N the nonparametric bootstrap
# distribution of the mean of N Bernoulli indicators is exactly
# Binomial(N, p-hat)/N, so the BCa interval (Efron 1987) is computed
# from that distribution directly, with no resampling error:
#   z0 = Phi^{-1}( P*(theta* < p-hat) )
#   a  = sum(u^3) / (6 (sum u^2)^{3/2}),  u_i = x_i - p-hat
#        (empirical influence values of the mean)
#   limits = Binomial quantiles at Phi(z0 + (z0 + z_q)/(1 - a (z0 + z_q)))
# When p-hat is 0 or 1 the bootstrap distribution is degenerate and BCa
# is undefined; the exact Clopper-Pearson (1934) interval is used instead
# and flagged. For non-binary columns (the randomised fuzzy rule) BCa is
# computed by ordinary resampling with boot::boot (R = 4999).
# =====================================================================

bca_prop <- function(k, N, level = 0.95) {
  if (k == 0 || k == N) {
    ci <- binom.test(k, N, conf.level = level)$conf.int
    return(c(lo = ci[1], hi = ci[2], type = 0))          # 0 = Clopper-Pearson
  }
  p  <- k / N
  z0 <- qnorm(pbinom(k - 1, N, p))                       # P*(K* < k)
  u3 <- k * (1 - p)^3 + (N - k) * (-p)^3                 # sum of u^3
  u2 <- k * (1 - p)^2 + (N - k) * p^2                    # sum of u^2
  a  <- u3 / (6 * u2^1.5)
  zq <- qnorm(c((1 - level) / 2, (1 + level) / 2))
  adj <- pnorm(z0 + (z0 + zq) / (1 - a * (z0 + zq)))
  c(lo = qbinom(adj[1], N, p) / N, hi = qbinom(adj[2], N, p) / N, type = 1)
}

## BCa for a mean of arbitrary values: resampled bootstrap distribution,
## acceleration from the exact influence values of the mean (u_i = z_i - zbar).
## (boot::boot.ci estimates the influence values by regression over an
## R x N frequency array, which is needlessly slow for N = 5000.)
bca_mean <- function(z, R = 4999L, level = 0.95) {
  z <- z[!is.na(z)]; N <- length(z); t0 <- mean(z)
  if (length(unique(z)) < 2) return(c(lo = t0, hi = t0, type = 2))
  tb <- vapply(seq_len(R), function(r) mean(z[sample.int(N, N, TRUE)]), numeric(1))
  u <- z - t0; a <- sum(u^3) / (6 * sum(u^2)^1.5)
  b <- mean(tb < t0)
  if (b <= 0 || b >= 1) {                                  # percentile fallback
    q <- quantile(tb, c((1 - level) / 2, (1 + level) / 2), names = FALSE)
    return(c(lo = q[1], hi = q[2], type = 3))
  }
  z0 <- qnorm(b); zq <- qnorm(c((1 - level) / 2, (1 + level) / 2))
  adj <- pnorm(z0 + (z0 + zq) / (1 - a * (z0 + zq)))
  q <- quantile(tb, adj, names = FALSE, type = 6)
  c(lo = q[1], hi = q[2], type = 1)
}

## Bradley's (1978) liberal criterion: robust if 0.5 alpha <= rate <= 1.5 alpha
bradley <- function(rate, alpha)
  ifelse(rate < 0.5 * alpha, "conservative",
         ifelse(rate > 1.5 * alpha, "liberal", "robust"))
