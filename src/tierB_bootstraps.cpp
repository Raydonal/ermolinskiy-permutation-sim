// =====================================================================
// src/tierB_bootstraps.cpp
// ---------------------------------------------------------------------
// C++ versions of bootstrap procedures on robust estimators. Only
// pbtrim_cpp (percentile bootstrap on the 20% trimmed mean of d) is used
// in the simulation; the other routines are kept for reference.
// pbtrim_cpp applies the p-value rule of WRS2::onesampb to the trimmed
// mean, as Wilcox's trimpb does; WRS2::onesampb itself offers only the
// one-step, MOM and median estimators. Resampling uses R's RNG
// (unif_rand), so results follow set.seed().
//
// Validation: checks/validate.R, check 9, reproduces pbtrim_cpp exactly
// with an R reference that draws the same resamples.
//
// Definitions follow Wilcox as implemented in WRS2:
//   tmean(x, tr)   R's mean(x, trim = tr)
//   winvar(x, tr)  variance of the Winsorized sample, cut points
//                  ibot = floor(tr*n)+1, itop = n-ibot+1 (1-based)
//   trimse(x, tr)  sqrt(winvar(x,tr)) / ((1-2*tr) * sqrt(n))
//   onestep(x)     median(x) + mad(x) * A/B, with
//                  y = (x - median(x))/mad(x),
//                  A = sum of Huber psi(y, 1.28),
//                  B = #{|y| <= 1.28}
//   mad(x)         1.4826 * median(|x - median(x)|)
// =====================================================================

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// ---- helpers --------------------------------------------------------
static double med_sorted(std::vector<double>& v) {
  const int n = v.size();
  std::sort(v.begin(), v.end());
  return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// R's mean(x, trim = tr): drop floor(n*tr) from each tail of the
// sorted sample and average the remainder.
static double tmean_cpp(std::vector<double> v, double tr) {
  const int n = v.size();
  std::sort(v.begin(), v.end());
  const int g = (int)std::floor(n * tr);
  double s = 0.0;
  for (int i = g; i < n - g; ++i) s += v[i];
  return s / (double)(n - 2 * g);
}

// Winsorized variance, exactly as WRS2::winvar.
static double winvar_cpp(std::vector<double> v, double tr) {
  const int n = v.size();
  std::vector<double> y(v);
  std::sort(y.begin(), y.end());
  const int ibot = (int)std::floor(tr * n);      // 0-based index
  const int itop = n - ibot - 1;
  const double xbot = y[ibot], xtop = y[itop];
  double m = 0.0;
  for (int i = 0; i < n; ++i) {
    if (y[i] <= xbot) y[i] = xbot;
    if (y[i] >= xtop) y[i] = xtop;
    m += y[i];
  }
  m /= n;
  double ss = 0.0;
  for (int i = 0; i < n; ++i) ss += (y[i] - m) * (y[i] - m);
  return ss / (double)(n - 1);                   // var() uses n-1
}

static double trimse_cpp(const std::vector<double>& v, double tr) {
  const int n = v.size();
  return std::sqrt(winvar_cpp(v, tr)) / ((1.0 - 2.0 * tr) * std::sqrt((double)n));
}

// One-step M-estimator with Huber's psi, as WRS2::onestep.
// If mad(x) == 0 the WRS2 version divides by zero; a bootstrap
// resample of a tiny sample can be constant enough for that to happen,
// so we fall back to the median (documented in the manuscript).
static double onestep_cpp(std::vector<double> v, double bend = 1.28) {
  const int n = v.size();
  std::vector<double> tmp(v);
  const double med = med_sorted(tmp);
  std::vector<double> ad(n);
  for (int i = 0; i < n; ++i) ad[i] = std::fabs(v[i] - med);
  const double madn = 1.4826 * med_sorted(ad);
  if (madn <= 0.0) return med;
  double A = 0.0; int B = 0;
  for (int i = 0; i < n; ++i) {
    const double y = (v[i] - med) / madn;
    if (std::fabs(y) <= bend) { A += y; ++B; }
    else A += (y > 0 ? bend : -bend);
  }
  if (B == 0) return med;
  return med + madn * A / (double)B;
}

// ---- exported point estimators (for the validation script) ----------
// [[Rcpp::export]]
double tmean_r(NumericVector x, double tr = 0.2) {
  return tmean_cpp(as< std::vector<double> >(x), tr);
}
// [[Rcpp::export]]
double winvar_r(NumericVector x, double tr = 0.2) {
  return winvar_cpp(as< std::vector<double> >(x), tr);
}
// [[Rcpp::export]]
double trimse_r(NumericVector x, double tr = 0.2) {
  return trimse_cpp(as< std::vector<double> >(x), tr);
}
// [[Rcpp::export]]
double onestep_r(NumericVector x) {
  return onestep_cpp(as< std::vector<double> >(x));
}

// ---- (B2) bootstrap-t on the trimmed mean: WRS2::trimcibt -----------
// p = (#{|test| <= |tval|}) / nboot, where tval are the studentised
// bootstrap statistics computed on the mean-centred sample.
// [[Rcpp::export]]
double trimcibt_cpp(NumericVector x, double tr = 0.2, int nboot = 599) {
  const int n = x.size();
  std::vector<double> v = as< std::vector<double> >(x);
  const double est = tmean_cpp(v, tr);
  const double se  = trimse_cpp(v, tr);
  if (se <= 0.0) return NA_REAL;
  const double test = est / se;
  std::vector<double> cen(n), bs(n);
  for (int i = 0; i < n; ++i) cen[i] = v[i] - est;   // centre under H0
  int cnt = 0;
  for (int b = 0; b < nboot; ++b) {
    for (int i = 0; i < n; ++i) cen[i] = cen[i];      // no-op, clarity
    for (int i = 0; i < n; ++i) bs[i] = cen[(int)(unif_rand() * n)];
    const double bse = trimse_cpp(bs, tr);
    if (bse <= 0.0) continue;                         // degenerate draw
    const double tval = tmean_cpp(bs, tr) / bse;
    if (std::fabs(test) <= std::fabs(tval)) ++cnt;
  }
  return (double)cnt / (double)nboot;
}

// ---- (B3) percentile bootstrap on the trimmed mean ------------------
// p = 2 * min(A, 1-A), A = P*(estimate > 0), with a mid-p correction
// for bootstrap estimates exactly at the null value.
// [[Rcpp::export]]
double pbtrim_cpp(NumericVector x, double tr = 0.2, int nboot = 599) {
  const int n = x.size();
  std::vector<double> v = as< std::vector<double> >(x), bs(n);
  double above = 0.0, equal = 0.0;
  for (int b = 0; b < nboot; ++b) {
    for (int i = 0; i < n; ++i) bs[i] = v[(int)(unif_rand() * n)];
    const double e = tmean_cpp(bs, tr);
    if (e > 0) above += 1.0; else if (e == 0) equal += 1.0;
  }
  const double A = (above + 0.5 * equal) / (double)nboot;
  return std::min(1.0, 2.0 * std::min(A, 1.0 - A));
}

// ---- (B4) percentile bootstrap on the one-step M-estimator ---------
// WRS2::onesampb(est = "onestep").
// [[Rcpp::export]]
double pbonestep_cpp(NumericVector x, int nboot = 599) {
  const int n = x.size();
  std::vector<double> v = as< std::vector<double> >(x), bs(n);
  double above = 0.0, equal = 0.0;
  for (int b = 0; b < nboot; ++b) {
    for (int i = 0; i < n; ++i) bs[i] = v[(int)(unif_rand() * n)];
    const double e = onestep_cpp(bs);
    if (e > 0) above += 1.0; else if (e == 0) equal += 1.0;
  }
  const double A = (above + 0.5 * equal) / (double)nboot;
  return std::min(1.0, 2.0 * std::min(A, 1.0 - A));
}
