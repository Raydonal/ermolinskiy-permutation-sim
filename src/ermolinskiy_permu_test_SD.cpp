#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

// -----------------------------------------------------------------------
// combinations_mean_and_sd_cpp
//
// Direct C++ port of combinations_mean_and_sd(). For each of the m
// elements of x, enumerates the three plausible values x[i] + s*x_sd[i]
// for s in {-1, 0, 1}, and returns all 3^m combinations as rows.
//
// NOTE: row order is NOT guaranteed to match R's expand.grid() output
// (which cycles the first variable fastest using sign order c(-1,1,0)).
// The set of rows, and therefore every downstream aggregate computed
// from it, is identical -- but if some other part of your code depends
// on row order, sort both outputs before comparing (see the package
// tests for an example).
// -----------------------------------------------------------------------
// [[Rcpp::export]]
NumericMatrix combinations_mean_and_sd_cpp(NumericVector x, NumericVector x_sd) {
  int m = x.size();
  if (x_sd.size() != m) stop("x and x_sd must have the same length");

  long long n3 = 1;
  for (int i = 0; i < m; i++) n3 *= 3;

  NumericMatrix out(n3, m);
  static const double sign_vals[3] = {-1.0, 0.0, 1.0};

  for (long long r = 0; r < n3; r++) {
    long long tmp = r;
    for (int i = 0; i < m; i++) {
      int digit = (int)(tmp % 3);
      tmp /= 3;
      out(r, i) = x[i] + sign_vals[digit] * x_sd[i];
    }
  }
  colnames(out) = R_NilValue;
  return out;
}

// -----------------------------------------------------------------------
// permu_test_SD_cpp  (internal workhorse -- not user-facing)
//
// Statistically equivalent to the original R implementation, but the
// n^2 * 2^m null-distribution values (comb1, comb2, res, res2,
// percent_diff in the R code) are never materialized. Instead the same
// quantity is streamed through three nested loops and only a running
// count is kept. This turns O(18^m) *memory* into O(m), leaving the
// O(18^m) *time* complexity untouched -- that part is inherent to exact
// enumeration and no implementation can remove it (see permu_test_SD_mc_cpp
// for a Monte-Carlo alternative that breaks the exponential dependence).
//
// alt_code: 0 = two.sided, 1 = greater, 2 = less
// standard_convention:
//   TRUE  -> p = P(null at least as extreme as observed), the textbook
//            definition, used by default in the R wrapper.
//   FALSE -> reproduces the *original* R function's inequality
//            direction exactly (kept only for backward-compatibility /
//            side-by-side comparison; see the package README).
// -----------------------------------------------------------------------
//' Permutation test using SD
//'
//' @author Freddy Hernandez, \email{fhernanb@unal.edu.co}
//'
//' This function performs test for dependent data in samples
//' with a small number of subjects.
//'
//' @param x numeric vector of data values.
//' @param x_sd numeric vector with standard deviations.
//' @param y numeric vector of data values.
//' @param y_sd numeric vector with standard deviations.
//' @param alt_code a number, 0 = two.sided, 1 = greater, 2 = less.
//' @param standard_convention a logical value. FALSE to replicate
//' test implemented in R.
//' @return A list with the statistic, p.value and total.
//' @examples
//' x <- c(20, 33, 20, 24)
//' x_sd <- c(2, 2, 2, 2)
//' y <- c(21, 34, 22, 25)
//' y_sd <- c(2, 2, 2, 2)
//' # Using the test in cpp
//' permu_test_SD_cpp(x, x_sd, y, y_sd,
//'                   alt_code=2, standard_convention=FALSE)
//' # Using the test in R
//' permu_test_SD(x, x_sd, y, y_sd, alternative="less")
//' @export
// [[Rcpp::export]]
List permu_test_SD_cpp(NumericVector x, NumericVector x_sd,
                            NumericVector y, NumericVector y_sd,
                            int alt_code,
                            bool standard_convention) {
  int m = x.size();
  if (x_sd.size() != m || y.size() != m || y_sd.size() != m)
    stop("All vectors must have the same length");

  double statistic = 0.0;
  for (int i = 0; i < m; i++) statistic += (y[i] / x[i] * 100.0 - 100.0);
  statistic /= m;
  double abs_stat = std::fabs(statistic);

  long long n3 = 1; for (int i = 0; i < m; i++) n3 *= 3;
  long long n2 = 1; for (int i = 0; i < m; i++) n2 *= 2;
  static const double sign3[3] = {-1.0, 0.0, 1.0};

  // Flip-sign table (2^m x m of +-1) built once and reused for every
  // (x-grid, y-grid) pair, instead of every row of a 9^m x m matrix.
  std::vector<std::vector<double> > flips(n2, std::vector<double>(m));
  for (long long f = 0; f < n2; f++) {
    long long tmp = f;
    for (int i = 0; i < m; i++) { flips[f][i] = (tmp & 1) ? 1.0 : -1.0; tmp >>= 1; }
  }

  std::vector<double> x_pert(m), y_pert(m), diff_ratio(m);
  long long count = 0, total = 0;

  for (long long ix = 0; ix < n3; ix++) {
    long long t1 = ix;
    for (int i = 0; i < m; i++) { x_pert[i] = x[i] + sign3[t1 % 3] * x_sd[i]; t1 /= 3; }

    for (long long iy = 0; iy < n3; iy++) {
      long long t2 = iy;
      for (int i = 0; i < m; i++) {
        y_pert[i] = y[i] + sign3[t2 % 3] * y_sd[i];
        t2 /= 3;
        diff_ratio[i] = (y_pert[i] - x_pert[i]) / x_pert[i];
      }

      for (long long f = 0; f < n2; f++) {
        double sum = 0.0;
        const std::vector<double>& fl = flips[f];
        for (int i = 0; i < m; i++) sum += fl[i] * diff_ratio[i];
        double percent_diff = 100.0 * sum / m;

        total++;
        bool cond;
        if (alt_code == 0) {
          cond = standard_convention ? (std::fabs(percent_diff) >= abs_stat)
            : (std::fabs(percent_diff) <  abs_stat);
        } else if (alt_code == 1) {
          cond = standard_convention ? (percent_diff >= statistic)
            : (percent_diff <  statistic);
        } else {
          cond = standard_convention ? (percent_diff <= statistic)
            : (percent_diff >  statistic);
        }
        if (cond) count++;
      }
    }
  }

  return List::create(Named("statistic") = statistic,
                      Named("p.value")   = (double) count / (double) total,
                      Named("total")     = total);
}

// -----------------------------------------------------------------------
// permu_test_SD_mc_cpp  (internal workhorse -- not user-facing)
//
// Monte-Carlo alternative: draws n_sim independent points uniformly from
// the SAME 18^m grid that permu_test_SD_cpp enumerates exhaustively,
// instead of visiting every point. Runtime is O(n_sim * m) regardless of
// m, so it remains usable for m where exact enumeration is not (m > ~8).
// Reproducibility is controlled the standard Rcpp way: call set.seed()
// in R before invoking this function; RNGScope below ties into R's RNG
// state so that seed is honoured.
// -----------------------------------------------------------------------
// [[Rcpp::export]]
List permu_test_SD_mc_cpp(NumericVector x, NumericVector x_sd,
                          NumericVector y, NumericVector y_sd,
                          int alt_code, long long n_sim) {
  int m = x.size();
  if (x_sd.size() != m || y.size() != m || y_sd.size() != m)
    stop("All vectors must have the same length");

  double statistic = 0.0;
  for (int i = 0; i < m; i++) statistic += (y[i] / x[i] * 100.0 - 100.0);
  statistic /= m;
  double abs_stat = std::fabs(statistic);

  static const double sign3[3] = {-1.0, 0.0, 1.0};
  long long count = 0;

  RNGScope scope;
  for (long long b = 0; b < n_sim; b++) {
    double sum = 0.0;
    for (int i = 0; i < m; i++) {
      int dx = (int)(unif_rand() * 3.0); if (dx > 2) dx = 2;
      int dy = (int)(unif_rand() * 3.0); if (dy > 2) dy = 2;
      double xp = x[i] + sign3[dx] * x_sd[i];
      double yp = y[i] + sign3[dy] * y_sd[i];
      double flip = (unif_rand() < 0.5) ? -1.0 : 1.0;
      sum += flip * (yp - xp) / xp;
    }
    double percent_diff = 100.0 * sum / m;

    bool cond;
    if (alt_code == 0)      cond = std::fabs(percent_diff) >= abs_stat;
    else if (alt_code == 1) cond = percent_diff >= statistic;
    else                    cond = percent_diff <= statistic;
    if (cond) count++;
  }

  double p_value = (double) count / (double) n_sim;
  double se = std::sqrt(p_value * (1.0 - p_value) / (double) n_sim);
  return List::create(Named("statistic") = statistic,
                      Named("p.value")  = p_value,
                      Named("mc_se")    = se,
                      Named("n_sim")    = n_sim);
}
