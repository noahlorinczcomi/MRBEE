#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
double median_serial(std::vector<double> x) {
  const std::size_t n = x.size();
  const std::size_t k = n / 2;
  std::nth_element(x.begin(), x.begin() + k, x.end());
  const double hi = x[k];
  if (n % 2) return hi;
  const double lo = *std::max_element(x.begin(), x.begin() + k);
  return lo / 2.0 + hi / 2.0;
}

double residual_variance(const std::vector<double>& x, int df, bool mad) {
  const int n = static_cast<int>(x.size());
  if (mad) {
    const double center = median_serial(x);
    std::vector<double> deviations(n);
    for (int j = 0; j < n; ++j) deviations[j] = std::abs(x[j] - center);
    const double scale = 1.4826 * median_serial(deviations);
    return scale * scale * (static_cast<double>(n - 1) / df);
  }
  double mean = 0.0;
  double ss = 0.0;
  for (int j = 0; j < n; ++j) {
    const double delta = x[j] - mean;
    mean += delta / (j + 1.0);
    ss += delta * (x[j] - mean);
  }
  return ss / df;
}
}

// [[Rcpp::export]]
Rcpp::List imrp_detect_cpp(Rcpp::NumericVector x, Rcpp::NumericVector theta,
                          Rcpp::NumericVector covariance,
                          Rcpp::NumericVector valid, std::string method,
                          Rcpp::Nullable<Rcpp::NumericVector> residual_scale = R_NilValue) {
  const int m = x.size();
  const int p = theta.size();
  const int q = p + 1;
  if (m < 2 || p < 1) Rcpp::stop("At least two residuals and one theta parameter are required.");
  if (method != "empirical" && method != "formula") Rcpp::stop("var.est must be 'empirical' or 'formula'.");
  Rcpp::IntegerVector dims = covariance.attr("dim");
  if (dims.size() != 3 || dims[0] != m || dims[1] != q || dims[2] != q)
    Rcpp::stop("RxyList must be a length(x) x (length(theta)+1) x (length(theta)+1) array.");
  for (int i = 0; i < m; ++i) if (!R_FINITE(x[i])) Rcpp::stop("Residuals must be finite.");
  for (int j = 0; j < p; ++j) if (!R_FINITE(theta[j])) Rcpp::stop("theta must be finite.");
  std::vector<double> scale(m, 1.0);
  if (residual_scale.isNotNull()) {
    Rcpp::NumericVector s(residual_scale);
    if (s.size() != m) Rcpp::stop("residual.scale must have length(x) entries.");
    for (int i = 0; i < m; ++i) {
      if (!R_FINITE(s[i]) || s[i] <= 0) Rcpp::stop("residual.scale must be finite and positive.");
      scale[i] = s[i];
    }
  }
  std::vector<int> reference;
  std::vector<bool> selected(m, false);
  for (int j = 0; j < valid.size(); ++j) {
    const double a = valid[j];
    if (!R_FINITE(a) || a < 1 || a > m || a != std::floor(a))
      Rcpp::stop("indvalid must contain one-based integer indices within length(x).");
    const int i = static_cast<int>(a) - 1;
    if (selected[i]) Rcpp::stop("indvalid must not contain duplicate indices.");
    selected[i] = true;
    reference.push_back(i);
  }
  const int minimum = (m + 1) / 2;
  const bool fallback = reference.size() < static_cast<std::size_t>(minimum);
  if (fallback) {
    std::vector<int> remaining;
    for (int i = 0; i < m; ++i) if (!selected[i]) remaining.push_back(i);
    const int needed = minimum - reference.size();
    for (int j = 0; j < needed; ++j) {
      const int k = j + static_cast<int>(std::floor(R::runif(0.0, 1.0) * (remaining.size() - j)));
      std::swap(remaining[j], remaining[k]);
      reference.push_back(remaining[j]);
    }
  }
  const int n = reference.size();
  const int reference_df = n - p;
  if (n < 2 || reference_df <= 0) Rcpp::stop("Reference valid IV count must exceed length(theta); n-p must be positive.");
  const double df = reference_df;
  double tau2 = NA_REAL;
  std::vector<double> v(m, 0.0);
  if (method == "formula") {
    for (int i = 0; i < m; ++i) {
      double vi = 0.0;
      for (int a = 0; a < q; ++a) {
        const double wa = a == p ? -1.0 : theta[a];
        for (int b = 0; b < q; ++b) {
          const double wb = b == p ? -1.0 : theta[b];
          const double cab = covariance[i + static_cast<R_xlen_t>(m) * (a + q * b)];
          const double cba = covariance[i + static_cast<R_xlen_t>(m) * (b + q * a)];
          if (!R_FINITE(cab) || !R_FINITE(cba)) Rcpp::stop("RxyList must be finite.");
          if (std::abs(cab - cba) > 1e-10 * (1.0 + std::max(std::abs(cab), std::abs(cba))))
            Rcpp::stop("Each covariance matrix in RxyList must be symmetric.");
          vi += wa * cab * wb;
        }
      }
      if (!R_FINITE(vi) || vi < 0) Rcpp::stop("Theoretical residual variances must be finite and non-negative.");
      v[i] = vi;
    }
  }
  double estimated_variance = NA_REAL;
  double theoretical_mean = NA_REAL;
  std::vector<double> residuals(n);
  double vmean = 0.0;
  for (int j = 0; j < n; ++j) {
    const int i = reference[j];
    residuals[j] = method == "formula" ? x[i] * scale[i] : x[i];
    if (!R_FINITE(residuals[j])) Rcpp::stop("Residual scaling overflowed.");
    if (method == "formula") {
      const double vi_raw = v[i] * scale[i] * scale[i];
      if (!R_FINITE(vi_raw)) Rcpp::stop("Covariance scaling overflowed.");
      vmean += (vi_raw - vmean) / (j + 1.0);
    }
  }
  estimated_variance = residual_variance(residuals, reference_df, fallback);
  if (!R_FINITE(estimated_variance) || estimated_variance < 0) Rcpp::stop("Estimated residual variance is non-finite or negative.");
  if (method == "formula") {
    theoretical_mean = vmean;
    tau2 = std::max(0.0, estimated_variance - theoretical_mean);
  }
  Rcpp::NumericVector variance(m), pv(m);
  if (method == "empirical") {
    const double se = std::sqrt(estimated_variance);
    for (int i = 0; i < m; ++i) {
      variance[i] = estimated_variance;
      pv[i] = se == 0 ? (x[i] == 0 ? 1.0 : 0.0) : 2.0 * R::pt(-std::abs(x[i] / se), df, true, false);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      variance[i] = v[i] + (tau2 / scale[i]) / scale[i];
      if (!R_FINITE(variance[i]) || variance[i] < 0) Rcpp::stop("Total residual variance is non-finite or negative.");
      pv[i] = variance[i] == 0 ? (x[i] == 0 ? 1.0 : 0.0) : 2.0 * R::pt(-std::abs(x[i] / std::sqrt(variance[i])), df, true, false);
    }
  }
  Rcpp::IntegerVector indices(n);
  for (int j = 0; j < n; ++j) indices[j] = reference[j] + 1;
  return Rcpp::List::create(Rcpp::Named("p.raw") = pv,
    Rcpp::Named("tau2") = tau2, Rcpp::Named("df") = df,
    Rcpp::Named("var.res") = variance, Rcpp::Named("reference") = indices,
    Rcpp::Named("reference.df") = reference_df,
    Rcpp::Named("scale.method") = fallback ? "mad" : "moments",
    Rcpp::Named("fallback") = fallback,
    Rcpp::Named("estimated.variance") = estimated_variance,
    Rcpp::Named("theoretical.mean") = theoretical_mean);
}
