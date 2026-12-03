#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace Rcpp;

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

// soft-thresholding operator S(z, g) = sign(z) * max(|z| - g, 0)
static inline double soft_threshold(double z, double g) {
  if (z > g)  return z - g;
  if (z < -g) return z + g;
  return 0.0;
}

// One coordinate-descent sweep sequence for
//   min_b  (1 / 2T) * || y - X b ||_2^2 + lambda * || b ||_1
// with a warm start b. X is not centred and no intercept is fitted: the
// constant response absorbs it.
static NumericVector cd_solve(const NumericMatrix& X, const NumericVector& y,
                              double lambda, NumericVector b,
                              int max_iter, double tol) {
  const int n = X.nrow();
  const int p = X.ncol();

  std::vector<double> xnorm(p, 0.0);
  for (int j = 0; j < p; ++j) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
      double v = X(i, j);
      s += v * v;
    }
    xnorm[j] = s / static_cast<double>(n);
  }

  std::vector<double> res(n, 0.0);
  for (int i = 0; i < n; ++i) res[i] = y[i];
  for (int j = 0; j < p; ++j) {
    double bj = b[j];
    if (bj != 0.0) {
      for (int i = 0; i < n; ++i) res[i] -= bj * X(i, j);
    }
  }

  for (int it = 0; it < max_iter; ++it) {
    double max_change = 0.0;
    for (int j = 0; j < p; ++j) {
      if (xnorm[j] < 1e-14) continue;
      double bj = b[j];
      double g = 0.0;
      for (int i = 0; i < n; ++i) g += X(i, j) * res[i];
      g = g / static_cast<double>(n) + xnorm[j] * bj;
      double bnew = soft_threshold(g, lambda) / xnorm[j];
      double d = bnew - bj;
      if (d != 0.0) {
        for (int i = 0; i < n; ++i) res[i] -= d * X(i, j);
        b[j] = bnew;
        double ad = std::fabs(d);
        if (ad > max_change) max_change = ad;
      }
    }
    if (max_change < tol) break;
  }
  return b;
}

// Largest penalty that sets every coefficient to zero.
static double lambda_max(const NumericMatrix& X, const NumericVector& y) {
  const int n = X.nrow();
  const int p = X.ncol();
  double out = 0.0;
  for (int j = 0; j < p; ++j) {
    double g = 0.0;
    for (int i = 0; i < n; ++i) g += X(i, j) * y[i];
    g = std::fabs(g) / static_cast<double>(n);
    if (g > out) out = g;
  }
  return out;
}

// ---------------------------------------------------------------------------
// Exported functions
// ---------------------------------------------------------------------------

//' Lasso solution path by coordinate descent (C++ implementation)
//'
//' Solves the penalised least-squares problem
//' \deqn{\min_{\beta} \frac{1}{2T}\|y - X\beta\|_2^2 + \lambda\|\beta\|_1}
//' along a decreasing sequence of penalties, using cyclic coordinate descent
//' with warm starts. It is the computational kernel of \code{\link{tlma_weights}()} and
//' the C++ counterpart of \code{\link{lasso_path_r}()}.
//'
//' @param X Numeric design matrix of dimension \eqn{T \times p}.
//' @param y Numeric response vector of length \eqn{T}.
//' @param lambdas Numeric vector of non-negative penalties. Values are used
//'   in decreasing order internally, and the returned columns follow the
//'   order of this argument.
//' @param max_iter Maximum number of coordinate-descent sweeps per penalty.
//' @param tol Convergence tolerance on the largest absolute coefficient change
//'   in one sweep. The sweep is stopped when the change falls below it.
//'
//' @return A numeric matrix with \eqn{p} rows and one column per entry of
//'   \code{lambdas}, holding the coefficient vector at each penalty.
//'
//' @examples
//' set.seed(1)
//' X <- matrix(rnorm(200 * 8), 200, 8)
//' y <- X[, 1] - 0.5 * X[, 2] + rnorm(200, sd = 0.1)
//' fit <- lasso_path_cpp(X, y, c(0.2, 0.1, 0.05))
//' round(fit, 3)
//'
//' @seealso \code{\link{lasso_path_r}()}, \code{\link{tlma_weights}()}
//' @export
// [[Rcpp::export]]
NumericMatrix lasso_path_cpp(NumericMatrix X, NumericVector y,
                              NumericVector lambdas,
                              int max_iter = 1000,
                              double tol = 1e-7) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int m = lambdas.size();

  if (y.size() != n) Rcpp::stop("'X' and 'y' have incompatible dimensions");
  if (m < 1) Rcpp::stop("'lambdas' must contain at least one value");
  for (int k = 0; k < m; ++k) {
    if (lambdas[k] < 0.0) Rcpp::stop("'lambdas' must be non-negative");
  }

  // descending order for warm starts, remembering where each value came from
  std::vector<int> order(m);
  for (int k = 0; k < m; ++k) order[k] = k;
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return lambdas[a] > lambdas[b]; });

  NumericMatrix out(p, m);
  NumericVector beta(p, 0.0);

  for (int k = 0; k < m; ++k) {
    int idx = order[k];
    beta = cd_solve(X, y, lambdas[idx], beta, max_iter, tol);
    for (int j = 0; j < p; ++j) out(j, idx) = beta[j];
  }
  return out;
}

//' Lasso fit at a single penalty (C++ implementation)
//'
//' Small wrapper around the coordinate-descent solver used by
//' \code{\link{tlma_weights}()} and \code{\link{tlma_backtest}()} when the penalty is fixed and only
//' one solution is needed.
//'
//' @param X Numeric design matrix of dimension \eqn{T \times p}.
//' @param y Numeric response vector of length \eqn{T}.
//' @param lambda Non-negative penalty value.
//' @param max_iter Maximum number of coordinate-descent sweeps.
//' @param tol Convergence tolerance.
//'
//' @return A numeric vector of length \eqn{p} with the fitted coefficients.
//'
//' @examples
//' set.seed(1)
//' X <- matrix(rnorm(200 * 8), 200, 8)
//' y <- X[, 1] - 0.5 * X[, 2] + rnorm(200, sd = 0.1)
//' round(lasso_fit_cpp(X, y, 0.1), 3)
//'
//' @export
// [[Rcpp::export]]
NumericVector lasso_fit_cpp(NumericMatrix X, NumericVector y,
                            double lambda,
                            int max_iter = 1000,
                            double tol = 1e-7) {
  const int n = X.nrow();
  const int p = X.ncol();
  if (y.size() != n) Rcpp::stop("'X' and 'y' have incompatible dimensions");
  if (lambda < 0.0) Rcpp::stop("'lambda' must be non-negative");
  NumericVector beta(p, 0.0);
  return cd_solve(X, y, lambda, beta, max_iter, tol);
}

//' Largest penalty of the lasso path (C++ implementation)
//'
//' Returns \eqn{\max_j |x_j^\top y| / T}, the smallest penalty that shrinks
//' every coordinate-descent coefficient to zero. It is used to build the
//' penalty grid in \code{\link{tlma_weights}()}.
//'
//' @param X Numeric design matrix of dimension \eqn{T \times p}.
//' @param y Numeric response vector of length \eqn{T}.
//'
//' @return A single non-negative number.
//'
//' @examples
//' set.seed(1)
//' X <- matrix(rnorm(200 * 8), 200, 8)
//' y <- X[, 1] - 0.5 * X[, 2] + rnorm(200, sd = 0.1)
//' lasso_lambda_max_cpp(X, y)
//'
//' @export
// [[Rcpp::export]]
double lasso_lambda_max_cpp(NumericMatrix X, NumericVector y) {
  if (y.size() != X.nrow()) {
    Rcpp::stop("'X' and 'y' have incompatible dimensions");
  }
  return lambda_max(X, y);
}
