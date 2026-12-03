#' Two-layer model averaging for high-dimensional portfolio selection
#'
#' The package implements the two-layer model averaging (TLMA) estimator for
#' high-dimensional mean-variance portfolios. Candidate portfolios are built by
#' solving a constant-response lasso on many small random asset subpools, and
#' the candidates are combined in two layers: a mean-variance rule inside each
#' group of candidates and a mean-variance, Sharpe-ratio or equal-weight rule
#' across groups. The lasso kernel is written in C++ and exported through
#' Rcpp; a pure R implementation of the same solver is provided for
#' comparison. A rolling backtest function compares TLMA with classical
#' benchmarks on the same return panel, and the package ships two monthly
#' panels for illustration: Dow Jones constituents and Fama-French portfolios.
#'
#' @name SA26204154-package
#' @aliases SA26204154
#' @useDynLib SA26204154, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats cov sd
#' @keywords internal
"_PACKAGE"

#' Monthly excess returns of Dow Jones constituents
#'
#' A balanced panel of monthly excess returns for the constituents of the Dow
#' Jones Industrial Average over January 1977 to December 2016, together with
#' the Fama-French three factors. The panel keeps the 31 securities that have a
#' complete record over the whole evaluation window; a security enters the
#' panel from the first month it belongs to the index and, for this balanced
#' subset, stays until the end of the sample.
#'
#' @format A list with three components.
#' \describe{
#'   \item{R}{A 480 by 31 numeric matrix of monthly excess returns in decimal
#'     units (0.01 is one percent). Row names are months in \code{"YYYY-MM"}
#'     form, column names are CRSP permanent security identifiers.}
#'   \item{F}{A 480 by 3 numeric matrix of Fama-French factor returns in decimal
#'     units, with columns \code{"MKT"}, \code{"SMB"} and \code{"HML"}.}
#'   \item{assets}{A character vector with the 31 column names of \code{R}.}
#' }
#'
#' @source CRSP monthly stock file and the Fama-French data library, aligned to
#'   the historical index membership of the Dow Jones Industrial Average.
#' @name djia30
#' @examples
#' data(djia30)
#' dim(djia30$R)
#' round(100 * colMeans(djia30$R)[1:5], 2)
NULL

#' Fama-French 10x10 size and book-to-market portfolios
#'
#' A balanced panel of monthly value-weighted returns for the hundred
#' portfolios formed on market equity and book-to-market, together with the
#' three Fama-French factors. The panel starts in January 1963, where the
#' hundred portfolios begin, and keeps the 94 portfolios whose record has no
#' missing month; the six dropped portfolios are the ones the data library
#' marks as unavailable in at least one month. It is the wide-cross-section
#' counterpart to \code{\link{djia30}}: 94 portfolios instead of 31, and 765
#' months instead of 480.
#'
#' @format A list with four components.
#' \describe{
#'   \item{R}{A 765 by 94 numeric matrix of monthly returns in decimal units
#'     (0.01 is one percent). Row names are months in \code{"YYYY-MM"} form,
#'     column names are the portfolio labels of the data library.}
#'   \item{F}{A 765 by 3 numeric matrix of Fama-French factor returns in
#'     decimal units, with columns \code{"MKT"}, \code{"SMB"} and
#'     \code{"HML"}.}
#'   \item{assets}{A character vector with the 94 column names of \code{R}.}
#'   \item{dates}{A character vector with the 765 month labels of \code{R}.}
#' }
#'
#' @source Kenneth R. French Data Library,
#'   \url{https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html}:
#'   the \emph{100 Portfolios: 10x10} value-weighted returns and the
#'   \emph{Fama-French 3 Factors} file.
#' @name ff100
#' @examples
#' data(ff100)
#' dim(ff100$R)
#' round(100 * colMeans(ff100$R)[1:5], 2)
NULL

# ---------------------------------------------------------------------------
# Internal helpers (not part of the user-level interface)
# ---------------------------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x)) y else x

# Evaluate expr with a temporary RNG seed, restoring the caller's stream.
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

# Validate and coerce a return panel.
.check_returns <- function(R) {
  R <- as.matrix(R)
  if (!is.numeric(R)) stop("'R' must be a numeric matrix of returns")
  if (anyNA(R)) stop("'R' must not contain missing values")
  if (nrow(R) < 3L || ncol(R) < 2L) stop("'R' must have at least 3 rows and 2 columns")
  storage.mode(R) <- "double"
  R
}

# Ledoit-Wolf shrinkage of the sample covariance towards a scaled identity.
.lw_cov <- function(X) {
  n <- nrow(X)
  p <- ncol(X)
  Xc <- X - rep(colMeans(X), each = n)
  S <- crossprod(Xc) / n
  if (p < 2L) return(matrix(as.numeric(S), 1L, 1L))
  mu <- sum(diag(S)) / p
  target <- mu * diag(p)
  d2 <- sum((S - target)^2)
  if (!is.finite(d2) || d2 <= 0) return(S + diag(1e-10, p))
  sq <- rowSums(Xc^2)
  quad <- rowSums((Xc %*% S) * Xc)
  b2 <- (sum(sq^2) - 2 * sum(quad) + n * sum(S^2)) / n^2
  b2 <- min(max(b2, 0), d2)
  lambda <- b2 / d2
  Sig <- lambda * target + (1 - lambda) * S
  (Sig + t(Sig)) / 2
}

# Raw mean-variance solution, allowed to take short positions.
.mv_solve <- function(mu, Sigma) {
  p <- length(mu)
  w <- tryCatch(
    as.numeric(solve(Sigma + diag(1e-10, p), mu)),
    error = function(e) as.numeric(MASS_ginv(Sigma) %*% mu)
  )
  w[!is.finite(w)] <- 0
  w
}

# Non-negative tangency direction, normalised to sum to one.
.mv_direction <- function(mu, Sigma) {
  p <- length(mu)
  w <- tryCatch(
    as.numeric(solve(Sigma + diag(1e-8, p), mu)),
    error = function(e) as.numeric(MASS_ginv(Sigma) %*% mu)
  )
  w[!is.finite(w)] <- 0
  w <- pmax(w, 0)
  if (sum(w) < 1e-12) return(rep(1 / p, p))
  w / sum(w)
}

# Fallback pseudo-inverse used only when the linear solve fails.
MASS_ginv <- function(A) {
  s <- svd(A)
  tol <- max(dim(A)) * max(s$d) * .Machine$double.eps
  pos <- s$d > tol
  if (!any(pos)) return(matrix(0, ncol(A), nrow(A)))
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

# Sharpe-ratio proportional direction: q_j proportional to mu_j / sd_j, clipped at zero.
.sr_direction <- function(mu, Sigma) {
  s <- sqrt(pmax(diag(Sigma), 1e-12))
  q <- pmax(mu / s, 0)
  if (sum(q) < 1e-12) return(rep(1 / length(mu), length(mu)))
  q / sum(q)
}

# Rescale a direction so that its ex-ante risk equals target.
.scale_to_risk <- function(v, Sigma, target) {
  risk <- sqrt(as.numeric(crossprod(v, Sigma %*% v)))
  if (!is.finite(risk) || risk < 1e-12) return(v)
  v * target / risk
}

# Geometric penalty grid from the null penalty downwards.
.penalty_grid <- function(lam_max, nlambda, ratio = 1e-3) {
  if (!is.finite(lam_max) || lam_max <= 0) return(1e-8)
  exp(seq(log(lam_max), log(lam_max * ratio), length.out = nlambda))
}

# Choose the lasso penalty by cross-validated calibration of the realised
# risk, or as a fixed fraction of the null penalty.
.select_lambda <- function(X, y, lambda_rule, relambda, nlambda, nfold) {
  lam_max <- lasso_lambda_max_cpp(X, y)
  if (lambda_rule == "relative") return(relambda * lam_max)
  grid <- .penalty_grid(lam_max, nlambda)
  n <- nrow(X)
  nfold <- max(2L, min(nfold, n))
  fold <- ceiling(seq_len(n) * nfold / n)
  best <- numeric(nfold)
  for (f in seq_len(nfold)) {
    tr <- fold != f
    Xtr <- X[tr, , drop = FALSE]
    Xva <- X[!tr, , drop = FALSE]
    path <- lasso_path_cpp(Xtr, y[tr], grid)
    risks <- apply(path, 2L, function(b) sd(as.numeric(Xva %*% b)))
    best[f] <- grid[which.min(abs(risks - 1))]
  }
  best <- best[best > 0]
  if (!length(best)) return(relambda * lam_max)
  exp(mean(log(best)))
}

# Random asset subpools, one per candidate portfolio.
.make_subsets <- function(N, m, B, seed) {
  .with_seed(seed, {
    out <- matrix(0L, m, B)
    for (k in seq_len(B)) out[, k] <- sort(sample.int(N, m))
    out
  })
}

# Build the shared candidate library and both aggregation layers.
.tlma_family <- function(R, m, B, G, lam, rc, shrinkage = TRUE, seed = NULL) {
  T <- nrow(R)
  N <- ncol(R)
  G <- min(G, B)

  idx <- .make_subsets(N, m, B, seed)
  V <- matrix(0, N, B)
  for (k in seq_len(B)) {
    S <- idx[, k]
    X <- R[, S, drop = FALSE]
    b <- lasso_fit_cpp(X, rep(rc, T), lam)
    Sx <- if (shrinkage) .lw_cov(X) else stats::cov(X)
    risk <- sqrt(as.numeric(crossprod(b, Sx %*% b)))
    if (is.finite(risk) && risk > 1e-9) V[S, k] <- b / risk
  }

  CR <- R %*% V
  gid <- pmin(ceiling(seq_len(B) * G / B), G)

  A <- matrix(0, B, G)
  GR <- matrix(0, T, G)
  for (g in seq_len(G)) {
    cols <- which(gid == g)
    if (length(cols) == 1L) {
      A[cols, g] <- 1
    } else {
      CRg <- CR[, cols, drop = FALSE]
      A[cols, g] <- .mv_direction(colMeans(CRg), .lw_cov(CRg))
    }
    GR[, g] <- as.numeric(CR[, cols, drop = FALSE] %*% A[cols, g])
  }

  list(V = V, CR = CR, GR = GR, A = A, gid = gid, G = G)
}

# Outer layer weights for one aggregation rule.
.outer_weights <- function(GR, rule) {
  mu <- colMeans(GR)
  Sig <- .lw_cov(GR)
  switch(rule,
    mv = .mv_direction(mu, Sig),
    mv_sr = .sr_direction(mu, Sig),
    mv_ew = rep(1 / ncol(GR), ncol(GR))
  )
}

# Moments and factor projection used by every method at one estimation date.
.estimation_inputs <- function(R, F = NULL, shrinkage = TRUE) {
  T <- nrow(R)
  Sig_R <- if (shrinkage) .lw_cov(R) else stats::cov(R)
  mu_R <- colMeans(R)
  th <- as.numeric(crossprod(mu_R, solve(Sig_R, mu_R)))
  out <- list(R = R, U = R, Sig_R = Sig_R, Sig_u = Sig_R, theta_u = th,
              theta_f = 0, mu_f = NULL, Sig_f = NULL, Beta = NULL,
              fnames = NULL, Sig_all = Sig_R)
  if (is.null(F)) return(out)

  F <- as.matrix(F)
  if (!is.numeric(F)) stop("'F' must be a numeric matrix of factor returns")
  if (nrow(F) != T) stop("'R' and 'F' must have the same number of rows")
  if (anyNA(F)) stop("'F' must not contain missing values")
  storage.mode(F) <- "double"
  if (is.null(colnames(F))) colnames(F) <- paste0("F", seq_len(ncol(F)))

  K <- ncol(F)
  mu_f <- colMeans(F)
  Sig_f <- if (shrinkage) .lw_cov(F) else stats::cov(F)
  theta_f <- as.numeric(crossprod(mu_f, solve(Sig_f, mu_f)))

  Fc <- F - rep(mu_f, each = T)
  Rc <- R - rep(mu_R, each = T)
  Sff <- crossprod(Fc) + diag(1e-10, K)
  Beta <- tryCatch(solve(Sff, crossprod(Fc, Rc)),
                   error = function(e) MASS_ginv(Sff) %*% crossprod(Fc, Rc))
  U <- R - F %*% Beta
  dimnames(U) <- dimnames(R)

  Sig_u <- if (shrinkage) .lw_cov(U) else stats::cov(U)
  mu_u <- colMeans(U)
  theta_u <- as.numeric(crossprod(mu_u, solve(Sig_u, mu_u)))

  out$U <- U
  out$Sig_u <- Sig_u
  out$theta_u <- theta_u
  out$theta_f <- theta_f
  out$mu_f <- mu_f
  out$Sig_f <- Sig_f
  out$Beta <- Beta
  out$fnames <- colnames(F)
  out$Sig_all <- if (shrinkage) .lw_cov(cbind(R, F)) else stats::cov(cbind(R, F))
  out
}

# Smallest constant-response target that keeps the lasso well posed.
.rc_from_theta <- function(theta) {
  if (is.finite(theta) && theta > 1e-12) (1 + theta) / sqrt(theta) else 1
}

# Map a unit-risk residual-space direction to stock and factor positions.
.portfolio_from_direction <- function(v, inp, risk_target) {
  wf <- NULL
  if (is.null(inp$Beta)) {
    w <- v
  } else {
    tot <- inp$theta_f + inp$theta_u
    c_u <- if (tot > 1e-12) sqrt(inp$theta_u / tot) else 1
    c_f <- if (tot > 1e-12) sqrt(inp$theta_f / tot) else 0
    mu_f <- inp$mu_f
    Sig_f <- inp$Sig_f
    raw <- as.numeric(solve(Sig_f + diag(1e-10, length(mu_f)), mu_f))
    rk <- sqrt(as.numeric(crossprod(raw, Sig_f %*% raw)))
    w_star <- if (is.finite(rk) && rk > 1e-12) raw / rk else numeric(length(mu_f))
    w <- c_u * v
    wf <- c_f * w_star - c_u * as.numeric(inp$Beta %*% v)
    names(wf) <- inp$fnames
  }
  all <- c(w, if (is.null(wf)) numeric(0) else wf)
  if (!is.null(risk_target)) {
    risk <- sqrt(as.numeric(crossprod(all, inp$Sig_all %*% all)))
    if (is.finite(risk) && risk > 1e-12) {
      s <- risk_target / risk
      w <- w * s
      if (!is.null(wf)) wf <- wf * s
      all <- c(w, if (is.null(wf)) numeric(0) else wf)
    }
  }
  list(weights = w, factor_weights = wf,
       risk = sqrt(as.numeric(crossprod(all, inp$Sig_all %*% all))))
}

# Adjusted estimator of psi^2, the squared slope of the asymptote to the ex
# ante minimum-variance frontier, Kan and Zhou (2007). The correction involves
# an incomplete beta function, evaluated here in logs so that it stays finite
# at p = 94 and h = 240.
.kz_psi_adj <- function(psi2, h, p) {
  if (!is.finite(psi2) || psi2 <= 0) return(0)
  a <- (p - 1) / 2
  b <- (h - p + 1) / 2
  lbx <- stats::pbeta(psi2 / (1 + psi2), a, b, log.p = TRUE) + lbeta(a, b)
  ((h - p - 1) * psi2 - (p - 1)) / h +
    2 * exp(((p - 1) / 2) * log(psi2) - ((h - 2) / 2) * log1p(psi2) - lbx) / h
}

# Kan and Zhou (2007) three-fund portfolio, with the coefficients of the paper
# and the sample moments they are derived for: a combination of the tangency
# direction and the minimum-variance direction,
#   w = k3 * (g2 * Sigma^{-1} (mu - mu_g * 1) + mu_g * Sigma^{-1} 1),
# where mu_g is the expected excess return of the global minimum-variance
# portfolio, g2 = psi_a^2 / (psi_a^2 + p / h), and
# k3 = (h - p - 1)(h - p - 4) / (h (h - 2)). No clipping or capping beyond the
# two branches that leave the rule undefined (singular Sigma, h <= p + 4).
.kz_weights <- function(mu, Sigma, n_obs) {
  p <- length(mu)
  h <- n_obs
  ones <- rep(1, p)
  Sinv1 <- .mv_solve(ones, Sigma)
  Sinvmu <- .mv_solve(mu, Sigma)
  A <- sum(Sinv1)
  B <- sum(Sinvmu)
  if (!is.finite(A) || abs(A) < 1e-12) return(rep(1 / p, p))
  mu_g <- B / A
  theta2 <- sum(mu * Sinvmu)
  psi2 <- theta2 - B^2 / A
  k3 <- ((h - p - 1) * (h - p - 4)) / (h * (h - 2))
  if (!is.finite(k3) || k3 <= 0) return(rep(1 / p, p))
  psi_a <- .kz_psi_adj(psi2, h, p)
  g2 <- if (psi_a > 0) psi_a / (psi_a + p / h) else 0
  w <- k3 * (g2 * (Sinvmu - mu_g * Sinv1) + mu_g * Sinv1)
  w[!is.finite(w)] <- 0
  w
}

# Weights of a single stock-only benchmark at one rebalancing date.
#
# The "_p" variants use the sample covariance matrix, as in the classical
# plug-in portfolio; the "_ls" variants use the same shrinkage estimate that
# TLMA itself uses, so that the two sources of improvement can be told apart.
# The Kan and Zhou rule is defined on the sample moments and keeps them, both
# for the estimate and for the risk scaling that follows it.
.benchmark_weights <- function(inp, method, risk_target) {
  N <- ncol(inp$R)
  mu <- colMeans(inp$R)
  Sig_p <- stats::cov(inp$R)
  Sig <- if (grepl("_p$", method) || method == "kz") Sig_p else inp$Sig_R
  w <- switch(method,
    ew = rep(1 / N, N),
    mv_p = .mv_solve(mu, Sig_p),
    mv_ls = .mv_solve(mu, inp$Sig_R),
    gmv_p = .mv_solve(rep(1, N), Sig_p),
    gmv_ls = .mv_solve(rep(1, N), inp$Sig_R),
    kz = .kz_weights(mu, Sig_p, nrow(inp$R)),
    stop("unknown benchmark method: ", method)
  )
  w <- .scale_to_risk(w, Sig, risk_target)
  list(weights = w, factor_weights = NULL,
       risk = sqrt(as.numeric(crossprod(w, Sig %*% w))))
}

# Position for one method at one rebalancing date, sharing the candidates.
.weights_one <- function(inp, method, m, B, G, risk_target, shrinkage, seed,
                         fam = NULL, lam = NULL) {
  N <- ncol(inp$R)
  if (method %in% c("tlma_mv", "tlma_sr", "tlma_ew")) {
    rc <- .rc_from_theta(inp$theta_u)
    if (is.null(fam)) fam <- .tlma_family(inp$U, m, B, G, lam, rc, shrinkage, seed)
    cvec <- .outer_weights(fam$GR, switch(method, tlma_mv = "mv",
                                  tlma_sr = "mv_sr", tlma_ew = "mv_ew"))
    v <- as.numeric(fam$V %*% (fam$A %*% cvec))
    return(.portfolio_from_direction(v, inp, risk_target))
  }
  if (method == "factor") {
    if (is.null(inp$Beta)) {
      stop("the 'factor' benchmark needs a factor return matrix 'F'")
    }
    v <- .mv_solve(inp$mu_f, inp$Sig_f)
    if (!is.null(risk_target)) v <- .scale_to_risk(v, inp$Sig_f, risk_target)
    return(list(weights = rep(0, N), factor_weights = v,
                risk = sqrt(as.numeric(crossprod(v, inp$Sig_f %*% v)))))
  }
  if (method == "maxser") {
    rc <- .rc_from_theta(inp$theta_u)
    b <- lasso_fit_cpp(inp$U, rep(rc, nrow(inp$U)), lam)
    risk <- sqrt(as.numeric(crossprod(b, inp$Sig_u %*% b)))
    v <- if (is.finite(risk) && risk > 1e-9) b / risk else rep(1 / N, N)
    return(.portfolio_from_direction(v, inp, risk_target))
  }
  .benchmark_weights(inp, method, risk_target)
}

# ---------------------------------------------------------------------------
# Exported functions
# ---------------------------------------------------------------------------

#' Lasso solution path by coordinate descent (R implementation)
#'
#' Reference implementation in pure R of the penalised least-squares solver
#' \deqn{\min_{\beta} \frac{1}{2T}\|y - X\beta\|_2^2 + \lambda\|\beta\|_1,}
#' solved along a decreasing grid of penalties with warm starts. It returns the
#' same quantities as [lasso_path_cpp()] and exists so that the cost of the
#' compiled kernel can be measured against a readable baseline; see the
#' package vignette for the timing comparison.
#'
#' @param X Numeric design matrix of dimension \eqn{T \times p}.
#' @param y Numeric response vector of length \eqn{T}.
#' @param lambdas Numeric vector of non-negative penalties. The returned columns
#'   follow the order of this argument.
#' @param max_iter Maximum number of coordinate-descent sweeps per penalty.
#' @param tol Convergence tolerance on the largest absolute coefficient change
#'   in one sweep.
#'
#' @return A numeric matrix with \eqn{p} rows and one column per entry of
#'   `lambdas`, holding the coefficient vector at each penalty.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(200 * 8), 200, 8)
#' y <- X[, 1] - 0.5 * X[, 2] + rnorm(200, sd = 0.1)
#' fit <- lasso_path_r(X, y, c(0.2, 0.1, 0.05))
#' round(fit, 3)
#'
#' @seealso [lasso_path_cpp()], [tlma_weights()]
#' @export
lasso_path_r <- function(X, y, lambdas, max_iter = 1000L, tol = 1e-7) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  y <- as.numeric(y)
  lambdas <- as.numeric(lambdas)
  if (nrow(X) != length(y)) stop("'X' and 'y' have incompatible dimensions")
  if (length(lambdas) < 1L) stop("'lambdas' must contain at least one value")
  if (any(lambdas < 0)) stop("'lambdas' must be non-negative")

  n <- nrow(X)
  p <- ncol(X)
  xnorm <- colSums(X^2) / n
  out <- matrix(0, p, length(lambdas))
  beta <- numeric(p)
  ord <- order(lambdas, decreasing = TRUE)

  for (k in ord) {
    lambda <- lambdas[k]
    res <- y - as.numeric(X %*% beta)
    for (it in seq_len(max_iter)) {
      max_change <- 0
      for (j in seq_len(p)) {
        if (xnorm[j] < 1e-14) next
        bj <- beta[j]
        g <- sum(X[, j] * res) / n + xnorm[j] * bj
        bnew <- sign(g) * max(abs(g) - lambda, 0) / xnorm[j]
        d <- bnew - bj
        if (d != 0) {
          res <- res - d * X[, j]
          beta[j] <- bnew
          max_change <- max(max_change, abs(d))
        }
      }
      if (max_change < tol) break
    }
    out[, k] <- beta
  }
  out
}

#' Two-layer model averaging portfolio weights
#'
#' Estimates mean-variance portfolio weights by two-layer model averaging. A
#' library of \eqn{B} candidate portfolios is generated by drawing random
#' asset subpools of size \eqn{m} and solving a constant-response lasso on each
#' of them, with the candidates standardised to unit ex-ante risk. Candidates
#' are split into \eqn{G} contiguous groups; a mean-variance rule aggregates
#' the candidates inside each group, and a second layer aggregates the group
#' representatives with a mean-variance (\code{"mv"}), Sharpe-ratio
#' (\code{"mv_sr"}) or equal-weight (\code{"mv_ew"}) rule.
#'
#' The constant-response lasso solves
#' \deqn{\hat\beta_S = \arg\min_{\beta} \frac{1}{2T}\|r_c \mathbf{1} - R_S\beta\|_2^2 + \lambda\|\beta\|_1}
#' on the subpool \eqn{S} of size \eqn{m}, where the constant
#' \eqn{r_c = (1+\theta)/\sqrt{\theta}} is built from the ex-ante squared Sharpe
#' ratio \eqn{\theta = \mu^\top \Sigma^{-1} \mu} of the training panel. Because
#' every candidate is afterwards rescaled to unit risk, the level of \eqn{r_c}
#' only interacts with the penalty through the sparsity of the solution.
#'
#' @param R Numeric return matrix with \eqn{T} rows (periods) and \eqn{N}
#'   columns (assets). Missing values are not allowed.
#' @param F Optional matrix of factor returns with \eqn{T} rows. When supplied,
#'   the candidates are built on the residuals of a multivariate regression of
#'   \code{R} on \code{F}, and the factor position implied by the construction
#'   (the tangency portfolio in factor space minus the beta hedge of the stock
#'   position) is added and returned in \code{factor_weights}.
#' @param m Size of each random asset subpool.
#' @param B Number of candidate portfolios.
#' @param G Number of groups used in the outer layer.
#' @param rule Outer aggregation rule; one of \code{"mv"} (mean-variance),
#'   \code{"mv_sr"} (Sharpe-ratio proportional) or \code{"mv_ew"} (equal
#'   weight).
#' @param risk_target Target monthly risk (standard deviation) of the returned
#'   portfolio. When \code{NULL} the unit-risk direction is returned unscaled.
#' @param lambda Lasso penalty. When \code{NULL} it is chosen by
#'   \code{lambda_rule}.
#' @param lambda_rule How to choose the penalty when \code{lambda} is
#'   \code{NULL}: \code{"cv"} calibrates it by five-fold cross-validation so
#'   that the held-out risk is close to one, \code{"relative"} uses
#'   \code{relambda} times the null penalty.
#' @param relambda Fraction of the null penalty used by the
#'   \code{"relative"} rule.
#' @param nlambda Number of penalties on the cross-validation grid.
#' @param nfold Number of cross-validation folds.
#' @param shrinkage Logical; use the Ledoit-Wolf shrinkage covariance instead of
#'   the sample covariance when standardising candidates and aggregating.
#' @param seed Optional integer seed for the subpool draws.
#'
#' @return A list with components
#' \describe{
#'   \item{weights}{Named numeric vector of length \eqn{N} with the estimated
#'     stock weights.}
#'   \item{factor_weights}{Named numeric vector of factor positions, or
#'     \code{NULL} when \code{F} is not supplied.}
#'   \item{risk}{Ex-ante monthly risk of the combined stock and factor
#'     position.}
#'   \item{candidates}{The \eqn{N \times B} matrix of unit-risk candidate
#'     portfolios.}
#'   \item{candidate_returns}{The \eqn{T \times B} matrix of candidate returns.}
#'   \item{group}{Integer vector of length \eqn{B} assigning candidates to
#'     groups.}
#'   \item{group_weights}{The \eqn{B \times G} matrix of inner-layer weights.}
#'   \item{layer_weights}{Numeric vector of length \eqn{G} with the outer-layer
#'     weights.}
#'   \item{group_returns}{The \eqn{T \times G} matrix of group returns.}
#'   \item{theta_u}{Estimated squared Sharpe ratio of the residual panel.}
#'   \item{theta_f}{Estimated squared Sharpe ratio of the factor model.}
#'   \item{lambda}{Penalty actually used.}
#'   \item{rule}{The outer aggregation rule.}
#' }
#'
#' @examples
#' set.seed(2)
#' R <- matrix(rnorm(120 * 12, 0.008, 0.05), 120, 12)
#' fit <- tlma_weights(R, m = 4, B = 20, G = 5, rule = "mv", risk_target = 0.04)
#' round(fit$weights, 3)
#' fit$layer_weights
#'
#' @seealso [tlma_backtest()], [lasso_path_cpp()]
#' @export
tlma_weights <- function(R, F = NULL, m = 10L, B = 100L, G = 10L,
                         rule = c("mv", "mv_sr", "mv_ew"),
                         risk_target = NULL, lambda = NULL,
                         lambda_rule = c("cv", "relative"), relambda = 0.1,
                         nlambda = 25L, nfold = 5L, shrinkage = TRUE,
                         seed = NULL) {
  rule <- match.arg(rule)
  lambda_rule <- match.arg(lambda_rule)
  R <- .check_returns(R)
  N <- ncol(R)
  T <- nrow(R)
  m <- as.integer(m)
  B <- as.integer(B)
  G <- as.integer(G)
  if (m < 1L || m > N) stop("'m' must be between 1 and the number of assets")
  if (B < 1L) stop("'B' must be a positive integer")
  if (G < 1L) stop("'G' must be a positive integer")

  inp <- .estimation_inputs(R, F, shrinkage)
  rc <- .rc_from_theta(inp$theta_u)
  lam <- lambda %||% .select_lambda(inp$U, rep(rc, T), lambda_rule, relambda,
                                    nlambda, nfold)

  fam <- .tlma_family(inp$U, m, B, G, lam, rc, shrinkage, seed)
  cvec <- .outer_weights(fam$GR, rule)
  v <- as.numeric(fam$V %*% (fam$A %*% cvec))
  pos <- .portfolio_from_direction(v, inp, risk_target)
  names(pos$weights) <- colnames(R)

  list(
    weights = pos$weights,
    factor_weights = pos$factor_weights,
    risk = pos$risk,
    candidates = fam$V,
    candidate_returns = fam$CR,
    group = fam$gid,
    group_weights = fam$A,
    layer_weights = cvec,
    group_returns = fam$GR,
    theta_u = inp$theta_u,
    theta_f = inp$theta_f,
    lambda = lam,
    rule = rule
  )
}

#' Rolling backtest of TLMA against benchmark portfolios
#'
#' Re-estimates the portfolio weights every period on a rolling window of past
#' returns and records the out-of-sample return of each method on the following
#' period. The candidate library is generated once per rebalancing date and
#' shared by the three TLMA rules, so that the comparison isolates the effect
#' of the aggregation rule; every benchmark is estimated from the same window
#' and rescaled to the same risk target.
#'
#' @param R Numeric return matrix with \eqn{T} rows (periods) and \eqn{N}
#'   columns (assets).
#' @param F Optional factor return matrix with \eqn{T} rows, passed on to
#'   [tlma_weights()]. When supplied, the TLMA and \code{"maxser"} positions
#'   carry the factor layer, the \code{"factor"} benchmark holds the
#'   factors only, and the remaining benchmarks stay stock-only.
#' @param window Number of past periods used for estimation at each date.
#' @param methods Character vector of methods to evaluate. \code{"tlma_mv"},
#'   \code{"tlma_sr"} and \code{"tlma_ew"} are the three aggregation rules of
#'   the two-layer estimator; \code{"maxser"} is the single-pool
#'   constant-response lasso of the same family; \code{"mv_p"} and
#'   \code{"mv_ls"} are the tangency portfolio built on the sample and on the
#'   shrinkage covariance; \code{"gmv_p"} and \code{"gmv_ls"} are the two
#'   minimum-variance portfolios; \code{"kz"} is the Kan and Zhou (2007)
#'   three-fund portfolio, estimated on the sample moments; \code{"factor"} holds the factor tangency position
#'   with no stock exposure; and \code{"ew"} is equal weight.
#'   The two plug-in rules \code{"mv_p"} and \code{"gmv_p"}
#'   invert the sample covariance and are only defined when
#'   \code{window} exceeds the number of assets; when it does not,
#'   they are dropped from the run with a warning.
#' @param m Size of each random asset subpool.
#' @param B Number of candidate portfolios.
#' @param G Number of groups used in the outer layer.
#' @param risk_target Target monthly risk to which every method is rescaled.
#' @param lambda Lasso penalty; chosen internally when \code{NULL}.
#' @param lambda_rule Penalty selection rule, as in [tlma_weights()].
#' @param relambda Fraction of the null penalty for the \code{"relative"} rule.
#' @param nlambda Number of penalties on the cross-validation grid.
#' @param nfold Number of cross-validation folds.
#' @param cost Proportional transaction cost charged on turnover.
#' @param shrinkage Logical; use the Ledoit-Wolf shrinkage covariance.
#' @param seed Optional integer seed for the subpool draws.
#'
#' @return A list with components
#' \describe{
#'   \item{returns}{A matrix of out-of-sample returns, one column per method.}
#'   \item{wealth}{A matrix of cumulative wealth indices, one column per
#'     method.}
#'   \item{stats}{A data frame with the annualised Sharpe ratio, monthly mean,
#'     monthly volatility, cumulative return and average turnover of each
#'     method.}
#'   \item{weights}{An array of estimated stock weights, indexed by date, asset
#'     and method.}
#'   \item{factor_weights}{An array of estimated factor positions with the same
#'     first and third dimensions as \code{weights}, or \code{NULL} when
#'     \code{F} is not supplied.}
#' }
#'
#' @examples
#' \dontrun{
#' data(djia30)
#' bt <- tlma_backtest(djia30$R, djia30$F, window = 60, m = 8, B = 40, G = 8,
#'                     risk_target = 0.04)
#' bt$stats
#' }
#'
#' @seealso [tlma_weights()]
#' @export
tlma_backtest <- function(R, F = NULL, window = 60L,
                          methods = c("tlma_mv", "tlma_sr", "tlma_ew",
                                      "maxser", "mv_p", "mv_ls", "gmv_p",
                                      "gmv_ls", "kz", "factor", "ew"),
                          m = 10L, B = 100L, G = 10L, risk_target = 0.04,
                          lambda = NULL, lambda_rule = c("cv", "relative"),
                          relambda = 0.1, nlambda = 25L, nfold = 5L,
                          cost = 0, shrinkage = TRUE, seed = NULL) {
  lambda_rule <- match.arg(lambda_rule)
  R <- .check_returns(R)
  T <- nrow(R)
  N <- ncol(R)
  if (!is.null(F)) {
    F <- as.matrix(F)
    if (!is.numeric(F)) stop("'F' must be a numeric matrix of factor returns")
    if (nrow(F) != T) stop("'R' and 'F' must have the same number of rows")
    if (is.null(rownames(F))) rownames(F) <- rownames(R)
    if (is.null(colnames(F))) colnames(F) <- paste0("F", seq_len(ncol(F)))
    storage.mode(F) <- "double"
  }
  K <- if (is.null(F)) 0L else ncol(F)
  window <- as.integer(window)
  if (window < 2L || window >= T) stop("'window' must be between 2 and T - 1")
  methods <- unique(methods)
  known <- c("tlma_mv", "tlma_sr", "tlma_ew", "maxser", "mv_p", "mv_ls",
             "gmv_p", "gmv_ls", "kz", "factor", "ew")
  if (any(!methods %in% known)) {
    stop("unknown method(s): ", paste(setdiff(methods, known), collapse = ", "))
  }
  w_p <- methods %in% c("mv_p", "gmv_p")
  if (any(w_p) && window < N) {
    methods <- methods[!w_p]
    warning("window (", window, ") is shorter than the number of assets (", N,
            "): the sample covariance is singular, so 'mv_p' and 'gmv_p' are ",
            "dropped from this run", call. = FALSE)
  }

  dates <- rownames(R)
  if (is.null(dates)) dates <- as.character(seq_len(T))
  eval_dates <- dates[(window + 1L):T]
  rets <- matrix(NA_real_, length(eval_dates), length(methods),
                 dimnames = list(eval_dates, methods))
  wts <- array(NA_real_, dim = c(length(eval_dates), N, length(methods)),
               dimnames = list(eval_dates, colnames(R), methods))
  fwt <- if (K == 0L) NULL else {
    array(NA_real_, dim = c(length(eval_dates), K, length(methods)),
          dimnames = list(eval_dates, colnames(F), methods))
  }
  prev <- matrix(0, N, length(methods), dimnames = list(colnames(R), methods))
  prev_f <- matrix(0, K, length(methods))
  turn_mat <- matrix(0, length(eval_dates), length(methods))
  need_family <- any(methods %in% c("tlma_mv", "tlma_sr", "tlma_ew"))
  need_lasso <- any(methods %in% c("tlma_mv", "tlma_sr", "tlma_ew",
                                   "maxser"))

  for (i in seq_along(eval_dates)) {
    t <- window + i
    tr <- R[(t - window):(t - 1L), , drop = FALSE]
    tf <- if (K > 0L) F[(t - window):(t - 1L), , drop = FALSE] else NULL
    inp <- .estimation_inputs(tr, tf, shrinkage)
    rc <- .rc_from_theta(inp$theta_u)
    lam <- NULL
    if (need_lasso) {
      lam <- lambda %||% .select_lambda(inp$U, rep(rc, nrow(tr)), lambda_rule,
                                        relambda, nlambda, nfold)
    }
    fam <- NULL
    if (need_family) fam <- .tlma_family(inp$U, m, B, G, lam, rc, shrinkage, seed)

    for (j in seq_along(methods)) {
      pos <- .weights_one(inp, methods[j], m, B, G, risk_target, shrinkage, seed,
                          fam, lam)
      w <- pos$weights
      wf <- if (is.null(pos$factor_weights)) numeric(K) else pos$factor_weights
      turn <- sum(abs(w - prev[, j]))
      if (K > 0L) turn <- turn + sum(abs(wf - prev_f[, j]))
      turn_mat[i, j] <- turn
      rets[i, j] <- sum(w * R[t, ]) +
        (if (K > 0L) sum(wf * F[t, ]) else 0) - cost * turn
      wts[i, , j] <- w
      prev[, j] <- w
      if (K > 0L) {
        fwt[i, , j] <- wf
        prev_f[, j] <- wf
      }
    }
  }

  wealth <- matrix(NA_real_, nrow(rets), ncol(rets), dimnames = dimnames(rets))
  for (j in seq_along(methods)) wealth[, j] <- cumprod(1 + rets[, j])
  stats <- data.frame(
    method = methods,
    sharpe = sqrt(12) * colMeans(rets) / apply(rets, 2L, sd),
    mean_monthly = 100 * colMeans(rets),
    vol_monthly = 100 * apply(rets, 2L, sd),
    cum_return = 100 * (wealth[nrow(wealth), ] - 1),
    turnover = colMeans(turn_mat),
    row.names = NULL
  )
  list(returns = rets, wealth = wealth, stats = stats, weights = wts,
       factor_weights = fwt)
}
