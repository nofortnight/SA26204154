## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  echo = TRUE, message = FALSE, warning = FALSE,
  fig.align = "center", fig.width = 6.5, fig.height = 4
)
set.seed(2026)
library(SA26204154)

## ----data-panel---------------------------------------------------------------
data(djia30)
R <- djia30$R
F <- djia30$F
cat("assets :", ncol(R), "\n")
cat("months :", nrow(R), " (", rownames(R)[1], " to ", rownames(R)[nrow(R)], ")\n", sep = "")
cat("factors:", paste(colnames(F), collapse = ", "), "\n")

## ----data-summary-------------------------------------------------------------
panel <- rbind(
  `mean (%/month)` = round(100 * colMeans(cbind(R, F)), 3),
  `sd (%/month)`   = round(100 * apply(cbind(R, F), 2, sd), 3)
)
knitr::kable(t(panel[, c(1:4, ncol(panel) - 2, ncol(panel) - 1, ncol(panel))]),
             caption = "Four representative assets and the three factors.")

## ----weights-one--------------------------------------------------------------
win <- R[421:480, ]
winF <- F[421:480, ]
fit <- tlma_weights(win, winF, m = 15L, B = 400L, G = 40L,
                    rule = "mv", risk_target = 0.05, seed = 1)
c(theta_u = fit$theta_u, theta_f = fit$theta_f,
  lambda = fit$lambda, risk = fit$risk)

## ----weights-inspect----------------------------------------------------------
cat("candidates      :", ncol(fit$candidates), "\n")
cat("candidates/group:", paste(table(fit$group)[1:4], collapse = " "), "...\n")
cat("outer weights   :", paste(round(summary(fit$layer_weights), 3), collapse = " "), "\n")
cat("assets held     :", sum(fit$weights != 0), "of", length(fit$weights), "\n")
cat("gross exposure  :", round(sum(abs(fit$weights)), 2), "\n")
cat("factor position :", paste(names(fit$factor_weights),
                               round(fit$factor_weights, 3), sep = "=", collapse = "  "), "\n")

## ----kernel-agree-------------------------------------------------------------
set.seed(7)
X <- matrix(rnorm(240 * 20), 240, 20)
X[, 1:3] <- X[, 1:3] + rnorm(240)
y <- X[, 1] - 0.6 * X[, 2] + 0.3 * X[, 3] + rnorm(240, sd = 0.5)
lam <- 10^seq(log10(0.6), log10(0.02), length.out = 25)

b_r <- lasso_path_r(X, y, lam)
b_c <- lasso_path_cpp(X, y, lam)
cat("max |R - C++|        :", format(max(abs(b_r - b_c)), digits = 3), "\n")
cat("non-zero at smallest :", sum(b_c[, 25] != 0), "of 20\n")

## ----kernel-timing------------------------------------------------------------
bench <- function(p, reps = 20, reps_c = 1000) {
  set.seed(11)
  Xp <- matrix(rnorm(240 * p), 240, p)
  yp <- Xp[, 1] - 0.5 * Xp[, 2] + rnorm(240)
  lp <- 10^seq(log10(0.8), log10(0.02), length.out = 25)
  timeit <- function(g, n) {
    t0 <- proc.time()[["elapsed"]]
    for (i in seq_len(n)) g()
    (proc.time()[["elapsed"]] - t0) / n
  }
  t_r <- timeit(function() lasso_path_r(Xp, yp, lp), reps)
  t_c <- timeit(function() lasso_path_cpp(Xp, yp, lp), reps_c)
  data.frame(p = p, R_ms = 1000 * t_r, Cpp_ms = 1000 * t_c, ratio = t_r / t_c)
}
knitr::kable(do.call(rbind, lapply(c(20, 50, 100), bench)), digits = 3,
             caption = "Time of one full penalty path (25 penalties, 240 observations), average of repeated runs.")

## ----cost-real----------------------------------------------------------------
cost_of <- function(methods) {
  t0 <- proc.time()[["elapsed"]]
  invisible(tlma_backtest(R, F, window = 60L, methods = methods, m = 20L,
                          B = 400L, G = 40L, nlambda = 20L, nfold = 4L,
                          risk_target = 0.05, seed = 42))
  proc.time()[["elapsed"]] - t0
}
n_dates <- nrow(tlma_backtest(R, F, window = 60L, methods = "ew", m = 4L,
                              B = 4L, G = 2L, nlambda = 3L, nfold = 2L)$wealth)
groups <- list(
  "equal weights"     = "ew",
  "eight benchmarks"  = c("ew", "mv_p", "mv_ls", "gmv_p", "gmv_ls", "kz",
                          "factor", "maxser"),
  "TLMA, one rule"    = "tlma_mv",
  "TLMA, three rules" = c("tlma_mv", "tlma_sr", "tlma_ew")
)
el <- vapply(groups, cost_of, numeric(1))
knitr::kable(data.frame(run = names(el), ms = round(1000 * el / n_dates, 2),
                        seconds = round(el, 1)),
             row.names = FALSE, col.names = c("run", "ms per rebalance",
                                              "s in total"),
             caption = paste0("Cost of one rebalancing date on the Dow panel at ",
                              "the settings below, ", n_dates,
                              " dates. Timings depend on the machine."))

## ----sim-design---------------------------------------------------------------
sim_panel <- function(T, N = 100, nsignal = 20, seed = 1,
                      mu_f = 0.002, sd_f = 0.0443, sd_e = 0.0655, rho = 0.034,
                      alpha_sig = 0.021) {
  set.seed(seed)
  beta <- stats::runif(N, 0.6, 1.4)
  alpha <- numeric(N)
  alpha[sample.int(N, nsignal)] <- alpha_sig
  S <- sd_e^2 * ((1 - rho) * diag(N) + rho * matrix(1, N, N))
  f <- stats::rnorm(T, mu_f, sd_f)
  E <- matrix(stats::rnorm(T * N), T, N) %*% chol(S)
  R <- sweep(outer(f, beta), 2L, alpha, "+") + E
  colnames(R) <- paste0("A", seq_len(N))
  Fm <- matrix(f, T, 1, dimnames = list(NULL, "MKT"))
  mu <- c(alpha + mu_f * beta, mu_f)
  Sig <- rbind(cbind(sd_f^2 * tcrossprod(beta) + S, sd_f^2 * beta),
               c(sd_f^2 * beta, sd_f^2))
  list(R = R, F = Fm, mu = mu, Sigma = Sig,
       theta_u_true = as.numeric(crossprod(alpha, solve(S, alpha))))
}

## ----sim-calibration----------------------------------------------------------
sim <- sim_panel(480, seed = 1)

panel_moments <- function(Rm, Fm) {
  B <- solve(crossprod(Fm), crossprod(Fm, Rm))
  U <- Rm - Fm %*% B
  c(asset_sd = 100 * mean(apply(Rm, 2, sd)),
    factor_sd = 100 * sd(Fm[, 1]),
    resid_sd = 100 * mean(apply(U, 2, sd)),
    resid_cor = mean(cor(U)[upper.tri(cor(U))]))
}
cm <- rbind(panel = panel_moments(R, F),
            simulated = panel_moments(sim$R, sim$F))
knitr::kable(t(cm), digits = 3,
             caption = "Second moments of the Dow Jones panel and of one simulated panel (% per month).")

## ----sim-run------------------------------------------------------------------
run_rep <- function(i, alpha_sig = 0.021, methods = NULL,
                    m = 20L, B = 400L, G = 40L) {
  d <- sim_panel(480, seed = 1000 + i, alpha_sig = alpha_sig)
  bt <- tlma_backtest(d$R[1:241, ], d$F[1:241, ], window = 240, methods = methods,
                      m = m, B = B, G = G, risk_target = 0.04,
                      nlambda = 20L, nfold = 4L, seed = i)
  W <- rbind(bt$weights[1, , , drop = TRUE],
             t(bt$factor_weights[1, , , drop = TRUE]))
  rownames(W) <- NULL
  mp <- as.numeric(crossprod(d$mu, W))
  vp <- colSums(W * (d$Sigma %*% W))
  theta_star <- as.numeric(crossprod(d$mu, solve(d$Sigma, d$mu)))
  data.frame(method = colnames(W), sharpe = sqrt(12) * mp / sqrt(vp),
             risk = 100 * sqrt(vp), oracle = sqrt(12 * theta_star), rep = i)
}

methods <- c("tlma_mv", "tlma_sr", "tlma_ew", "maxser", "mv_p", "mv_ls",
             "gmv_p", "gmv_ls", "kz", "factor", "ew")
cols <- c(tlma_mv = "black", tlma_sr = "steelblue", tlma_ew = "darkgreen",
          maxser = "firebrick", mv_p = "orange", mv_ls = "goldenrod",
          gmv_p = "purple", gmv_ls = "brown", kz = "deeppink",
          factor = "grey40", ew = "darkcyan")
simres <- do.call(rbind, lapply(1:20, run_rep, methods = methods))

agg <- function(x) {
  s <- aggregate(cbind(sharpe, risk) ~ method, x, mean)
  se <- aggregate(sharpe ~ method, x, function(v) sd(v) / sqrt(length(v)))
  s$se <- se$sharpe
  s[order(-s$sharpe), ]
}
tab <- agg(simres)
knitr::kable(tab, digits = 3, row.names = FALSE,
             col.names = c("method", "Sharpe (annualised)", "risk (%/month)", "s.e."),
             caption = "Population Sharpe ratio and risk over 20 repetitions, 4% monthly risk target.")

## ----sim-paired---------------------------------------------------------------
wide <- reshape(simres[, c("method", "sharpe", "rep")], idvar = "rep",
                timevar = "method", direction = "wide")
d <- wide$sharpe.tlma_ew - wide$sharpe.tlma_mv
c(difference = mean(d), se = sd(d) / sqrt(length(d)))

## ----sim-efficiency-----------------------------------------------------------
eff <- aggregate(sharpe ~ method, simres, mean)
oracle <- mean(tapply(simres$oracle, simres$rep, function(v) v[1]))
eff$loss <- oracle - eff$sharpe
eff$risk_ratio <- (oracle / eff$sharpe)^2
eff$werr <- 2 * (1 - eff$sharpe / oracle)
eff <- eff[order(-eff$sharpe), ]
knitr::kable(eff[, c("method", "sharpe", "loss", "risk_ratio", "werr")],
             digits = 3, row.names = FALSE,
             col.names = c("method", "Sharpe", "Sharpe loss", "risk ratio",
                           "weight error"),
             caption = paste0("Positions evaluated at the population moments, ",
                              "20 repetitions. The oracle attains a Sharpe ratio of ",
                              round(oracle, 2), "; the last three columns are exact ",
                              "transformations of the Sharpe column."))

## ----sim-theta----------------------------------------------------------------
theta_check <- t(sapply(1:20, function(i) {
  d <- sim_panel(480, seed = 1000 + i, alpha_sig = 0.021)
  fit <- tlma_weights(d$R[1:240, ], d$F[1:240, ], m = 20L, B = 4L, G = 2L,
                      rule = "mv", nlambda = 2L, nfold = 2L, seed = i)
  c(truth = d$theta_u_true, estimate = fit$theta_u, factor = fit$theta_f)
}))
rc <- function(theta) (1 + theta) / sqrt(theta)
theta_f_true <- 0.002^2 / 0.0443^2
theta_tab <- data.frame(
  quantity = c("theta_u", "theta_f", "r_c"),
  population = c(mean(theta_check[, "truth"]), theta_f_true,
                 rc(mean(theta_check[, "truth"]))),
  estimate = c(mean(theta_check[, "estimate"]), mean(theta_check[, "factor"]),
               mean(rc(theta_check[, "estimate"])))
)
theta_fmt <- function(x) {
  vapply(x, function(v) formatC(v, format = "f", digits = if (v < 0.01) 5 else 3),
         character(1))
}
theta_tab[, -1] <- lapply(theta_tab[, -1], theta_fmt)
knitr::kable(theta_tab, row.names = FALSE,
             caption = "Residual squared Sharpe ratio, factor squared Sharpe ratio and the implied response constant: population values against the plug-in estimates of a 240-month window, 20 repetitions.")

## ----sim-snr------------------------------------------------------------------
grid <- expand.grid(alpha = c(0.014, 0.021, 0.028), rep = 1:10)
snr <- do.call(rbind, lapply(seq_len(nrow(grid)), function(k) {
  r <- run_rep(grid$rep[k], alpha_sig = grid$alpha[k], methods = methods)
  r$alpha <- grid$alpha[k]
  r
}))
snr_tab <- aggregate(sharpe ~ method + alpha, snr, mean)
snr_wide <- reshape(snr_tab, idvar = "method", timevar = "alpha",
                    direction = "wide")
names(snr_wide) <- c("method", paste0("alpha=", c(0.014, 0.021, 0.028)))
snr_wide <- snr_wide[order(-snr_wide[[4]]), ]
knitr::kable(snr_wide, digits = 3, row.names = FALSE,
             caption = "Population Sharpe ratio as the size of the cross-sectional intercept changes (10 repetitions per cell).")

## ----backtest-real------------------------------------------------------------
bt <- tlma_backtest(R, F, window = 60L, methods = methods,
                    m = 20L, B = 400L, G = 40L, risk_target = 0.05,
                    nlambda = 20L, nfold = 4L, seed = 42)
knitr::kable(bt$stats, digits = 3, row.names = FALSE,
             caption = "Out-of-sample performance on the Dow Jones panel, 1982-2016, monthly rebalancing, 5% risk target.")

## ----backtest-plot, fig.height = 4--------------------------------------------
wealth_plot <- function(x) {
  dts <- as.Date(paste0(rownames(x$wealth), "-01"))
  w <- rbind(rep(1, ncol(x$wealth)), x$wealth)
  matplot(c(dts[1] - 31, dts), w, type = "l", lty = 1, log = "y",
          xlab = "", ylab = "growth of one unit", col = cols[colnames(w)])
  legend("topleft", legend = colnames(w), col = cols[colnames(w)], lty = 1,
         bty = "n", cex = 0.75)
}
wealth_plot(bt)

## ----backtest-ff--------------------------------------------------------------
bt_ff <- tlma_backtest(ff100$R, ff100$F, window = 240L, methods = methods,
                       m = 20L, B = 400L, G = 40L, risk_target = 0.05,
                       nlambda = 20L, nfold = 4L, seed = 42)
knitr::kable(bt_ff$stats, digits = 3, row.names = FALSE,
             caption = "Out-of-sample performance on the Fama-French 10x10 portfolios, 1983-2026, monthly rebalancing, 5% risk target.")

## ----backtest-ff-plot, fig.height = 4-----------------------------------------
wealth_plot(bt_ff)

