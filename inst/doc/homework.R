## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE,
                      fig.align = "center", out.width = "90%",
                      fig.width = 6.5, fig.height = 4)
set.seed(123)

## ----hw0908-1-----------------------------------------------------------------
library(ggplot2)
data(iris)

## ----hw0908-2-----------------------------------------------------------------
tab <- data.frame(
  物种 = levels(iris$Species),
  平均花瓣长度 = tapply(
    iris$Petal.Length,
    iris$Species,
    mean
  )
)

knitr::kable(
  tab,
  row.names = FALSE,
  digits = 2,
  caption = "不同鸢尾花种类的平均花瓣长度"
)

## ----hw0908-3-----------------------------------------------------------------
ggplot(
  iris,
  aes(x = Species, y = Petal.Length)
) +
  geom_boxplot() +
  labs(
    title = "不同鸢尾花种类的花瓣长度",
    x = "鸢尾花种类",
    y = "花瓣长度"
  ) +
  theme_minimal()

## ----hw0908-4-----------------------------------------------------------------
fit <- aov(
  Petal.Length ~ Species,
  data = iris
)

summary(fit)

## ----hw0915-1-----------------------------------------------------------------
n <- 1000
u <- runif(n)

x_laplace <- ifelse(
  u <= 0.5,
  log(2 * u),
  -log(2 * (1 - u))
)

head(x_laplace)

## ----hw0915-2-----------------------------------------------------------------
hist(
  x_laplace,
  probability = TRUE,
  breaks = 40,
  ylim = c(0, 0.55),
  main = "Laplace(0,1): Empirical Distribution",
  xlab = "x",
  ylab = "Density"
)

curve(
  0.5 * exp(-abs(x)),
  from = min(x_laplace),
  to = max(x_laplace),
  add = TRUE,
  lwd = 2
)

## ----hw0915-3-----------------------------------------------------------------
x_values <- 0:4
p <- c(0.1, 0.2, 0.2, 0.2, 0.3)
cdf <- cumsum(p)

u <- runif(1000)

x_inverse <- ifelse(
  u <= cdf[1], x_values[1],
  ifelse(
    u <= cdf[2], x_values[2],
    ifelse(
      u <= cdf[3], x_values[3],
      ifelse(
        u <= cdf[4], x_values[4],
        x_values[5]
      )
    )
  )
)

## ----hw0915-4-----------------------------------------------------------------
freq_inverse <- table(
  factor(x_inverse, levels = x_values)
)

relative_inverse <- as.numeric(freq_inverse) / length(x_inverse)

result_inverse <- data.frame(
  x = x_values,
  Theoretical_Probability = p,
  Empirical_Relative_Frequency = relative_inverse
)

knitr::kable(
  result_inverse,
  digits = 4,
  caption = "Inverse Transform Method"
)

## ----hw0915-5-----------------------------------------------------------------
x_sample <- sample(
  x_values,
  size = 1000,
  replace = TRUE,
  prob = p
)

freq_sample <- table(
  factor(x_sample, levels = x_values)
)

relative_sample <- as.numeric(freq_sample) / length(x_sample)

result_sample <- data.frame(
  x = x_values,
  Theoretical_Probability = p,
  Empirical_Relative_Frequency = relative_sample
)

knitr::kable(
  result_sample,
  digits = 4,
  caption = "R sample() Function"
)

## ----hw0915-6-----------------------------------------------------------------
r_beta_ar <- function(n, a, b) {
  if (a <= 1 || b <= 1) {
    stop("This implementation requires a > 1 and b > 1.")
  }

  mode <- (a - 1) / (a + b - 2)
  M <- dbeta(mode, a, b)

  sample <- numeric(n)
  k <- 0

  while (k < n) {
    y <- runif(n - k)
    u <- runif(n - k)

    accepted <- u <= dbeta(y, a, b) / M
    accepted_y <- y[accepted]

    if (length(accepted_y) > 0) {
      new_k <- min(k + length(accepted_y), n)
      sample[(k + 1):new_k] <- accepted_y[1:(new_k - k)]
      k <- new_k
    }
  }

  sample
}

## ----hw0915-7-----------------------------------------------------------------
beta_sample <- r_beta_ar(
  n = 1000,
  a = 3,
  b = 2
)

## ----hw0915-8-----------------------------------------------------------------
hist(
  beta_sample,
  probability = TRUE,
  breaks = 40,
  main = "Beta(3,2): Acceptance-Rejection Sampling",
  xlab = "x",
  ylab = "Density",
  xlim = c(0, 1)
)

curve(
  dbeta(x, 3, 2),
  from = 0,
  to = 1,
  add = TRUE,
  lwd = 2
)

## ----hw0915-9-----------------------------------------------------------------
r_normal_mixture <- function(n, p1) {
  z <- rbinom(n, size = 1, prob = p1)

  x <- numeric(n)

  x[z == 1] <- rnorm(sum(z == 1), mean = 0, sd = 1)
  x[z == 0] <- rnorm(sum(z == 0), mean = 3, sd = 1)

  x
}

## ----hw0915-10----------------------------------------------------------------
n <- 1000
p1 <- 0.75

x_mix <- r_normal_mixture(n, p1)

## ----hw0915-11----------------------------------------------------------------
hist(
  x_mix,
  probability = TRUE,
  breaks = 35,
  main = "Normal Mixture, p1 = 0.75",
  xlab = "x",
  ylab = "Density"
)

curve(
  p1 * dnorm(x, 0, 1) +
    (1 - p1) * dnorm(x, 3, 1),
  from = min(x_mix),
  to = max(x_mix),
  add = TRUE,
  lwd = 2
)

## ----hw0915-12----------------------------------------------------------------
p_values <- c(0.10, 0.25, 0.50, 0.75, 0.90)

par(mfrow = c(2, 3))

for (p1 in p_values) {
  x <- r_normal_mixture(1000, p1)

  hist(
    x,
    probability = TRUE,
    breaks = 40,
    main = paste("p1 =", p1),
    xlab = "x",
    ylab = "Density"
  )

  curve(
    p1 * dnorm(x, 0, 1) +
      (1 - p1) * dnorm(x, 3, 1),
    from = min(x),
    to = max(x),
    add = TRUE,
    lwd = 2
  )
}

par(mfrow = c(1, 1))

## ----hw0915-13----------------------------------------------------------------
n <- 1000
r <- 4
beta <- 2

lambda <- rgamma(
  n,
  shape = r,
  rate = beta
)

y <- rexp(
  n,
  rate = lambda
)

head(y)

## ----hw0922-1-----------------------------------------------------------------
mc_beta_cdf <- function(x, n = 10000) {
  if (length(x) != 1 || x <= 0 || x >= 1) {
    stop("x must be a single value in (0, 1).")
  }

  u <- runif(n, min = 0, max = x)

  y <- x * dbeta(u, shape1 = 3, shape2 = 3)

  estimate <- mean(y)
  se <- sd(y) / sqrt(n)

  c(
    estimate = estimate,
    se = se
  )
}

## ----hw0922-2-----------------------------------------------------------------
x_values <- seq(0.1, 0.9, by = 0.1)
n_mc <- 10000

mc_result <- t(
  sapply(
    x_values,
    mc_beta_cdf,
    n = n_mc
  )
)

pbeta_value <- pbeta(
  x_values,
  shape1 = 3,
  shape2 = 3
)

beta_cdf_result <- data.frame(
  x = x_values,
  MC_Estimate = mc_result[, "estimate"],
  SE = mc_result[, "se"],
  CI_Lower = mc_result[, "estimate"] - 1.96 * mc_result[, "se"],
  CI_Upper = mc_result[, "estimate"] + 1.96 * mc_result[, "se"],
  pbeta = pbeta_value,
  Absolute_Error = abs(
    mc_result[, "estimate"] - pbeta_value
  )
)

beta_cdf_result$In_95CI <-
  beta_cdf_result$pbeta >= beta_cdf_result$CI_Lower &
  beta_cdf_result$pbeta <= beta_cdf_result$CI_Upper

knitr::kable(
  beta_cdf_result,
  digits = 6,
  caption = "Beta(3,3) CDF 的 Monte Carlo 估计与 pbeta 比较"
)

## ----hw0922-3-----------------------------------------------------------------
cov_theory <- exp(1) - (exp(1) - 1)^2

var_single_theory <- (exp(2) - 1) / 2 - (exp(1) - 1)^2

var_sum_theory <- 2 * var_single_theory + 2 * cov_theory

var_av_theory <- var_sum_theory / 4

reduction_theory <- 100 * (1 - 2 * var_av_theory / var_single_theory)

result_6_6 <- data.frame(
  Quantity = c(
    "Cov(e^U, e^(1-U))",
    "Var(e^U)",
    "Var(e^U + e^(1-U))",
    "Variance reduction (%)"
  ),
  Theory = c(
    cov_theory,
    var_single_theory,
    var_sum_theory,
    reduction_theory
  )
)

knitr::kable(
  result_6_6,
  digits = 7,
  caption = "反变量方法的理论计算"
)

## ----hw0922-4-----------------------------------------------------------------
n <- 100000

theta_exact <- dnorm(1) + 1 - pnorm(1)
A <- 1 - pnorm(1)
lambda <- 1.2316

g <- function(x) {
  x^2 * dnorm(x)
}

f1 <- function(x) {
  dnorm(x) / A
}

f2 <- function(x) {
  lambda * exp(-lambda * (x - 1))
}

# f1: 截断标准正态
u1 <- runif(n)
x1 <- qnorm(pnorm(1) + A * u1)
w1 <- g(x1) / f1(x1)
theta_f1 <- mean(w1)
var_f1_emp <- var(w1)

second_f1 <- A * integrate(
  function(x) x^4 * dnorm(x),
  lower = 1,
  upper = Inf
)$value
var_f1_theory <- second_f1 - theta_exact^2

# f2: 平移指数
x2 <- 1 + rexp(n, rate = lambda)
w2 <- g(x2) / f2(x2)
theta_f2 <- mean(w2)
var_f2_emp <- var(w2)

second_f2 <- integrate(
  function(x) {
    x^4 / (2 * pi * lambda) *
      exp(-x^2 + lambda * (x - 1))
  },
  lower = 1,
  upper = Inf
)$value
var_f2_theory <- second_f2 - theta_exact^2

q613_result <- data.frame(
  Importance_Function = c(
    "f1: truncated normal",
    "f2: shifted exponential"
  ),
  Estimate = c(theta_f1, theta_f2),
  Theoretical_Value = c(theta_exact, theta_exact),
  Empirical_Variance = c(var_f1_emp, var_f2_emp),
  Theoretical_Variance = c(var_f1_theory, var_f2_theory),
  Empirical_SE = c(sqrt(var_f1_emp / n), sqrt(var_f2_emp / n))
)

names(q613_result) <- c(
  "方法", "估计值", "理论值", "模拟方差", "理论方差", "模拟标准误"
)

knitr::kable(
  q613_result,
  digits = 8,
  caption = "两种重要函数的理论与模拟比较"
)

## ----hw0922-5-----------------------------------------------------------------
theta_exact <- integrate(
  function(x) exp(-x) / (1 + x^2),
  lower = 0,
  upper = 1
)$value

M <- 10000
k <- 5
m <- M / k
B <- 500

a <- (0:(k - 1)) / k
b <- (1:k) / k

p_stratum <- (exp(-a) - exp(-b)) / (1 - exp(-1))

p_stratum

sum(p_stratum)

h <- function(x) {
  (1 - exp(-1)) / (1 + x^2)
}

ordinary_est <- numeric(B)
stratified_est <- numeric(B)

for (b_rep in seq_len(B)) {
  # 普通重要抽样
  u <- runif(M)
  x <- -log(1 - (1 - exp(-1)) * u)
  ordinary_est[b_rep] <- mean(h(x))

  # 分层重要抽样
  stratum_est <- numeric(k)

  for (j in seq_len(k)) {
    u_j <- runif(m)
    x_j <- -log(
      exp(-a[j]) - u_j * (exp(-a[j]) - exp(-b[j]))
    )
    stratum_est[j] <- mean(h(x_j))
  }

  stratified_est[b_rep] <- sum(p_stratum * stratum_est)
}

## ----hw0922-6-----------------------------------------------------------------
# 普通重要抽样的单次权重方差
var_is <- integrate(
  function(x) h(x)^2 * exp(-x) / (1 - exp(-1)),
  lower = 0,
  upper = 1
)$value - theta_exact^2

# 各层条件方差
cond_var <- numeric(k)

for (j in seq_len(k)) {
  cond_mean <- integrate(
    function(x) h(x) * exp(-x) / (exp(-a[j]) - exp(-b[j])),
    lower = a[j],
    upper = b[j]
  )$value

  cond_second <- integrate(
    function(x) h(x)^2 * exp(-x) / (exp(-a[j]) - exp(-b[j])),
    lower = a[j],
    upper = b[j]
  )$value

  cond_var[j] <- cond_second - cond_mean^2
}

var_si <- sum(p_stratum^2 * cond_var) / m

se_is_theory <- sqrt(var_is / M)
se_si_theory <- sqrt(var_si)

variance_reduction <- 100 * (1 - var_si / (var_is / M))
se_reduction <- 100 * (1 - se_si_theory / se_is_theory)

## ----hw0922-7-----------------------------------------------------------------
q615_result <- data.frame(
  Method = c(
    "Ordinary importance sampling",
    "Corrected stratified importance sampling"
  ),
  Mean_Estimate = c(
    mean(ordinary_est),
    mean(stratified_est)
  ),
  Absolute_Error = c(
    abs(mean(ordinary_est) - theta_exact),
    abs(mean(stratified_est) - theta_exact)
  ),
  Empirical_SD = c(
    sd(ordinary_est),
    sd(stratified_est)
  ),
  Theoretical_SE = c(
    se_is_theory,
    se_si_theory
  )
)

names(q615_result) <- c(
  "方法", "平均估计值", "绝对误差", "经验标准差", "理论标准误"
)

knitr::kable(
  q615_result,
  digits = 8,
  caption = "普通重要抽样与修正后的分层重要抽样比较"
)

## ----hw0922-8-----------------------------------------------------------------
n_values <- c(10000, 20000, 40000, 60000, 80000)

B <- 30
K_batch <- 20

benchmark_quick_sort <- function(n_values, B = 30, K_batch = 20) {
  result <- matrix(
    NA_real_,
    nrow = B,
    ncol = length(n_values)
  )

  for (j in seq_along(n_values)) {
    n <- as.integer(n_values[j])

    for (b in seq_len(B)) {
      x_list <- vector("list", K_batch)

      for (k in seq_len(K_batch)) {
        x_list[[k]] <- sample(
          seq_len(n),
          size = n,
          replace = FALSE
        )
      }

      elapsed <- system.time({
        for (k in seq_len(K_batch)) {
          invisible(
            sort(
              x_list[[k]],
              method = "quick"
            )
          )
        }
      })[["elapsed"]]

      result[b, j] <- elapsed / K_batch
    }
  }

  list(
    mean_time = colMeans(result),
    sd_time = apply(result, 2, sd),
    raw_time = result
  )
}

qsort_benchmark <- benchmark_quick_sort(
  n_values = n_values,
  B = B,
  K_batch = K_batch
)

a_n <- qsort_benchmark$mean_time
sd_n <- qsort_benchmark$sd_time

t_n <- n_values * base::log(n_values)

qsort_result <- data.frame(
  n = n_values,
  n_log_n = t_n,
  Mean_Time = a_n,
  SD_Time = sd_n,
  Time_Ratio = a_n / t_n
)

knitr::kable(
  qsort_result,
  digits = 12,
  caption = "随机快速排序的平均运行时间"
)

## ----hw0922-9-----------------------------------------------------------------
qsort_fit <- lm(
  Mean_Time ~ n_log_n,
  data = qsort_result
)

qsort_summary <- summary(qsort_fit)

r_squared <- qsort_summary$r.squared
slope_p <- coef(qsort_summary)[2, "Pr(>|t|)"]

qsort_coef <- as.data.frame(
  coef(qsort_summary)
)

qsort_coef_display <- qsort_coef
qsort_coef_display$Estimate <- formatC(
  qsort_coef$Estimate,
  format = "e",
  digits = 6
)
qsort_coef_display$`Std. Error` <- formatC(
  qsort_coef$`Std. Error`,
  format = "e",
  digits = 6
)
qsort_coef_display$`Pr(>|t|)` <- formatC(
  qsort_coef$`Pr(>|t|)`,
  format = "e",
  digits = 6
)

knitr::kable(
  qsort_coef_display,
  digits = 8,
  caption = "平均排序时间关于 n log(n) 的线性回归"
)

## ----hw0922-10----------------------------------------------------------------
plot(
  qsort_result$n_log_n,
  qsort_result$Mean_Time,
  pch = 19,
  xlab = expression(n ~ log(n)),
  ylab = "Mean sorting time (seconds)",
  main = "Quick Sort: Average Time versus n log(n)"
)

abline(
  qsort_fit,
  lwd = 2
)

## ----hw0922-11----------------------------------------------------------------
ratio_table <- qsort_result[, c(
  "n",
  "Mean_Time",
  "n_log_n",
  "Time_Ratio"
)]

knitr::kable(
  ratio_table,
  digits = 12,
  caption = "平均排序时间与 n log(n) 的比值"
)

## ----hw0929-1, echo=TRUE------------------------------------------------------
## 行标准误：用行和差分代替逐行 sd()，与 apply(x, 1, sd) 等价但快得多
row_sd <- function(x) {
  n <- ncol(x)
  xbar <- rowMeans(x)
  sqrt((rowSums(x^2) - n * xbar^2) / (n - 1))
}

sim_power <- function(n, mu1, m = 2000, mu0 = 500, sigma = 100, alpha = 0.05) {
  x <- matrix(rnorm(m * n, mean = mu1, sd = sigma), nrow = m, ncol = n)
  t_stat <- (rowMeans(x) - mu0) / (row_sd(x) / sqrt(n))
  p_value <- pt(t_stat, df = n - 1, lower.tail = FALSE)
  mean(p_value <= alpha)
}

## ----hw0929-2, echo=TRUE------------------------------------------------------
mu <- seq(450, 650, by = 10)
n_values <- c(10, 20, 30, 40, 50)

power_list <- lapply(n_values, function(n_j) {
  data.frame(n = n_j, mu = mu,
             power = vapply(mu, function(mu_i) sim_power(n_j, mu_i), numeric(1)))
})
names(power_list) <- paste0("n", n_values)
power_df <- do.call(rbind, power_list)

## ----hw0929-3, echo=TRUE------------------------------------------------------
plot(mu, power_list[[1]]$power,
     type = "l", lwd = 2, lty = 1, ylim = c(0, 1),
     xlab = expression(mu[1]), ylab = "经验功效",
     main = "单侧 t 检验的经验功效曲线")

line_types <- c(1, 2, 3, 4, 5)
for (j in 2:length(n_values)) {
  lines(mu, power_list[[j]]$power, lwd = 2, lty = line_types[j])
}

abline(v = 500, lty = 2)
abline(h = 0.05, lty = 3)
legend("bottomright", legend = paste0("n = ", n_values),
       lty = line_types, lwd = 2, bty = "n", title = "样本量")

## ----hw0929-4, echo=TRUE------------------------------------------------------
sim_t_coverage <- function(n = 20, m = 10000, mu = 2, alpha = 0.05) {
  x <- matrix(rchisq(m * n, df = 2), nrow = m, ncol = n)
  xbar <- rowMeans(x)
  s <- row_sd(x)
  t_crit <- qt(1 - alpha / 2, df = n - 1)
  lower <- xbar - t_crit * s / sqrt(n)
  upper <- xbar + t_crit * s / sqrt(n)
  coverage <- mean(lower <= mu & mu <= upper)
  c(coverage = coverage, MC_SE = sqrt(coverage * (1 - coverage) / m))
}

coverage_result <- sim_t_coverage()
coverage_result

## ----hw0929-5, echo=TRUE------------------------------------------------------
sim_t_pvalues <- function(distribution, n = 20, m = 10000, mu0 = 1) {
  x <- switch(distribution,
    chisq1 = matrix(rchisq(m * n, df = 1), nrow = m, ncol = n),
    uniform = matrix(runif(m * n, min = 0, max = 2), nrow = m, ncol = n),
    exponential = matrix(rexp(m * n, rate = 1), nrow = m, ncol = n),
    stop("Unknown distribution.")
  )
  xbar <- rowMeans(x)
  s <- row_sd(x)
  t_stat <- (xbar - mu0) / (s / sqrt(n))
  2 * pt(-abs(t_stat), df = n - 1)
}

mc_m <- 10000
n_mc <- 20
alpha_grid <- seq(0.01, 0.10, by = 0.01)

p_chisq <- sim_t_pvalues("chisq1", n = n_mc, m = mc_m)
p_uniform <- sim_t_pvalues("uniform", n = n_mc, m = mc_m)
p_exp <- sim_t_pvalues("exponential", n = n_mc, m = mc_m)

## ----hw0929-6, echo=TRUE------------------------------------------------------
error_rate <- data.frame(
  alpha = alpha_grid,
  chisq1 = sapply(alpha_grid, function(a) mean(p_chisq <= a)),
  uniform = sapply(alpha_grid, function(a) mean(p_uniform <= a)),
  exponential = sapply(alpha_grid, function(a) mean(p_exp <= a))
)

error_rate_05 <- data.frame(
  总体 = c("Chi-square(1)", "Uniform(0,2)", "Exponential(1)"),
  经验第一类错误率 = c(mean(p_chisq <= 0.05),
                        mean(p_uniform <= 0.05),
                        mean(p_exp <= 0.05)),
  蒙特卡洛标准误 = c(sqrt(mean(p_chisq <= 0.05) * (1 - mean(p_chisq <= 0.05)) / mc_m),
                      sqrt(mean(p_uniform <= 0.05) * (1 - mean(p_uniform <= 0.05)) / mc_m),
                      sqrt(mean(p_exp <= 0.05) * (1 - mean(p_exp <= 0.05)) / mc_m))
)
knitr::kable(error_rate_05, digits = 4, row.names = FALSE,
             caption = "alpha = 0.05 时 t 检验的经验第一类错误率")

## ----hw0929-7, echo=TRUE------------------------------------------------------
plot(error_rate$alpha, error_rate$chisq1,
     type = "o", pch = 16, lwd = 2, lty = 1,
     ylim = c(0, max(error_rate[, -1], error_rate$alpha) * 1.15),
     xlab = expression("名义水平 " * alpha),
     ylab = "经验第一类错误率",
     main = "t 检验的经验第一类错误率")

lines(error_rate$alpha, error_rate$uniform,
      type = "o", pch = 17, lwd = 2, lty = 2)
lines(error_rate$alpha, error_rate$exponential,
      type = "o", pch = 15, lwd = 2, lty = 3)
lines(error_rate$alpha, error_rate$alpha, lwd = 2, lty = 4)

legend("topleft",
       legend = c("Chi-square(1)", "Uniform(0,2)",
                  "Exponential(1)", "理想：经验 = 名义"),
       lty = c(1, 2, 3, 4), pch = c(16, 17, 15, NA),
       lwd = 2, bty = "n")

## ----hw0929-8, echo=TRUE------------------------------------------------------
observed_rate <- mean(p_chisq <= 0.05)
x_reject <- as.integer(round(observed_rate * mc_m))

binom_result <- binom.test(x = x_reject, n = mc_m, p = 0.05, conf.level = 0.95)
binom_result

## ----hw0929-9, echo=TRUE------------------------------------------------------
cat("观测到的拒绝比例:", round(observed_rate, 5), "\n")
cat("95% 精确置信区间:",
    round(binom_result$conf.int[1], 6), "到",
    round(binom_result$conf.int[2], 6), "\n")
cat("精确双侧 p 值:", format.pval(binom_result$p.value, digits = 4), "\n")

## ----hw1010-1, echo=TRUE------------------------------------------------------
## 一次模拟给出一个 n_rep x N 的 p 值矩阵，每行是一次"完整的 1000 个检验"
simulate_pvalues <- function(N = 1000, n_null = 950, n_rep = 2000) {
  n_alt <- N - n_null
  p <- matrix(NA_real_, nrow = n_rep, ncol = N)
  p[, seq_len(n_null)] <- runif(n_rep * n_null)
  p[, (n_null + 1L):N] <- rbeta(n_rep * n_alt, shape1 = 0.1, shape2 = 1)
  list(p_values = p, is_null = c(rep(TRUE, n_null), rep(FALSE, n_alt)))
}

## 由一次重复的拒绝集合计算三个指标
error_rates <- function(rejected, is_null) {
  V <- sum(rejected & is_null)
  S <- sum(rejected & !is_null)
  R <- V + S
  c(FWER = as.numeric(V > 0),
    FDR  = if (R == 0) 0 else V / R,
    TPR  = S / sum(!is_null))
}

## ----hw1010-2, echo=TRUE------------------------------------------------------
sim <- simulate_pvalues()
n_rep <- nrow(sim$p_values)
rates <- matrix(
  NA_real_, nrow = n_rep, ncol = 6,
  dimnames = list(NULL, c("fwer_bonf", "fdr_bonf", "tpr_bonf",
                          "fwer_bh", "fdr_bh", "tpr_bh"))
)

for (i in seq_len(n_rep)) {
  p <- sim$p_values[i, ]
  rates[i, ] <- c(
    error_rates(p.adjust(p, method = "bonferroni") <= 0.1, sim$is_null),
    error_rates(p.adjust(p, method = "BH") <= 0.1, sim$is_null)
  )
}

## ----hw1010-3, echo=TRUE------------------------------------------------------
q1_summary <- data.frame(
  指标 = c("FWER", "FDR", "TPR"),
  Bonferroni = colMeans(rates[, 1:3]),
  `B-H` = colMeans(rates[, 4:6]),
  check.names = FALSE
)
knitr::kable(q1_summary, digits = 4, row.names = FALSE,
             col.names = c("指标", "Bonferroni 校正", "B-H 校正"),
             caption = "两种多重检验校正方法的模拟结果（alpha = 0.1，2000 次重复）")

## ----hw1010-4, echo=TRUE------------------------------------------------------
## 单个样本的 B 次非参数 Bootstrap，返回 B 个 lambda 的估计
boot_lambda <- function(x, B) {
  n <- length(x)
  idx <- matrix(sample.int(n, n * B, replace = TRUE), nrow = B, ncol = n)
  1 / rowMeans(matrix(x[idx], nrow = B, ncol = n))
}

exponential_bootstrap <- function(lambda = 2, n_values = c(5, 10, 20),
                                  m = 500, B = 200) {
  out <- lapply(n_values, function(n) {
    X <- matrix(rexp(m * n, rate = lambda), nrow = m, ncol = n)
    lambda_hat <- 1 / rowMeans(X)
    boot_bias <- numeric(m)
    boot_se <- numeric(m)
    for (i in seq_len(m)) {
      lambda_star <- boot_lambda(X[i, ], B)
      boot_bias[i] <- mean(lambda_star) - lambda_hat[i]
      boot_se[i] <- sd(lambda_star)
    }
    data.frame(n = n, lambda_hat = lambda_hat,
               bootstrap_bias = boot_bias, bootstrap_se = boot_se)
  })
  do.call(rbind, out)
}

## ----hw1010-5, echo=TRUE------------------------------------------------------
q2_result <- exponential_bootstrap()

q2_summary <- do.call(rbind, lapply(c(5, 10, 20), function(n) {
  part <- q2_result[q2_result$n == n, ]
  data.frame(
    n = n,
    theory_bias = 2 / (n - 1),
    bootstrap_bias = mean(part$bootstrap_bias),
    empirical_bias = mean(part$lambda_hat) - 2,
    theory_se = 2 * n / ((n - 1) * sqrt(n - 2)),
    bootstrap_se = mean(part$bootstrap_se),
    empirical_se = sd(part$lambda_hat)
  )
}))

## ----hw1010-6, echo=TRUE------------------------------------------------------
q2_display <- q2_summary
names(q2_display) <- c("n", "理论偏差", "Bootstrap 偏差",
                       "经验偏差", "理论 SE", "Bootstrap SE", "经验 SE")
knitr::kable(q2_display, digits = 4, row.names = FALSE,
             caption = "指数分布速率参数估计的理论值与模拟结果（lambda = 2）")

## ----hw1010-7, echo=TRUE------------------------------------------------------
## 88 名学生 5 门课的成绩：公共能力因子 + 科目特异噪声
make_exam_scores <- function(n = 88, p = 5) {
  ability <- rnorm(n)
  loadings <- c(0.9, 0.85, 0.8, 0.7, 0.6)
  scores <- 60 + 10 * outer(ability, loadings) +
    matrix(rnorm(n * p, sd = 4), nrow = n, ncol = p)
  colnames(scores) <- paste0("score", seq_len(p))
  scores
}

scor_dat <- make_exam_scores()

## theta = 第一主成分的方差解释比例（协方差阵用 MLE）
theta_statistic <- function(x) {
  n <- nrow(x)
  sigma_mle <- ((n - 1) / n) * cov(x)
  eig <- eigen(sigma_mle, symmetric = TRUE, only.values = TRUE)$values
  eig[1] / sum(eig)
}

## ----hw1010-8, echo=TRUE------------------------------------------------------
theta_hat <- theta_statistic(scor_dat)
B <- 2000
n_scor <- nrow(scor_dat)
theta_star <- numeric(B)

for (b in seq_len(B)) {
  idx <- sample.int(n_scor, n_scor, replace = TRUE)
  theta_star[b] <- theta_statistic(scor_dat[idx, , drop = FALSE])
}

bootstrap_bias <- mean(theta_star) - theta_hat
bootstrap_se <- sd(theta_star)

## ----hw1010-9, echo=TRUE------------------------------------------------------
q3_summary <- data.frame(
  指标 = c("样本量", "Bootstrap 重复次数", "样本估计 theta",
           "Bootstrap 偏差", "Bootstrap 标准误"),
  数值 = c(n_scor, B, theta_hat, bootstrap_bias, bootstrap_se)
)
knitr::kable(q3_summary, digits = 5, row.names = FALSE,
             caption = "第一主成分方差解释比例的 Bootstrap 估计")

## ----hw1013-1, echo=TRUE------------------------------------------------------
## 沿用上一节生成的 88 x 5 成绩矩阵
n_scor <- nrow(scor_dat)
theta_hat <- theta_statistic(scor_dat)

theta_jack <- vapply(seq_len(n_scor), function(i) {
  theta_statistic(scor_dat[-i, , drop = FALSE])
}, numeric(1))

theta_jack_mean <- mean(theta_jack)
jackknife_bias <- (n_scor - 1) * (theta_jack_mean - theta_hat)
jackknife_se <- sqrt((n_scor - 1) / n_scor *
                       sum((theta_jack - theta_jack_mean)^2))

knitr::kable(
  data.frame(
    量 = c("样本估计", "Jackknife 偏差估计", "Jackknife 标准误"),
    数值 = c(theta_hat, jackknife_bias, jackknife_se)
  ), digits = 6, row.names = FALSE,
  caption = "第一主成分方差解释比例的 Jackknife 估计"
)

## ----hw1013-2, echo=TRUE------------------------------------------------------
make_ironslag <- function(n = 53) {
  chemical <- runif(n, 5, 30)
  magnetic <- 10 + 2 * chemical + 0.06 * chemical^2 + rnorm(n, sd = 8)
  data.frame(chemical = chemical, magnetic = magnetic)
}
iron_dat <- make_ironslag()

model_names <- c("Linear", "Quadratic", "Exponential", "Log-log")
n_iron <- nrow(iron_dat)

## 留二交叉验证：每一对观测当测试集，其余当训练集
squared_error_sum <- setNames(numeric(length(model_names)), model_names)
number_predicted <- 0L

for (i in seq_len(n_iron - 1L)) {
  for (j in (i + 1L):n_iron) {
    test_index <- c(i, j)
    train <- iron_dat[-test_index, , drop = FALSE]
    test <- iron_dat[test_index, , drop = FALSE]

    predictions <- list(
      Linear = as.numeric(predict(lm(magnetic ~ chemical, data = train),
                                  newdata = test)),
      Quadratic = as.numeric(predict(lm(magnetic ~ chemical + I(chemical^2),
                                        data = train), newdata = test)),
      Exponential = exp(as.numeric(predict(lm(log(magnetic) ~ chemical,
                                               data = train), newdata = test))),
      `Log-log` = exp(as.numeric(predict(lm(log(magnetic) ~ log(chemical),
                                            data = train), newdata = test)))
    )
    for (model in model_names) {
      squared_error_sum[model] <- squared_error_sum[model] +
        sum((test$magnetic - predictions[[model]])^2)
    }
    number_predicted <- number_predicted + nrow(test)
  }
}
leave_two_out_mse <- squared_error_sum / number_predicted

## ----hw1013-3, echo=TRUE------------------------------------------------------
## 留一交叉验证
leave_one_out_mse <- setNames(numeric(length(model_names)), model_names)

for (i in seq_len(n_iron)) {
  train <- iron_dat[-i, , drop = FALSE]
  test <- iron_dat[i, , drop = FALSE]
  fits <- list(
    lm(magnetic ~ chemical, data = train),
    lm(magnetic ~ chemical + I(chemical^2), data = train),
    lm(log(magnetic) ~ chemical, data = train),
    lm(log(magnetic) ~ log(chemical), data = train)
  )
  pred <- vapply(fits, function(fit) {
    as.numeric(predict(fit, newdata = test))
  }, numeric(1))
  pred[3:4] <- exp(pred[3:4])
  leave_one_out_mse <- leave_one_out_mse + (test$magnetic - pred)^2
}
leave_one_out_mse <- leave_one_out_mse / n_iron

cv_table <- data.frame(
  模型 = model_names,
  `留一 MSE` = unname(leave_one_out_mse[model_names]),
  `留二 MSE` = unname(leave_two_out_mse[model_names]),
  check.names = FALSE
)
cv_table <- cv_table[order(cv_table$`留二 MSE`), ]

knitr::kable(cv_table, digits = 5, row.names = FALSE,
             caption = "四个模型的交叉验证均方误差（按留二 MSE 升序）")

## ----hw1013-4, echo=TRUE------------------------------------------------------
generate_simulation_data <- function(n = 20L, M = 300L) {
  list(n = n, M = M,
       normal = matrix(rnorm(n * M), nrow = n),
       chisq5 = matrix(rchisq(n * M, df = 5), nrow = n))
}
sim_dat <- generate_simulation_data()

## ----hw1013-5, echo=TRUE------------------------------------------------------
## 单个样本：偏度估计 + 三种 Bootstrap 区间
analyze_one <- function(x, B = 500, level = 0.95) {
  x <- as.numeric(x)
  n <- length(x)
  xc <- x - mean(x)
  theta_hat <- mean(xc^3) / mean(xc^2)^(3 / 2)

  idx <- matrix(sample.int(n, n * B, replace = TRUE), nrow = n)
  boot <- matrix(x[idx], nrow = n, ncol = B)
  centered <- sweep(boot, 2, colMeans(boot), "-")
  m2 <- colMeans(centered^2)
  m3 <- colMeans(centered^3)
  theta_star <- m3 / m2^(3 / 2)
  theta_star <- theta_star[is.finite(theta_star)]

  alpha <- 1 - level
  boot_bias <- mean(theta_star) - theta_hat
  boot_se <- sd(theta_star)
  zcrit <- qnorm(1 - alpha / 2)
  q <- as.numeric(quantile(theta_star, c(alpha / 2, 1 - alpha / 2), type = 7))

  data.frame(
    method = c("norm", "basic", "percentile"),
    estimate = theta_hat,
    bootstrap_bias = boot_bias,
    bootstrap_se = boot_se,
    lower = c(theta_hat - boot_bias - zcrit * boot_se,
              2 * theta_hat - q[2], q[1]),
    upper = c(theta_hat - boot_bias + zcrit * boot_se,
              2 * theta_hat - q[1], q[2])
  )
}

sim_results <- do.call(rbind, lapply(c("Normal", "Chi-square(5)"), function(label) {
  X <- if (label == "Normal") sim_dat$normal else sim_dat$chisq5
  do.call(rbind, lapply(seq_len(ncol(X)), function(r) {
    out <- analyze_one(X[, r])
    out$distribution <- label
    out$replication <- r
    out
  }))
}))

## ----hw1013-6, echo=TRUE------------------------------------------------------
truth <- ifelse(sim_results$distribution == "Normal", 0, sqrt(8 / 5))

metrics <- data.frame(
  distribution = sim_results$distribution,
  method = sim_results$method,
  coverage = as.numeric(sim_results$lower <= truth & truth <= sim_results$upper),
  miss_left = as.numeric(sim_results$lower > truth),
  miss_right = as.numeric(sim_results$upper < truth),
  width = sim_results$upper - sim_results$lower
)

sim_summary <- aggregate(
  cbind(coverage, miss_left, miss_right, width) ~ distribution + method,
  data = metrics, FUN = mean
)
sim_summary$distribution <- factor(sim_summary$distribution,
                                   levels = c("Normal", "Chi-square(5)"))
sim_summary$method <- factor(sim_summary$method,
                             levels = c("norm", "basic", "percentile"))
sim_summary <- sim_summary[order(sim_summary$distribution, sim_summary$method), ]
rownames(sim_summary) <- NULL

knitr::kable(sim_summary, digits = 3,
             col.names = c("总体", "方法", "覆盖率", "左漏", "右漏", "平均宽度"),
             row.names = FALSE,
             caption = "偏度的三种 Bootstrap 95% 置信区间的覆盖率（M = 300，B = 500）")

## ----hw1013-7, echo=TRUE------------------------------------------------------
sim_diagnostics <- do.call(rbind, lapply(c("Normal", "Chi-square(5)"), function(label) {
  r <- sim_results[sim_results$distribution == label & sim_results$method == "norm", ]
  true_theta <- if (label == "Normal") 0 else sqrt(8 / 5)
  data.frame(总体 = label,
             估计均值 = mean(r$estimate),
             偏差 = mean(r$estimate) - true_theta,
             估计方差 = var(r$estimate),
             `Bootstrap 方差均值` = mean(r$bootstrap_se^2))
}))
knitr::kable(sim_diagnostics, digits = 4, row.names = FALSE,
             caption = "偏度估计本身的抽样性质与 Bootstrap 方差估计")

## ----hw1013-8, echo=TRUE------------------------------------------------------
coverage_matrix <- matrix(
  sim_summary$coverage, nrow = 3L,
  dimnames = list(c("norm", "basic", "percentile"),
                  c("Normal", "Chi-square(5)"))
)
barplot(
  coverage_matrix, beside = TRUE, ylim = c(0, 1.1),
  col = c("#4477AA", "#EE6677", "#228833"),
  names.arg = colnames(coverage_matrix),
  ylab = "经验覆盖率", xlab = "总体分布",
  main = "三种 Bootstrap 区间的 95% 覆盖率"
)
abline(h = 0.95, lty = 2)
legend("topleft", inset = c(0, -0.10), xpd = NA,
       legend = rownames(coverage_matrix),
       fill = c("#4477AA", "#EE6677", "#228833"),
       horiz = TRUE, bty = "n", cex = 0.8)

## ----hw1020-1, echo=TRUE------------------------------------------------------
# 两样本 Cramer-von Mises 统计量，秩在合并样本中计算
cvm_statistic <- function(x, y) {
  x <- sort(x)
  y <- sort(y)
  n <- length(x)
  m <- length(y)
  N <- n + m
  r <- rank(c(x, y), ties.method = "average")
  rx <- r[seq_len(n)]
  ry <- r[n + seq_len(m)]
  U <- n * sum((rx - seq_len(n))^2) + m * sum((ry - seq_len(m))^2)
  U / (n * m * N) - (4 * m * n - 1) / (6 * N)
}

chick <- datasets::chickwts
x_cvm <- chick$weight[chick$feed == "soybean"]
y_cvm <- chick$weight[chick$feed == "linseed"]

c(n = length(x_cvm), m = length(y_cvm), W2 = cvm_statistic(x_cvm, y_cvm))

## ----hw1020-2, echo=TRUE------------------------------------------------------
cvm_permutation_test <- function(x, y, B = 9999L) {
  z <- c(x, y)
  n <- length(x)
  observed <- cvm_statistic(x, y)
  W2_perm <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(z), size = n, replace = FALSE)
    W2_perm[b] <- cvm_statistic(z[idx], z[-idx])
  }
  list(observed = observed, permutation = W2_perm,
       p_value = (1 + sum(W2_perm >= observed)) / (B + 1), B = B)
}

cvm_result <- cvm_permutation_test(x_cvm, y_cvm, B = 9999L)
cvm_result[c("observed", "p_value", "B")]

## ----hw1020-3, echo=TRUE------------------------------------------------------
cvm_table <- data.frame(
  comparison = "soybean vs linseed",
  n = length(x_cvm),
  m = length(y_cvm),
  W2 = cvm_result$observed,
  p_value = cvm_result$p_value,
  B = cvm_result$B,
  check.names = FALSE
)

knitr::kable(cvm_table, digits = 4, row.names = FALSE,
             col.names = c("比较", "n", "m", "W2", "p 值", "置换次数"),
             caption = "Cramér-von Mises 两样本置换检验结果")

## ----hw1020-4, echo=TRUE, fig.cap="Cramér–von Mises 统计量的置换分布，红线为观测统计量"--------
hist(cvm_result$permutation, freq = FALSE, breaks = "FD",
     main = "Cramer-von Mises permutation distribution",
     xlab = expression(W[perm]^2), ylab = "Density")
abline(v = cvm_result$observed, col = "red", lwd = 2)
legend("topright", legend = sprintf("Observed W^2 = %.4f", cvm_result$observed),
       col = "red", lwd = 2, bty = "n")

## ----hw1020-5, echo=TRUE------------------------------------------------------
# 最大极端点数：两组分别中心化后统计落在对方取值范围之外的观测个数
count_extreme_statistic <- function(x, y) {
  X <- x - mean(x)
  Y <- y - mean(y)
  a_x <- sum(X < min(Y)) + sum(X > max(Y))
  a_y <- sum(Y < min(X)) + sum(Y > max(X))
  max(a_x, a_y)
}

# 一次给出 B 个置换统计量与置换 p 值（把 B 次置换按列并排计算）
count_extreme_permutation <- function(x, y, B) {
  z <- c(x, y)
  n1 <- length(x)
  n2 <- length(y)
  observed <- count_extreme_statistic(x, y)
  perm <- replicate(B, sample.int(n1 + n2))
  X <- matrix(z[perm[seq_len(n1), ]], n1, B)
  Y <- matrix(z[perm[-seq_len(n1), ]], n2, B)
  X <- X - rep(colMeans(X), each = n1)
  Y <- Y - rep(colMeans(Y), each = n2)
  xmin <- apply(X, 2, min)
  xmax <- apply(X, 2, max)
  ymin <- apply(Y, 2, min)
  ymax <- apply(Y, 2, max)
  a_x <- colSums(X < rep(ymin, each = n1) | X > rep(ymax, each = n1))
  a_y <- colSums(Y < rep(xmin, each = n2) | Y > rep(xmax, each = n2))
  T_perm <- pmax(a_x, a_y)
  list(observed = observed, permutation = T_perm,
       p_value = (1 + sum(T_perm >= observed)) / (B + 1))
}

## ----hw1020-6, echo=TRUE------------------------------------------------------
M <- 1000L       # 外层模拟次数
B_inner <- 199L  # 每次置换检验的置换次数

count5_reject <- logical(M)
perm_p <- numeric(M)
perm_reject <- logical(M)

for (i in seq_len(M)) {
  x <- rnorm(20)
  y <- rnorm(30)
  count5_reject[i] <- count_extreme_statistic(x, y) > 5
  perm_p[i] <- count_extreme_permutation(x, y, B_inner)$p_value
  perm_reject[i] <- perm_p[i] <= 0.05
}

c(fixed = mean(count5_reject), permutation = mean(perm_reject))

## ----hw1020-7, echo=TRUE------------------------------------------------------
mcse <- function(p) sqrt(p * (1 - p) / M)

count5_summary <- data.frame(
  method = c("Count 5 固定阈值 T > 5", "置换检验（alpha = 0.05）"),
  rejections = c(sum(count5_reject), sum(perm_reject)),
  rate = c(mean(count5_reject), mean(perm_reject)),
  mcse = c(mcse(mean(count5_reject)), mcse(mean(perm_reject))),
  check.names = FALSE
)

knitr::kable(count5_summary, digits = 4, row.names = FALSE,
             col.names = c("方法", "拒绝次数", "经验第一类错误率", "Monte Carlo 标准误"),
             caption = "例 7.15：两种规则的拒绝次数与经验第一类错误率")

## ----hw1020-8, echo=TRUE, fig.cap="置换检验所得 p 值的分布，红线表示显著性水平 0.05"--------------
hist(perm_p, breaks = seq(0, 1, by = 0.05), include.lowest = TRUE,
     main = "Permutation test p-values",
     xlab = "Permutation p-value", ylab = "Frequency")
abline(v = 0.05, col = "red", lwd = 2)

## ----hw1020-9, echo=TRUE------------------------------------------------------
energy_statistic <- function(x, y) {
  n <- length(x)
  m <- length(y)
  Dxy <- abs(outer(x, y, "-"))
  Dxx <- abs(outer(x, x, "-"))
  Dyy <- abs(outer(y, y, "-"))
  n * m / (n + m) * (2 * mean(Dxy) - mean(Dxx) - mean(Dyy))
}

x_en <- chick$weight[chick$feed == "soybean"]
y_en <- chick$weight[chick$feed == "linseed"]

c(n = length(x_en), m = length(y_en), T = energy_statistic(x_en, y_en))

## ----hw1020-10, echo=TRUE-----------------------------------------------------
energy_permutation_test <- function(x, y, B = 9999L) {
  z <- c(x, y)
  n <- length(x)
  observed <- energy_statistic(x, y)
  T_perm <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(z), size = n, replace = FALSE)
    T_perm[b] <- energy_statistic(z[idx], z[-idx])
  }
  list(observed = observed, permutation = T_perm,
       p_value = (1 + sum(T_perm >= observed - 1e-12)) / (B + 1), B = B)
}

energy_result <- energy_permutation_test(x_en, y_en, B = 9999L)
energy_result[c("observed", "p_value", "B")]

## ----hw1020-11, echo=TRUE-----------------------------------------------------
descriptive <- data.frame(
  group = c("soybean（大豆）", "linseed（亚麻籽）"),
  n = c(length(x_en), length(y_en)),
  mean = c(mean(x_en), mean(y_en)),
  sd = c(sd(x_en), sd(y_en)),
  median = c(median(x_en), median(y_en)),
  check.names = FALSE
)

test_table <- data.frame(
  comparison = "soybean vs linseed",
  n = length(x_en),
  m = length(y_en),
  T = energy_result$observed,
  p_value = energy_result$p_value,
  B = energy_result$B,
  check.names = FALSE
)

knitr::kable(descriptive, digits = 3, row.names = FALSE,
             col.names = c("组别", "n", "均值", "标准差", "中位数"),
             caption = "两种喂养方式下的体重描述统计")

knitr::kable(test_table, digits = 4, row.names = FALSE,
             col.names = c("比较", "n", "m", "T", "p 值", "置换次数"),
             caption = "两样本能量置换检验结果")

## ----hw1020-12, echo=TRUE, fig.cap="能量检验统计量的置换分布，红线为观测统计量"--------------------
hist(energy_result$permutation, breaks = "FD",
     main = "Permutation distribution of energy statistic",
     xlab = "Energy statistic", ylab = "Frequency")
abline(v = energy_result$observed, col = "red", lwd = 2)
legend("topright", legend = sprintf("Observed statistic = %.4f", energy_result$observed),
       col = "red", lwd = 2, bty = "n")

## ----hw1020-13, echo=TRUE-----------------------------------------------------
# Gelman-Rubin 统计量：行对应链，列对应迭代
calculate_rhat <- function(chains) {
  chains <- as.matrix(chains)
  N <- ncol(chains)
  W <- mean(apply(chains, 1, var))
  B <- N * var(rowMeans(chains))
  if (W == 0) return(if (B == 0) 1 else Inf)
  sqrt(((N - 1) * W / N + B / N) / W)
}

# 随机游走 Metropolis：返回状态链与接受次数
rw_metropolis <- function(updates, variance, initial) {
  x <- numeric(updates + 1L)
  x[1] <- initial
  accepted <- 0L
  for (i in seq_len(updates)) {
    proposed <- x[i] + rnorm(1, sd = sqrt(variance))
    if (log(runif(1)) < min(0, abs(x[i]) - abs(proposed))) {
      x[i + 1L] <- proposed
      accepted <- accepted + 1L
    } else {
      x[i + 1L] <- x[i]
    }
  }
  list(chain = x, accepted = accepted)
}

## ----hw1020-14, echo=TRUE-----------------------------------------------------
batch <- 5000L
maximum <- 20000L
threshold <- 1.2
inits <- c(-8, -8 / 3, 8 / 3, 8)

laplace <- lapply(c(0.1, 1, 10), function(v) {
  chains <- matrix(inits, ncol = 1L)
  accepted <- integer(length(inits))
  updates <- 0L
  repeat {
    add <- min(batch, maximum - updates)
    parts <- lapply(seq_along(inits), function(j) {
      rw_metropolis(add, v, chains[j, ncol(chains)])
    })
    chains <- cbind(chains, do.call(rbind, lapply(parts, function(p) p$chain[-1L])))
    accepted <- accepted + vapply(parts, function(p) p$accepted, integer(1))
    updates <- updates + add
    burn <- floor(0.2 * ncol(chains))
    rhat <- calculate_rhat(chains[, -(seq_len(burn))])
    if (rhat < threshold || updates >= maximum) break
  }
  list(variance = v, chains = chains, updates = updates,
       burn = burn, accepted = accepted, rhat = rhat)
})

data.frame(v = c(0.1, 1, 10),
           updates = vapply(laplace, function(z) z$updates, integer(1)),
           Rhat = round(vapply(laplace, function(z) z$rhat, numeric(1)), 4))

## ----hw1020-15, echo=TRUE-----------------------------------------------------
laplace_summary <- do.call(rbind, lapply(laplace, function(z) {
  kept <- z$chains[, -(seq_len(z$burn)), drop = FALSE]
  lag1 <- apply(kept, 1L, function(u) cor(head(u, -1L), tail(u, -1L)))
  data.frame(v = z$variance, updates = z$updates,
             mean = mean(kept), variance = var(as.vector(kept)),
             acceptance = mean(z$accepted / z$updates),
             Rhat = calculate_rhat(kept), lag1 = mean(lag1))
}))

laplace_rates <- do.call(rbind, lapply(laplace, function(z) {
  data.frame(v = z$variance, chain = seq_along(z$accepted),
             acceptance = z$accepted / z$updates)
}))

knitr::kable(laplace_summary, digits = 4, row.names = FALSE,
             col.names = c("v", "更新数", "均值", "方差", "接受率", "R-hat", "lag 1"),
             caption = "Laplace 采样：更新数、矩、接受率与收敛诊断")

knitr::kable(laplace_rates, digits = 4, row.names = FALSE,
             col.names = c("v", "链", "接受率"),
             caption = "每种提议方差下四条链各自的接受率")

## ----hw1020-16, echo=TRUE, fig.cap="左列为四条链的轨迹，虚线标记预热结束；右列为保留状态的直方图，橙色曲线为标准 Laplace 密度"----
par(mfrow = c(3, 2), mar = c(3.8, 3.6, 2.0, 0.6), mgp = c(2, 0.6, 0),
    cex.main = 0.9, cex.lab = 0.85, cex.axis = 0.8)
for (z in laplace) {
  matplot(t(z$chains), type = "l", lty = 1,
          col = c("black", "skyblue", "lightgreen", "orange"),
          xlab = "State index", ylab = "X",
          main = paste("Proposal variance =", z$variance))
  abline(v = z$burn, lty = 2, col = "gray40")
  kept <- as.vector(z$chains[, -(seq_len(z$burn)), drop = FALSE])
  hist(kept, breaks = 40, probability = TRUE, xlim = c(-7, 7),
       main = "Retained states vs Laplace",
       xlab = "X", ylab = "Density", col = "gray90", border = "white")
  curve(exp(-abs(x)) / 2, add = TRUE, col = "orange", lwd = 2)
}

## ----hw1020-17, echo=TRUE-----------------------------------------------------
gibbs_sampler <- function(updates, a, b, n, initial) {
  x <- integer(updates + 1L)
  y <- numeric(updates + 1L)
  x[1] <- initial[1]
  y[1] <- initial[2]
  for (i in seq_len(updates)) {
    x[i + 1L] <- rbinom(1, n, y[i])
    y[i + 1L] <- rbeta(1, x[i + 1L] + a, n - x[i + 1L] + b)
  }
  data.frame(x = x, y = y)
}

## ----hw1020-18, echo=TRUE-----------------------------------------------------
a <- 2
b <- 2
n <- 20L
gibbs_inits <- data.frame(x = c(0, 7, 13, 20), y = c(0.1, 11 / 30, 19 / 30, 0.9))

gibbs_chains <- lapply(seq_len(nrow(gibbs_inits)), function(j) {
  data.frame(x = gibbs_inits$x[j], y = gibbs_inits$y[j])
})

updates <- 0L
repeat {
  add <- min(5000L, 20000L - updates)
  for (j in seq_along(gibbs_chains)) {
    part <- gibbs_sampler(add, a, b, n, unlist(tail(gibbs_chains[[j]], 1)))
    gibbs_chains[[j]] <- rbind(gibbs_chains[[j]], part[-1L, ])
  }
  updates <- updates + add
  burn <- floor(0.2 * nrow(gibbs_chains[[1]]))
  rx <- calculate_rhat(do.call(rbind, lapply(gibbs_chains, function(z) z$x[-seq_len(burn)])))
  ry <- calculate_rhat(do.call(rbind, lapply(gibbs_chains, function(z) z$y[-seq_len(burn)])))
  if (max(rx, ry) < 1.2 || updates >= 20000L) break
}

gibbs_kept <- lapply(gibbs_chains, function(z) z[-seq_len(burn), ])
x_kept <- do.call(rbind, lapply(gibbs_kept, function(z) z$x))
y_kept <- do.call(rbind, lapply(gibbs_kept, function(z) z$y))

c(updates = updates, burn = burn, retained = ncol(x_kept),
  Rhat_X = rx, Rhat_Y = ry)

## ----hw1020-19, echo=TRUE-----------------------------------------------------
gibbs_summary <- data.frame(
  variable = c("X", "Y"),
  mean = c(mean(x_kept), mean(y_kept)),
  theory_mean = c(n * a / (a + b), a / (a + b)),
  variance = c(var(as.vector(x_kept)), var(as.vector(y_kept))),
  theory_variance = c(n * a * b * (a + b + n) / ((a + b)^2 * (a + b + 1)),
                      a * b / ((a + b)^2 * (a + b + 1))),
  Rhat = c(calculate_rhat(x_kept), calculate_rhat(y_kept)),
  check.names = FALSE
)

knitr::kable(gibbs_summary, digits = 4, row.names = FALSE,
             col.names = c("变量", "均值", "理论均值", "方差", "理论方差", "R-hat"),
             caption = "Gibbs 采样的矩、理论矩与 Gelman-Rubin 诊断")

## ----hw1020-20, echo=TRUE, fig.cap="上排为 X、Y 的四链轨迹，虚线标记预热结束；下排为保留状态的边际分布，橙色点或曲线为理论边际分布"----
par(mfrow = c(2, 2), mar = c(2.8, 3.8, 2.0, 0.8), mgp = c(2, 0.6, 0),
    cex.main = 0.9, cex.lab = 0.85, cex.axis = 0.8)
for (nm in c("x", "y")) {
  traces <- do.call(cbind, lapply(gibbs_chains, function(z) z[[nm]]))
  matplot(traces, type = "l", lty = 1,
          main = paste("Gibbs trace:", toupper(nm)),
          xlab = "State index", ylab = toupper(nm))
  abline(v = burn, lty = 2, col = "gray40")
}

k <- 0:n
theory_x <- exp(lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b))
empirical_x <- tabulate(as.integer(x_kept) + 1L, nbins = n + 1L) / length(x_kept)
plot(k, empirical_x, type = "h", lwd = 3, xlab = "X", ylab = "Probability",
     main = "Marginal X", ylim = c(0, max(empirical_x, theory_x) * 1.05))
points(k, theory_x, col = "orange", pch = 16, cex = 0.7)

hist(as.vector(y_kept), breaks = 30, probability = TRUE,
     main = "Marginal Y vs Beta", xlab = "Y", ylab = "Density",
     col = "gray90", border = "white")
curve(dbeta(x, a, b), add = TRUE, col = "orange", lwd = 2)

## ----hw1027-1, echo=TRUE------------------------------------------------------
x <- 0.1
log_exp_x <- log(exp(x))
exp_log_x <- exp(log(x))
tab_13_1 <- data.frame(
  operation = c("log(exp(x))", "exp(log(x))"),
  difference = formatC(c(log_exp_x, exp_log_x) - x, format = "e", digits = 2),
  exact = c(log_exp_x, exp_log_x) == x,
  all.equal = c(as.character(all.equal(log_exp_x, x)),
                as.character(all.equal(exp_log_x, x)))
)
knitr::kable(tab_13_1, caption = "x = 0.1 时两种往返的结果")

## ----hw1027-2, echo=TRUE------------------------------------------------------
x_extreme <- c(1000, -1000)
log_exp_extreme <- log(exp(x_extreme))

tab_13_2 <- data.frame(
  x = x_extreme,
  exp_x = exp(x_extreme),
  log_exp_x = log_exp_extreme,
  exact = log_exp_extreme == x_extreme,
  all.equal = vapply(seq_along(x_extreme), function(i) {
    isTRUE(all.equal(log_exp_extreme[i], x_extreme[i]))
  }, logical(1))
)
knitr::kable(
  tab_13_2,
  caption = "x 取 ±1000 时的往返结果"
)

all.equal(log(exp(x_extreme)), x_extreme)

## ----hw1027-3, echo=TRUE------------------------------------------------------
series_term <- function(k, a, d) {
  log_norm <- 0.5 * log(sum(a^2))
  log_abs <- -lgamma(k + 1) - k * log(2) +
    (2 * k + 2) * log_norm - log(2 * k + 1) -
    log(2 * k + 2) + lgamma((d + 1) / 2) +
    lgamma(k + 1.5) - lgamma(k + d / 2 + 1)
  ifelse(k %% 2 == 0, 1, -1) * exp(log_abs)
}

a <- c(1, 2)
d <- length(a)
k_demo <- c(0, 1, 2, 5, 10, 20)

tab_13_3 <- data.frame(
  k = k_demo,
  term = vapply(k_demo, function(k) {
    format(series_term(k, a, d), digits = 7)
  }, character(1))
)
knitr::kable(tab_13_3, caption = "级数的前几项")

## ----hw1027-4, echo=TRUE------------------------------------------------------
series_sum <- function(a, d, tol = 1e-12,
                       max_terms = 1e5) {
  log_norm <- 0.5 * log(sum(a^2))
  total <- 0
  for (k in 0:max_terms) {
    term <- series_term(k, a, d)
    total <- total + term
    q <- exp(2 * log_norm - log(2) - log(k + d / 2 + 1))
    tail_bound <- abs(term) * q / (1 - q)
    if (q < 1 && tail_bound <= tol * max(1, abs(total))) {
      return(list(value = total, terms_used = k,
                  tail_bound = tail_bound))
    }
  }
  list(value = total, terms_used = max_terms,
       tail_bound = NA_real_)
}

## ----hw1027-5, echo=TRUE------------------------------------------------------
ans_13_3 <- series_sum(a = c(1, 2), d = 2)

tab_13_4 <- data.frame(
  squared_norm = sum(c(1, 2)^2),
  terms_used = ans_13_3$terms_used,
  sum = sprintf("%.10f", ans_13_3$value),
  tail_bound = formatC(ans_13_3$tail_bound,
                       format = "e", digits = 1)
)
knitr::kable(
  tab_13_4,
  col.names = c("squared norm", "terms used", "sum",
                "tail bound"),
  caption = "级数的和与截断误差上界"
)

## ----hw1027-6, echo=TRUE------------------------------------------------------
S_prev <- function(a, k) {
  z <- sqrt(a^2 * (k - 1) / (k - a^2))
  pt(z, df = k - 1, lower.tail = FALSE)
}
S_current <- function(a, k) {
  z <- sqrt(a^2 * k / (k + 1 - a^2))
  pt(z, df = k, lower.tail = FALSE)
}

k_values <- c(4:25, 100, 500, 1000)
A <- vapply(k_values, function(k) {
  uniroot(function(a) S_prev(a, k) - S_current(a, k),
          interval = c(1, 1.9), tol = 1e-12)$root
}, numeric(1))

tab_13_5 <- data.frame(
  k = k_values,
  A_k = sprintf("%.10f", A),
  S_at_A = sprintf("%.6f", S_prev(A, k_values))
)
knitr::kable(
  tab_13_5,
  col.names = c("k", "A(k)", "S at A(k)"),
  caption = "各 k 下的交点 A(k)"
)

## ----hw1027-7, echo=TRUE, fig.cap="上五幅为部分 $k$ 下差值 $S_{k-1}(a)-S_k(a)$ 的曲线（虚线为 0，点线为交点），右下为 $A(k)$ 随 $k$ 的变化（虚线为 $\\sqrt{3}$）"----
k_show <- c(4, 25, 100, 500, 1000)
par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
for (k in k_show) {
  a_grid <- seq(0.5, min(3, sqrt(k) * (1 - 1e-8)),
                length.out = 400)
  plot(a_grid, S_prev(a_grid, k) - S_current(a_grid, k),
       type = "l", xlab = "a",
       ylab = expression(S[k-1](a) - S[k](a)),
       main = paste("k =", k))
  abline(h = 0, lty = 2)
  abline(v = A[match(k, k_values)], lty = 3)
}
plot(k_values, A, log = "x", type = "b", pch = 20,
     xlab = "k", ylab = "A(k)")
abline(h = sqrt(3), lty = 2)

## ----hw1027-8, echo=TRUE------------------------------------------------------
integral_equation <- function(a, k) {
  c_left <- sqrt(a^2 * (k - 1) / (k - a^2))
  c_right <- sqrt(a^2 * k / (k + 1 - a^2))
  coef_left <- exp(log(2) + lgamma(k / 2) -
    0.5 * log(pi * (k - 1)) - lgamma((k - 1) / 2))
  coef_right <- exp(log(2) + lgamma((k + 1) / 2) -
    0.5 * log(pi * k) - lgamma(k / 2))
  integral_left <- integrate(
    function(u) (1 + u^2 / (k - 1))^(-k / 2),
    lower = 0, upper = c_left,
    rel.tol = 1e-11, abs.tol = 1e-13
  )$value
  integral_right <- integrate(
    function(u) (1 + u^2 / k)^(-(k + 1) / 2),
    lower = 0, upper = c_right,
    rel.tol = 1e-11, abs.tol = 1e-13
  )$value
  coef_left * integral_left - coef_right * integral_right
}

A_integral <- vapply(k_values, function(k) {
  uniroot(integral_equation, interval = c(1, 1.9),
          k = k, tol = 1e-12)$root
}, numeric(1))

tab_13_6 <- data.frame(
  k = k_values,
  A_from_t = sprintf("%.10f", A),
  A_from_integral = sprintf("%.10f", A_integral),
  difference = formatC(abs(A_integral - A),
                       format = "e", digits = 1)
)
knitr::kable(
  tab_13_6, col.names = c("k", "A from t-tails",
                          "A from integrals", "difference"),
  caption = "13.4 与 13.5 所求的根"
)

## ----hw1027-9, echo=TRUE------------------------------------------------------
cauchy_cdf <- function(x, eta = 0, theta = 1) {
  0.5 + atan((x - eta) / theta) / pi
}

x_test <- c(-Inf, -10, -1, 0, 1, 5, 10, Inf)
cdf_manual <- cauchy_cdf(x_test, eta = 2, theta = 3)
cdf_builtin <- pcauchy(x_test, location = 2, scale = 3)

tab_13_7 <- data.frame(
  x = x_test,
  manual = cdf_manual,
  pcauchy = cdf_builtin,
  difference = formatC(cdf_manual - cdf_builtin,
                       format = "e", digits = 2)
)
knitr::kable(
  tab_13_7, col.names = c("x", "manual", "pcauchy",
                          "difference"),
  format.args = list(digits = 10),
  caption = "自编分布函数与 pcauchy() 的比较"
)

sprintf("%.17g", c(cdf_manual[2], cdf_builtin[2]))
max(abs(cdf_manual - cdf_builtin))

## ----hw1103-1, echo=TRUE------------------------------------------------------
simplex_min <- function(A, b, c, maxit = 200L) {
  A <- as.matrix(A)
  m <- nrow(A)
  n <- ncol(A)
  stopifnot(length(b) == m, length(c) == n, all(b >= 0))

  tab <- cbind(A, diag(m), b)
  cost <- c(c, rep(0, m))
  basis <- (n + 1L):(n + m)
  iter <- 0L

  repeat {
    cb <- cost[basis]
    z <- as.vector(cb %*% tab[, 1:(n + m), drop = FALSE])
    rc <- cost - z
    enter <- which(rc < -1e-12)
    if (!length(enter)) break
    j <- enter[1L]
    col <- tab[, j]
    if (all(col <= 1e-12)) stop("目标函数无界")
    ratio <- ifelse(col > 1e-12, tab[, n + m + 1L] / col, Inf)
    leave <- which.min(ratio)
    tab[leave, ] <- tab[leave, ] / tab[leave, j]
    for (i in seq_len(m)) {
      if (i != leave) tab[i, ] <- tab[i, ] - tab[i, j] * tab[leave, ]
    }
    basis[leave] <- j
    iter <- iter + 1L
    if (iter > maxit) stop("超过最大迭代次数")
  }

  sol <- numeric(n + m)
  sol[basis] <- tab[, n + m + 1L]
  list(x = sol[seq_len(n)],
       slack = sol[(n + 1L):(n + m)],
       objective = sum(cost * sol),
       iterations = iter,
       reduced = cost - as.vector(cost[basis] %*% tab[, 1:(n + m), drop = FALSE]))
}

r1 <- simplex_min(rbind(c(2, 1, 1), c(1, -1, 3)), c(2, 3), c(4, 2, 9))
cat("x =", r1$x, "  Z =", r1$objective, "\n")
cat("转轴 =", r1$iterations, "  松弛 =", r1$slack, "\n")
cat("检验数 =", r1$reduced, "\n")

## ----hw1103-2, echo=TRUE------------------------------------------------------
exp_trunc_moments <- function(u, v, lambda) {
  stopifnot(lambda > 0, length(u) == length(v), all(v > u), all(u >= 0))
  eu <- exp(-lambda * u)
  ev <- exp(-lambda * v)
  d <- eu - ev
  if (any(d <= 0)) stop("区间端点或参数不合法。")
  w <- (u * eu - v * ev) / d
  m1 <- 1 / lambda + w
  m2 <- (u^2 * eu - v^2 * ev) / d + 2 * w / lambda + 2 / lambda^2
  list(mean = m1, var = m2 - m1^2)
}

exp_interval_loglik <- function(u, v, lambda) {
  sum(log(exp(-lambda * u) - exp(-lambda * v)))
}

fit_em_interval <- function(u, v, lambda0 = 0.5, tol = 1e-10, maxit = 5000L) {
  stopifnot(lambda0 > 0, tol > 0, maxit >= 1)
  lambda <- lambda0
  path <- lambda
  for (k in seq_len(maxit)) {
    lambda_new <- 1 / mean(exp_trunc_moments(u, v, lambda)$mean)
    path <- c(path, lambda_new)
    if (abs(lambda_new - lambda) < tol) {
      lambda <- lambda_new
      break
    }
    lambda <- lambda_new
  }
  list(method = "EM",
       estimate = lambda,
       iterations = length(path) - 1L,
       path = path,
       loglik = vapply(path, function(z) exp_interval_loglik(u, v, z), numeric(1)))
}

fit_nr_interval <- function(u, v, lambda0 = 0.5, tol = 1e-10, maxit = 200L) {
  stopifnot(lambda0 > 0, tol > 0, maxit >= 1)
  n <- length(u)
  lambda <- lambda0
  path <- lambda
  for (k in seq_len(maxit)) {
    mom <- exp_trunc_moments(u, v, lambda)
    score <- n / lambda - sum(mom$mean)
    info <- n / lambda^2 - sum(mom$var)
    if (!is.finite(info) || info <= 0) stop("观测信息量非正，Newton 步失效。")
    lambda_new <- lambda + score / info
    path <- c(path, lambda_new)
    if (abs(lambda_new - lambda) < tol) {
      lambda <- lambda_new
      break
    }
    lambda <- lambda_new
  }
  list(method = "Newton-Raphson",
       estimate = lambda,
       iterations = length(path) - 1L,
       path = path,
       loglik = vapply(path, function(z) exp_interval_loglik(u, v, z), numeric(1)))
}

## ----hw1103-3, echo=TRUE------------------------------------------------------
u <- c(2, 2, 11, 0, 1, 1, 5, 2, 3, 0)
v <- c(3, 3, 12, 1, 2, 2, 6, 3, 4, 1)
n_obs <- length(u)
lambda0 <- 0.5
tol <- 1e-10

fit_em <- fit_em_interval(u, v, lambda0, tol)
fit_nr <- fit_nr_interval(u, v, lambda0, tol)
mle <- fit_em$estimate
i_com <- n_obs / mle^2
i_obs <- i_com - sum(exp_trunc_moments(u, v, mle)$var)

res <- list(
  fit_em = fit_em, fit_nr = fit_nr, n = n_obs,
  mle = mle, lambda0 = lambda0, tol = tol,
  score = n_obs / mle - sum(exp_trunc_moments(u, v, mle)$mean),
  i_obs = i_obs, i_com = i_com, r = 1 - i_obs / i_com,
  err_em = abs(fit_em$path - mle) / mle,
  err_nr = abs(fit_nr$path - mle) / mle
)

## ----hw1103-4, echo=TRUE------------------------------------------------------
fit_tab <- data.frame(
  method = c("EM", "Newton-Raphson"),
  estimate = c(res$fit_em$estimate, res$fit_nr$estimate),
  iterations = c(res$fit_em$iterations, res$fit_nr$iterations),
  loglik = c(tail(res$fit_em$loglik, 1), tail(res$fit_nr$loglik, 1))
)
fit_out <- fit_tab
fit_out$estimate <- sprintf("%.9f", fit_out$estimate)
fit_out$loglik <- sprintf("%.6f", fit_out$loglik)

knitr::kable(fit_out, row.names = FALSE,
             col.names = c("方法", "估计值", "迭代次数", "对数似然"),
             caption = "两种算法在给定数据上的结果（$\\lambda_0=0.5$，容差 $10^{-10}$）")

## ----hw1103-5, echo=TRUE------------------------------------------------------
cat(sprintf("score = %.2e   I_obs = %.4f   I_com = %.4f   r = %.6f\n",
            res$score, res$i_obs, res$i_com, res$r))
cat("EM 相对误差:", sprintf("%.2e", res$err_em), "\n")
cat("NR 相对误差:", sprintf("%.2e", res$err_nr), "\n")
cat("NR 第一步:", sprintf("%.6f", res$fit_nr$path[2]), "\n")
cat("对数似然: 起点", sprintf("%.6f", res$fit_em$loglik[1]),
    "终点", sprintf("%.6f", tail(res$fit_em$loglik, 1)), "\n")

## ----hw1103-6, echo=TRUE, fig.cap="左图：两种算法的相对误差随迭代次数的变化（纵轴取对数）；右图：对应的观测对数似然轨迹。"----
par(mfrow = c(1, 2), mar = c(4.3, 4.6, 2.8, 1.0))
plot(seq_along(res$err_em) - 1, pmax(res$err_em, 1e-16),
     log = "y", type = "b", pch = 19, col = "steelblue",
     xlab = "Iteration", ylab = "Relative error",
     main = "(a) Relative error")
lines(seq_along(res$err_nr) - 1, pmax(res$err_nr, 1e-16),
      type = "b", pch = 17, col = "firebrick")
legend("topright", legend = c("EM", "Newton-Raphson"),
       col = c("steelblue", "firebrick"), pch = c(19, 17),
       lty = 1, bty = "n", cex = 0.9)
plot(res$fit_em$loglik, type = "b", pch = 19,
     col = "steelblue", xlab = "Iteration",
     ylab = "Log-likelihood", main = "(b) Log-likelihood")
lines(res$fit_nr$loglik, type = "b", pch = 17,
      col = "firebrick")
legend("bottomright", legend = c("EM", "Newton-Raphson"),
       col = c("steelblue", "firebrick"), pch = c(19, 17),
       lty = 1, bty = "n", cex = 0.9)

## ----hw1124-1, echo=TRUE------------------------------------------------------
gibbs_r <- function(m, n, a, b, x0, y0) {
  chain <- matrix(0, nrow = m + 1L, ncol = 2L,
                  dimnames = list(NULL, c("x", "y")))
  chain[1L, 1L] <- x0
  chain[1L, 2L] <- y0
  for (i in seq_len(m)) {
    chain[i + 1L, 1L] <- rbinom(1L, n, chain[i, 2L])
    chain[i + 1L, 2L] <- rbeta(1L, chain[i + 1L, 1L] + a,
                               n - chain[i + 1L, 1L] + b)
  }
  chain
}

## ----hw1124-2, echo=TRUE------------------------------------------------------
m_chain <- 20000L
burn <- 2000L
n_g <- 20L
a_g <- 2
b_g <- 2

chain <- gibbs_r(m_chain, n_g, a_g, b_g, x0 = 10L, y0 = 0.5)
keep <- seq.int(burn + 2L, m_chain + 1L)
x_chain <- chain[keep, "x"]
y_chain <- chain[keep, "y"]
n_keep <- length(keep)

dim(chain)
head(chain, 3)

## ----hw1124-3, echo=TRUE, fig.cap="样本分位数与理论分位数的比较：左图为 $x$ 与 beta-binomial 分布，右图为 $y$ 与 $\\mathrm{Beta}(2,2)$ 分布。"----
log_pmf <- lchoose(n_g, 0:n_g) +
  lbeta((0:n_g) + a_g, n_g - (0:n_g) + b_g) - lbeta(a_g, b_g)
cdf_bb <- cumsum(exp(log_pmf))
q_bb <- function(p) {
  vapply(p, function(pp) min(which(cdf_bb >= pp)) - 1L, numeric(1))
}

par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.2, 1.0))
qqplot(q_bb(ppoints(n_keep)), sort(x_chain),
       xlab = "Theoretical quantiles", ylab = "Sample quantiles",
       main = "(a) x", pch = 19, cex = 0.25, col = "grey35")
abline(0, 1, col = "red", lwd = 1.5)
qqplot(qbeta(ppoints(n_keep), a_g, b_g), sort(y_chain),
       xlab = "Theoretical quantiles", ylab = "Sample quantiles",
       main = "(b) y", pch = 19, cex = 0.25, col = "grey35")
abline(0, 1, col = "red", lwd = 1.5)

## ----hw1124-4, echo=TRUE------------------------------------------------------
probs <- seq(0.05, 0.95, by = 0.05)
dev <- c(x = max(abs(quantile(x_chain, probs, type = 1) - q_bb(probs))),
         y = max(abs(quantile(y_chain, probs) - qbeta(probs, a_g, b_g))))

moments <- data.frame(
  quantity = c("均值 x", "方差 x", "均值 y", "方差 y"),
  sample = c(mean(x_chain), var(x_chain), mean(y_chain), var(y_chain)),
  theory = c(n_g * a_g / (a_g + b_g),
             n_g * a_g * b_g * (a_g + b_g + n_g) /
               ((a_g + b_g)^2 * (a_g + b_g + 1)),
             a_g / (a_g + b_g),
             a_g * b_g / ((a_g + b_g)^2 * (a_g + b_g + 1)))
)
moments_out <- moments
moments_out$sample <- sprintf("%.4f", moments_out$sample)
moments_out$theory <- sprintf("%.4f", moments_out$theory)

knitr::kable(moments_out, row.names = FALSE,
             col.names = c("统计量", "链上样本", "理论值"),
             caption = "两个边际的均值与方差（$a=b=2$，$n=20$）")

acf1 <- c(x = as.numeric(acf(x_chain, lag.max = 1, plot = FALSE)$acf)[2],
          y = as.numeric(acf(y_chain, lag.max = 1, plot = FALSE)$acf)[2])
ess <- n_keep * (1 - acf1) / (1 + acf1)
se_mean <- c(x = sqrt(var(x_chain) / ess[["x"]]),
             y = sqrt(var(y_chain) / ess[["y"]]))

cat(sprintf("参与比较的样本量: %d\n", n_keep))
cat(sprintf("19 个概率水平上的最大偏差: x = %.0f, y = %.4f\n",
            dev[["x"]], dev[["y"]]))
cat(sprintf("样本相关系数: %.4f\n", cor(x_chain, y_chain)))
cat(sprintf("滞后 1 期自相关: x = %.4f, y = %.4f（理论系数 %.4f）\n",
            acf1[["x"]], acf1[["y"]], n_g / (n_g + a_g + b_g)))
cat(sprintf("有效样本量: x = %.0f, y = %.0f\n", ess[["x"]], ess[["y"]]))
cat(sprintf("均值的 MC 标准误: x = %.4f, y = %.4f\n",
            se_mean[["x"]], se_mean[["y"]]))
cat(sprintf("均值偏差 / 标准误: x = %.2f, y = %.2f\n",
            abs(mean(x_chain) - n_g * a_g / (a_g + b_g)) / se_mean[["x"]],
            abs(mean(y_chain) - a_g / (a_g + b_g)) / se_mean[["y"]]))

## ----hw1124-5, echo=TRUE------------------------------------------------------
n_obs <- 300L
p_obs <- 20L
X <- matrix(rnorm(n_obs * p_obs), n_obs, p_obs)
beta <- c(1, -0.5, 0.3, rep(0, p_obs - 3L))
y <- as.numeric(X %*% beta) + rnorm(n_obs, sd = 0.1)
lam_max <- max(abs(crossprod(X, y))) / n_obs
lambdas <- lam_max * 0.8^(0:19)

diff_lasso <- max(abs(SA26204154::lasso_path_cpp(X, y, lambdas) -
                        SA26204154::lasso_path_r(X, y, lambdas)))

bm <- microbenchmark::microbenchmark(
  cpp = SA26204154::lasso_path_cpp(X, y, lambdas),
  R = SA26204154::lasso_path_r(X, y, lambdas),
  times = 50
)
bm_tab <- summary(bm, unit = "ms")
rownames(bm_tab) <- NULL

knitr::kable(bm_tab, digits = 3, row.names = FALSE,
             col.names = c("内核", "最小", "下四分位", "均值", "中位数",
                           "上四分位", "最大", "重复次数"),
             caption = "一次完整路径求解的耗时（毫秒，$n=300$，$p=20$，20 个 $\\lambda$）")

cat(sprintf("两个内核的最大绝对差: %.2e\n", diff_lasso))
cat(sprintf("中位耗时比 R / cpp: %.2f\n",
            bm_tab$median[2] / bm_tab$median[1]))

