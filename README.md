# SA26204154

R package for the final project of the course in Statistical Computing and
Optimization. The package implements **two-layer model averaging (TLMA)**, the
hierarchical aggregation of sparse local portfolios studied in the accompanying
manuscript, together with the benchmark portfolios it is compared against, and it
carries the eleven homework assignments of the semester as a second vignette.

## Installation

```r
# install.packages("devtools")
devtools::install_github("Nofortnight/SA26204154")
```

The package contains compiled code, so a working toolchain is needed for a source
installation; on Windows, Rtools matching the R version is sufficient.

## What is inside

| component | content |
| --- | --- |
| `R/tlma.R` | the estimator, the rolling backtest, and the R baseline of the solver |
| `src/tlma.cpp` | coordinate descent for the lasso path, registered through Rcpp |
| `data/djia30.rda` | monthly Dow Jones panel and Fama-French factors, 1977-2016 |
| `data/ff100.rda` | Fama-French 10x10 portfolios and factors, 1963-2026 |
| `vignettes/tlma.Rmd` | the method, its API, the speed comparison and the empirical results |
| `vignettes/homework.Rmd` | the eleven homework assignments, self-contained |

## The main functions

```r
library(SA26204154)

data(djia30)
fit <- tlma_weights(djia30$R[421:480, ], djia30$F[421:480, ],
                    m = 15, B = 400, G = 40, risk_target = 0.05)
fit$weights
fit$factor_weights

bt <- tlma_backtest(djia30$R, djia30$F, window = 60,
                    methods = c("tlma_mv", "maxser", "mv_ls", "gmv_ls",
                                "kz", "factor", "ew"))
bt$stats

# the compiled kernel against its R baseline
X <- matrix(rnorm(240 * 20), 240, 20)
y <- X[, 1] - 0.5 * X[, 2] + rnorm(240)
lambdas <- 10^seq(log10(0.8), log10(0.02), length.out = 25)
max(abs(lasso_path_r(X, y, lambdas) - lasso_path_cpp(X, y, lambdas)))
```

## Vignettes

```r
vignette("tlma", package = "SA26204154")
vignette("homework", package = "SA26204154")
```

A prebuilt copy of both vignettes is also in `inst/doc/`.

## Data

`djia30` is a monthly panel of 31 securities that were Dow Jones Industrial Average
constituents at some point between January 1977 and December 2016 and have a complete
return record over the window, with returns in excess of the risk-free rate, together
with the three Fama-French factors. The set is chosen ex post, so the panel carries
selection bias, and each series covers months before the security joined the index
and after it left.

`ff100` is the wide-cross-section counterpart: the Fama-French 10x10 portfolios
formed on market equity and book-to-market, 94 of the hundred, over January 1963
to September 2026, with the three factors. It is the wide cross-section on which
the two-layer estimator is measured against the classical rules.

## License

GPL (>= 2).
