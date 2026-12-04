<!-- badges: start -->
[![Project Status: Active – The project has reached a stable, usable state and is being actively developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![R-CMD-check](https://github.com/Fifis/fmlogit/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Fifis/fmlogit/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/Fifis/fmlogit/graph/badge.svg)](https://app.codecov.io/gh/Fifis/fmlogit)
<!-- badges: end -->


# fmlogit <img src="man/figures/logo.png" align="right" height="120" alt="" />

**Fractional multinomial logit for shares that add up to one.**

The `fmlogit` package estimates how covariates relate to the division of a
total among several categories. It provides fitted shares, marginal and
discrete effects, robust inference, and simple plots.

The main methodological reference is
[Mullahy (2015)](https://doi.org/10.1515/jem-2012-0006). Also,
[Wulff’s guide](https://doi.org/10.1177/1094428114560024)
to interpreting multinomial logit results
explains why predicted outcomes and partial effects are useful alongside
coefficient tables.

## What is the fractional multinomial logit model?

Many outcomes describe how a resource is divided: a household’s spending
across goods, a portfolio across asset classes, or a day across activities.
Each observation contains several shares, each between zero and one, which
together sum to one. A person may divide time among several activities on
the same day, giving shares such as 0.5, 0.3, and 0.2.

The model describes the **conditional mean** of each share: the average
allocation among observations with given covariate values. For observation
`i` and category `j` in a system of `J` categories, the mean function is

$$
p_{ij} = E(y_{ij} \mid x_i) = \frac{\exp(x_i' \beta_j)}{\sum_{h=1}^{J} \exp(x_i' \beta_h)},
\qquad \beta_1 = 0.
$$

Here `x_i` contains the covariates and an intercept. All categories enter the
same denominator, which makes their fitted shares add up to one. The first
category is the reference, or baseline; its coefficients are set to zero
to identify the model. Its fitted share and partial effects are still
estimated and can be substantial.

The same notation is used throughout the package:

| Name | Meaning |
| --- | --- |
| `N`, `J`, `K` | Numbers of retained observations, outcomes, and design columns, including the intercept. |
| `y` | `N`-by-`J` matrix of observed shares; the baseline outcome is first. |
| `x` | `N`-by-`K` design matrix; the first column is the intercept. |
| `beta` | `J`-by-`K` coefficient matrix; the first row is zero. |
| `theta` | The `d = (J - 1) * K` free coefficients, stacked by outcome, with the intercept first in each block. |
| `eta` | `N`-by-`J` matrix of linear indices, with entries `x_i' beta_j`. |
| `p` | `N`-by-`J` matrix of conditional mean shares. |
| `weights` | The `N` non-negative relative observation weights, such as counts or survey weights. |
| `cluster`, `n.clusters` | `N` cluster identifiers and the number of positive-weight clusters, when clustering is requested. |

Mullahy writes the mean share as ξ and uses the last outcome as the
baseline. Here `p` denotes the same mean, and `eta` denotes the linear
index. Changing the baseline changes the coefficient representation,
while fitted shares and partial effects remain the same.

Observed shares may be exactly zero or one. They may be used directly,
without replacing zeros by small positive numbers or taking logarithms of
the observed shares. For finite coefficients, fitted conditional means are
strictly within the unit interval. Allowing observed zeros does not mean
the model estimates the probability that a share is exactly zero.

The model follows the fractional-response approach of Papke and Wooldridge,
extended to a system of shares by Mullahy. It specifies conditional means
without requiring a complete distribution for the shares. Its consistency
still relies on a correctly specified mean function and the usual
identification and sampling conditions.

## How to install fmlogit

Install the development version from the current repository:

```r
install.packages("remotes")
remotes::install_github("Fifis/fmlogit")
library(fmlogit)
```

## A small example: simulating clustered data

The following example generates shares for three activities, with a
continuous income index and an urbanisation factor taking values 0, 1, and 2
with equal probability. Simulated counts provide a convenient way to construct
the example shares; the estimator also accepts shares without an underlying
count denominator. There are 100 observations in 20 independent clusters of
5 observations each, with 25 multinomial trials per observation. 
Urbanisation level 0 is the reference category for this covariate.

```r
set.seed(123)
N <- 100; G <- 20; m <- 25
cluster <- rep(seq_len(G), each = N/G)
rho <- 0.98

# Strongly clustered covariates
x <- data.frame(
  income = rchisq(G, 3.8)[cluster] + rchisq(N, 0.2),
  urban = factor(sample(0:2, G, replace = TRUE)[cluster], levels = 0:2)
)
weights <- runif(N, 1, 5) + as.numeric(as.character(x$urban))

# Conditional mean shares
eta <- with(x, cbind(home = 0,
                     travel = 1 - 0.5*income + (urban == 1) + 0.5*(urban == 2),
                     other = -1 + 0.5*income - 0.5*(urban == 1) - (urban == 2)))
p <- exp(eta)
p <- p / rowSums(p)

# Strongly correlated multinomial draws
u <- pnorm(sqrt(rho)*matrix(rnorm(G*m), G)[cluster, ] +
           sqrt(1-rho)*matrix(rnorm(N*m), N))
a <- rowMeans(u < p[, 1])
b <- rowMeans(u < p[, 1] + p[, 2])
y <- cbind(home = a, travel = b - a, other = 1 - b)
```

The rows of `y` are observations and its columns are outcome shares.
The rows of `x` describe the same observations. Here `home` is the
baseline because it is the first column of `y`.
The illustrative weights are independently drawn from a uniform distribution
between 1 and 5 and increased by the numeric value of `urban`.
In a survey application, supply the appropriate sampling
weights for the population you wish to describe.

The covariates are deliberately generated with little within-cluster variation
to illustrate the importance of cluster-robust inference. Income is the sum
of independent cluster-specific and observation-specific chi-squared variables
with 3.8 and 0.2 degrees of freedom, respectively. Its marginal distribution
remains chi-squared with four degrees of freedom, but its within-cluster
correlation is 0.95. Urbanisation is constant within each cluster.

The latent normal variables used to generate multinomial draws have
within-cluster correlation 0.98. Applying the standard normal CDF gives
marginally uniform draws; allocating them using the cumulative probabilities
in `p` preserves the exact conditional mean $E(y_{ij} \mid x_i) = p_{ij}$.
Similar covariate profiles and strongly correlated share residuals generate
similar score vectors within clusters. Treating these observations as
independent can therefore substantially underestimate coefficient uncertainty.
The cluster-robust covariance estimator accounts for their dependence.

## Estimation

Fit the model using the default optimiser and the simulated observation weights.
Put the share columns on the left of the formula with `cbind()` and the
covariates on the right. The first share, `home`, is the baseline.
Supply a base data frame or matrix as `data`. For tibbles and data.tables,
use `as.data.frame()` first.
The examples use the defaults: HC1 without clusters and CR1 with clusters.
All examples below use the same simulated data unless stated otherwise.
Printing `fit` shows a `Call` pseudo formula for the processed design,
including `(Intercept)` and the expanded factor columns, followed by numeric
coefficients for every outcome. An asterisk marks the baseline outcome,
whose coefficients are fixed at zero.
`summary(fit)` prints a numeric coefficient table labelled by non-baseline outcome
and covariate, with the selected standard errors, z statistics, two-sided
normal p-values, and significance symbols. The fixed baseline is not tested.

```r
d <- data.frame(y, x)
fit0 <- fmlogit(y, x, weights = weights)
fit <- fmlogit(cbind(home, travel, other) ~ income + urban,
               data = d, weights = weights)
fit
identical(coef(fit0), coef(fit))
```

```
Call:
(home*, travel, other) ~ (Intercept) + income + urban1 + urban2

Coefficients:
            home  travel   other
(Intercept)    0  1.1824 -1.0619
income         0 -0.5393  0.4674
urban1         0  0.8712 -0.5965
urban2         0  0.5369 -1.1348
```

```r
summary(fit)
```

```
Call:
(home*, travel, other) ~ (Intercept) + income + urban1 + urban2

Baseline: home (coefficients fixed at zero)
Standard errors: HC1

Coefficients:
                   Estimate Std. Error z value Pr(>|z|)
travel:(Intercept)   1.1824     0.1149   10.29  < 2e-16 ***
travel:income       -0.5393     0.0346  -15.58  < 2e-16 ***
travel:urban1        0.8712     0.1424    6.12  9.5e-10 ***
travel:urban2        0.5369     0.1110    4.84  1.3e-06 ***
other:(Intercept)   -1.0619     0.1842   -5.76  8.2e-09 ***
other:income         0.4674     0.0487    9.60  < 2e-16 ***
other:urban1        -0.5965     0.1308   -4.56  5.1e-06 ***
other:urban2        -1.1348     0.1952   -5.81  6.1e-09 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

In-sample share diagnostics:
       Observed Fitted   RMSE Pr(y=0) Pr(y=1)
home       0.26   0.26 0.0825  0.0370   0.000
travel     0.35   0.35 0.0665  0.1069   0.000
other      0.39   0.39 0.0847  0.0736   0.037

Observations: 100; free parameters: 8
Quasi-log-likelihood: -304
Joint Wald test of slopes: chi-squared = 629 on 6 df, p-value = <2e-16

    Null quasi-deviance: 59.49 on 198 degrees of freedom
Residual quasi-deviance:  8.44 on 192 degrees of freedom
AIC: 624

Optimiser: BHHH maximisation
Iterations: 15
Convergence code: 8
Message: successive function values within relative tolerance limit (reltol)

Optimisation took 0.37 seconds
```

```r
head(fitted(fit))
```

```
       home    travel     other
1 0.3231265 0.4374227 0.2394507
2 0.3234794 0.4358143 0.2407063
3 0.3231265 0.4374227 0.2394507
4 0.3371587 0.2738642 0.3889771
5 0.3250176 0.4285932 0.2463892
6 0.3010498 0.0554388 0.6435114
```

The summary compares observed and fitted mean shares, reports response-scale
RMSE, and describes observations at zero and one for each outcome. These
weighted, in-sample diagnostics follow Mullahy's emphasis on assessing fit
on the response scale; they are neither cross-validation results nor formal
specification tests. Null and residual deviances use relative weights
normalised to mean one among retained positive-weight observations, so they
are unchanged by rescaling all weights. Their degrees of freedom count
`J - 1` response dimensions per retained positive-weight row under an
independence convention. They are descriptive and do not adjust for
clustering. AIC is calculated as `-2*likelihood + 2*K*(J-1)`, using the
original weighted quasi-log-likelihood. It is a numeric descriptive criterion
and changes when the input weights are rescaled; it does not arise from a
full distributional likelihood. Use `AIC(fit)` to extract the value,
`AIC(fit, k = ...)` to change the penalty per free coefficient, or supply
several fitted models to obtain a comparison table. Comparisons require
the same response, observations, and weight scale.

The returned summary keeps a stacked numeric coefficient table in
`$coefficients` and a list of numeric Wald tables by outcome in `$tables`.
The stored numbers retain full precision. The fit also saves the actual
function call in `$call`, the processed pseudo formula in `$formula.text`,
and the `maxLik` method, iteration count, convergence code and message in
`$optimiser`.

## Inference

Compare heteroskedasticity-robust HC1 standard errors with cluster-robust
CR1 standard errors for the simulated clusters.

```r
fit.cluster <- fmlogit(y, x, weights = weights, cluster = cluster)
summary(fit.cluster)
```

```
Call:
(home*, travel, other) ~ (Intercept) + income + urban1 + urban2

Baseline: home (coefficients fixed at zero)
Standard errors: CR1 (20 clusters)

Coefficients:
                   Estimate Std. Error z value Pr(>|z|)
travel:(Intercept)   1.1824     0.1820    6.50  8.1e-11 ***
travel:income       -0.5393     0.0472  -11.43  < 2e-16 ***
travel:urban1        0.8712     0.2569    3.39  0.00069 ***
travel:urban2        0.5369     0.1788    3.00  0.00268 **
other:(Intercept)   -1.0619     0.3852   -2.76  0.00584 **
other:income         0.4674     0.0986    4.74  2.2e-06 ***
other:urban1        -0.5965     0.2600   -2.29  0.02181 *
other:urban2        -1.1348     0.4001   -2.84  0.00457 **
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

<truncated>
```

```r
se <- cbind(HC1 = sqrt(diag(vcov(fit))), CR1 = sqrt(diag(vcov(fit.cluster))))
round(cbind(se, ratio = se[, "CR1"]/se[, "HC1"]), 4)
```

```
                      HC1    CR1  ratio
travel:(Intercept) 0.1149 0.1820 1.5841
travel:income      0.0346 0.0472 1.3624
travel:urban1      0.1424 0.2569 1.8038
travel:urban2      0.1110 0.1788 1.6111
other:(Intercept)  0.1842 0.3852 2.0910
other:income       0.0487 0.0986 2.0263
other:urban1       0.1308 0.2600 1.9886
other:urban2       0.1952 0.4001 2.0503
```

Clustering changes the estimated covariance matrix, not the coefficient
estimates. The ratio column shows how the standard errors change when
within-cluster dependence is taken into account. Cluster-robust SEs need
not be larger for every coefficient. With only 20 clusters, asymptotic
Wald inference should be interpreted with caution. The post-estimation
examples below use the cluster-robust fit.

### Wald tests, contrasts and tables with other R packages

`coef()` returns the free coefficients in the order of `vcov()`.
`nobs()` counts retained rows, including those with zero weight, and
`weights()` returns their original weights. `confint()` uses the fit's
stored covariance for normal Wald intervals.

```r
coef(fit)
nobs(fit)
confint(fit.cluster, parm = "travel:income")
```

```
travel:(Intercept)      travel:income      travel:urban1      travel:urban2 
         1.1823573         -0.5393268          0.8712279          0.5369097 
 other:(Intercept)       other:income       other:urban1       other:urban2 
        -1.0619124          0.4674053         -0.5964650         -1.1347800 

[1] 100

                   2.5 %     97.5 %
travel:income -0.6317875 -0.4468661
```

With `lmtest` and `car` installed, use `df = Inf` for normal Wald tests
and `test = "Chisq"` for asymptotic contrasts. The examples below compare
the same weighted estimates under HC1 and CR1.
[coeftest documentation](https://cran.r-project.org/web/packages/lmtest/refman/lmtest.html#coeftest) ·
[linearHypothesis documentation](https://cran.r-project.org/web/packages/car/refman/car.html#linearHypothesis)

```r
models <- list(weighted = fit, clustered = fit.cluster)
wald <- lapply(models, lmtest::coeftest, df = Inf)
wald
```

```
$weighted

z test of coefficients:

                    Estimate Std. Error  z value  Pr(>|z|)    
travel:(Intercept)  1.182357   0.114860  10.2939 < 2.2e-16 ***
travel:income      -0.539327   0.034626 -15.5758 < 2.2e-16 ***
travel:urban1       0.871228   0.142408   6.1178 9.485e-10 ***
travel:urban2       0.536910   0.111006   4.8368 1.320e-06 ***
other:(Intercept)  -1.061912   0.184241  -5.7637 8.228e-09 ***
other:income        0.467405   0.048679   9.6018 < 2.2e-16 ***
other:urban1       -0.596465   0.130767  -4.5613 5.084e-06 ***
other:urban2       -1.134780   0.195152  -5.8148 6.069e-09 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


$clustered

z test of coefficients:

                    Estimate Std. Error  z value  Pr(>|z|)    
travel:(Intercept)  1.182357   0.181955   6.4981 8.136e-11 ***
travel:income      -0.539327   0.047175 -11.4325 < 2.2e-16 ***
travel:urban1       0.871228   0.256873   3.3917 0.0006947 ***
travel:urban2       0.536910   0.178843   3.0021 0.0026811 ** 
other:(Intercept)  -1.061912   0.385248  -2.7564 0.0058435 ** 
other:income        0.467405   0.098638   4.7386 2.152e-06 ***
other:urban1       -0.596465   0.260046  -2.2937 0.0218084 *  
other:urban2       -1.134780   0.400111  -2.8362 0.0045660 ** 
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

Test equality of the income coefficients in the two free equations.

```r
lapply(models, car::linearHypothesis, "travel:income = other:income", test = "Chisq")
```

```
$weighted

Linear hypothesis test:
travel:income - other:income = 0

Model 1: restricted model
Model 2: "(home*, travel, other) ~ (Intercept) + income + urban1 + urban2"

  Df  Chisq Pr(>Chisq)    
1                         
2  1 469.84  < 2.2e-16 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

$clustered

Linear hypothesis test:
travel:income - other:income = 0

Model 1: restricted model
Model 2: "(home*, travel, other) ~ (Intercept) + income + urban1 + urban2"

  Df  Chisq Pr(>Chisq)    
1                         
2  1 155.47  < 2.2e-16 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

Both tools accept a covariance supplied through `vcov.`. A singular
coefficient covariance still permits a contrast whose own covariance is
invertible, such as a single difference with positive variance.

```r
print(data.frame(
  Estimate = wald$weighted[, "Estimate"],
  `HC1 SE` = wald$weighted[, "Std. Error"],
  `CR1 SE` = wald$clustered[, "Std. Error"],
  check.names = FALSE
), digits = 3)
```

```
                   Estimate HC1 SE CR1 SE
travel:(Intercept)    1.182 0.1149 0.1820
travel:income        -0.539 0.0346 0.0472
travel:urban1         0.871 0.1424 0.2569
travel:urban2         0.537 0.1110 0.1788
other:(Intercept)    -1.062 0.1842 0.3852
other:income          0.467 0.0487 0.0986
other:urban1         -0.596 0.1308 0.2600
other:urban2         -1.135 0.1952 0.4001
```

## Why use fmlogit in R?

### 1. Integration with the R workflow

Estimation, prediction, summaries of effects, and plots can form part of the
same R analysis. Standard methods such as `coef()`, `vcov()`, `confint()`,
`fitted()`, and `predict()` provide access to the results.
Plots use base R graphics and can return their underlying data for further
analysis.

Use `at` to set the evaluation profiles and `by` to compute separate averages
for each group. Here we evaluate the marginal effect of income at two income
levels within each urbanisation group. Each group uses its own normalised
observation weights.

```r
income.profiles <- data.frame(income = c(2, 6), row.names = c("low", "high"))
mfx.by <- effects.fmlogit(fit.cluster, marg.type = "aveacr", varlist = "income",
                          at = income.profiles, by = x$urban, se = "CR1")
summary(mfx.by)
# vcov(mfx.by)  # Includes covariance between profiles and groups.
```

```
Marginal effects on expected shares are averaged within each group using the model weights. The supplied values are
set for every row.
Standard errors: delta method (CR1; 20 clusters)

              Term Outcome Estimate Std. Error z value Pr(>|z|)
  income @ low / 0    home   0.0209    0.01510    1.39    0.166
  income @ low / 0  travel  -0.1770    0.01190  -14.80  < 2e-16
  income @ low / 0   other   0.1560    0.01760    8.87  < 2e-16
 income @ high / 0    home  -0.0556    0.00891   -6.24 4.44e-10
 income @ high / 0  travel  -0.0172    0.00267   -6.47 1.01e-10
 income @ high / 0   other   0.0728    0.00999    7.29 3.07e-13
  income @ low / 2    home   0.0881    0.01170    7.53 5.27e-14
  income @ low / 2  travel  -0.1550    0.01240  -12.40  < 2e-16
  income @ low / 2   other   0.0665    0.01590    4.18 2.89e-05
 income @ high / 2    home  -0.0792    0.01860   -4.26 2.01e-05
 income @ high / 2  travel  -0.0561    0.00759   -7.39 1.48e-13
 income @ high / 2   other   0.1350    0.02270    5.95 2.67e-09
  income @ low / 1    home   0.0703    0.00837    8.40  < 2e-16
  income @ low / 1  travel  -0.1590    0.01330  -11.90  < 2e-16
  income @ low / 1   other   0.0889    0.01070    8.28  < 2e-16
 income @ high / 1    home  -0.0658    0.01170   -5.63 1.78e-08
 income @ high / 1  travel  -0.0573    0.01170   -4.90 9.74e-07
 income @ high / 1   other   0.1230    0.01370    8.99  < 2e-16
```

With `marginaleffects` (version 1.0.0 or later), use a counterfactual grid that
repeats the retained observations at each income level. The group labels
and observation weights travel with the rows.

```r
grid.data <- as.data.frame(fit.cluster$x[, -1L, drop = FALSE])
grid.data$urban <- x$urban[fit.cluster$row.no]
grid.data$obs.weight <- weights(fit.cluster)
income.grid <- marginaleffects::datagrid(
  newdata = grid.data, income = income.profiles$income, grid_type = "counterfactual"
)
withMarginaleffects(fit.cluster, marginaleffects::avg_slopes,
                    newdata = income.grid, variables = "income",
                    by = c("income", "urban"), wts = "obs.weight")
```

```
  Group income urban Estimate Std. Error      z Pr(>|z|)     S    2.5 %  97.5 %
 home        2     0   0.0209    0.01506   1.39    0.166   2.6 -0.00863  0.0504
 other       2     0   0.1561    0.01759   8.87   <0.001  60.2  0.12157  0.1905
 travel      2     0  -0.1769    0.01195 -14.81   <0.001 162.4 -0.20035 -0.1535
 home        2     1   0.0703    0.00837   8.40   <0.001  54.3  0.05392  0.0867
 other       2     1   0.0889    0.01074   8.28   <0.001  52.9  0.06788  0.1100
 travel      2     1  -0.1592    0.01335 -11.93   <0.001 106.6 -0.18541 -0.1331
 home        2     2   0.0881    0.01170   7.53   <0.001  44.1  0.06514  0.1110
 other       2     2   0.0665    0.01591   4.18   <0.001  15.1  0.03536  0.0977
 travel      2     2  -0.1546    0.01244 -12.43   <0.001 115.4 -0.17900 -0.1302
 home        6     0  -0.0556    0.00891  -6.24   <0.001  31.1 -0.07305 -0.0381
 other       6     0   0.0728    0.00999   7.29   <0.001  41.6  0.05325  0.0924
 travel      6     0  -0.0172    0.00267  -6.47   <0.001  33.2 -0.02247 -0.0120
 home        6     1  -0.0658    0.01169  -5.63   <0.001  25.7 -0.08874 -0.0429
 other       6     1   0.1231    0.01370   8.99   <0.001  61.8  0.09629  0.1500
 travel      6     1  -0.0573    0.01170  -4.90   <0.001  20.0 -0.08025 -0.0344
 home        6     2  -0.0792    0.01858  -4.26   <0.001  15.6 -0.11567 -0.0428
 other       6     2   0.1354    0.02275   5.95   <0.001  28.5  0.09078  0.1800
 travel      6     2  -0.0561    0.00759  -7.39   <0.001  42.6 -0.07100 -0.0412

Term: income
Type: response
Comparison: dY/dX
```

### 2. Post-estimation on the share scale

A coefficient table describes parameters for relative shares. Partial effects
express those parameters as changes in expected shares, which are often
easier to interpret. You can select the covariates of interest, distinguish
derivatives from discrete changes, evaluate effects at a chosen profile,
or average them over the observed sample.

Uncertainty in these effects can be assessed by simulating the coefficients
jointly. The resulting summaries give effect estimates, standard errors,
z statistics, and p-values. Plotting individual effects can also reveal
variation that a single average conceals.

### 3. Estimation flexibility

The covariate input can be a matrix or a data frame. Data-frame factors and
character variables are converted to design columns during fitting.
An intercept is added as the first design column, and supplied constant
columns are removed. Other redundant columns cause a rank-deficiency
error, so the design must still identify the model.

Optional non-negative observation weights enter estimation, its robust
covariance calculation, and the mean profiles and average effects used
after fitting. Optimisation is handled by `maxLik`, with several methods
available.

### 4. Aggregates with user-supplied values

Sometimes a change in allocation is useful to express as a weighted total.
For example, categories may have different costs, returns, or external
valuations. The `wtp()` function multiplies their share effects by values
you supply and adds the results. The interpretation and units depend on
those supplied values. Their standard errors retain covariance between
the outcome effects being combined.

## How does the estimator work?

### Step 1. Specify the joint conditional means

The logit mean function respects both the unit-interval bounds and the
requirement that shares add up to one. Estimating separate fractional-logit
equations for each category would not generally impose that common total.

The estimation objective sums each observed share multiplied by the log
of its fitted share, over categories and observations. Observation weights
multiply these contributions when supplied. This is a multinomial
**quasi-log-likelihood**: the observed shares enter where a categorical
multinomial logit model would use zero-or-one outcome indicators.

Consequently, fitting the model does not require the observed allocation
to be a single categorical choice. It also does not require shares to be
independent of one another. Their adding-up constraint already links them.

### Step 2. Maximise the quasi-log-likelihood

Pairwise fractional-logit fits against the baseline supply starting values;
zero coefficients are used if they give a better initial objective. The
estimator then optimises the full joint objective. With `J` outcomes and `K`
design columns including the intercept, there are `(J - 1) * K` free
coefficients.

The default optimiser is `"BHHH"`. Other supported `maxLik` methods,
such as `"BFGS"` or `"CG"`, can be selected through `method`.
Inspect `fit$convergence` and `fit$conv.code` when assessing the result.
Computing time depends on sample size, the number of coefficients, scaling,
and convergence; no general timing guarantee is possible.

`fit$timings` stores elapsed optimisation and bootstrap seconds at full
precision (without data preparation, starting values, and analytical covariance calculations).
These are wall-clock times, so parallel bootstrap timing
measures elapsed work rather than adding the CPU time of every worker.

### Step 3. Compute robust standard errors

The HC1 sandwich covariance uses observation-level scores and the weighted
Hessian for the full joint coefficient vector. This retains covariance between
coefficients for different outcomes, which matters for joint inference.

For observations grouped into independent clusters, supply one identifier
per original observation through `cluster`. In the simulated example, each 5
successive observations belong to one sampling unit. The `fit.cluster` object
above was fitted using these identifiers:

```r
head(cluster, 20)  # 1 1 1 1 1 2 2 2 2 2 3 3 3 3 3 4 4 4 4 4
fit.cluster$n.clusters  # 20
```

The weighted joint scores are summed within each cluster before their
outer products are taken. With $H$ denoting the weighted negative Hessian
and $B$ the sum of score outer products, the covariance is $cH^{-1}BH^{-1}$.
HC1 uses observation scores; CR1 uses cluster score sums. Their finite-sample
multipliers are

$$
c_{HC1}=\frac{N}{N-d}, \qquad
c_{CR1}=\frac{G}{G-1}\frac{N-1}{N-d}.
$$

At least two clusters must contain positive-weight observations.
`fit.cluster$cluster` records the retained identifiers, and
`fit.cluster$n.clusters` gives their cluster count. With one observation per
cluster, CR1 reduces to HC1. Wald tables use normal z tests.

Here $N$ counts retained observations with positive weights, $G$ counts
clusters containing them, and $d=K(J-1)$ counts all free coefficients,
including each estimated intercept and excluding the fixed baseline.
[Cameron and Miller (2015)](https://doi.org/10.3368/jhr.50.2.317),
equation (12), give the CR1 factor for OLS. Their $K$ is the total number
of estimated parameters (p. 351); it is called $d$ here because the package
uses $K$ for design columns. We apply the same factor to the joint
quasi-likelihood sandwich. The corrections require $N>d$ and do not make
inference exact with few clusters.

The Hessian uses each observation's weight once, while the score outer
products use its square. Multiplying every weight by the same positive
constant leaves the estimates and either covariance unchanged. These are
relative observation weights, rather than counts of replicated records.
The optimiser uses weights scaled to mean one, so their absolute units
do not alter its step sizes. Stored weights and the reported
quasi-log-likelihood retain the input scale.

Mullahy explains why ordinary multinomial-logit inverse-Hessian standard
errors are generally unsuitable for fractional shares. Shares can be less
variable than categorical outcomes with the same conditional means, so
robust standard errors need not be larger than conventional ones.

Use `vcov(fit)` to obtain the full joint covariance matrix. The sandwich
calculation allows the conditional variance to differ from the nominal
multinomial variance, while the conditional-mean specification remains
an important assumption.

## How do the post-estimation commands work?

### Reading coefficients

For a covariate entering linearly, its coefficient for a non-baseline
category describes the change per unit in the log ratio of that category’s
expected share to the baseline category’s expected share. The intercept
gives this log ratio when the other design columns are zero. These
coefficients do not directly give percentage-point changes in shares.

In particular, a positive coefficient does not guarantee a positive
marginal effect on that category’s expected share. Other categories also
respond to the covariate and enter the common denominator. Coefficient
tests are useful for hypotheses about these relative-share parameters;
hypotheses about share changes require inference for the corresponding
partial effects.

Changing the reference category changes the coefficient representation,
while fitted shares and their partial effects are invariant to that
normalisation.

### Marginal and discrete effects

For a continuous design variable, the marginal effect is the local slope
of the fitted share:

$$
\frac{\partial p_{ij}}{\partial x_{ik}}
= p_{ij}\left(\beta_{jk} - \sum_{h=1}^{J} p_{ih}\beta_{hk}\right).
$$

The formula shows why the effect depends on the whole model and the
covariate profile, rather than on one coefficient alone. An effect of
`0.02` means a local increase of two percentage points per unit of the
covariate. It is a slope; a large finite change may have a different
average slope.

A **discrete effect** compares fitted shares at two covariate values. The
package changes the selected design column from its minimum to its
maximum among observations with positive weight, while holding other
columns fixed. For a zero-or-one variable with both values represented
at positive weight, this is the change from zero to one.

For either kind of effect, the changes across all outcome categories sum
to zero. A gain in one share must be offset by losses elsewhere in the
allocation.

### Effects at the mean and average effects

Two summaries answer different questions:

| Option | Calculation | Interpretation |
| --- | --- | --- |
| `marg.type = "atmean"` | Use the weighted mean design profile, replacing the selected column by its endpoints for a discrete effect. | The effect at one reference profile. |
| `marg.type = "aveacr"` | Evaluate effects for each retained observation, then average using the fitted model's observation weights. | The average effect for the distribution represented by those weights. |

With normalised weights $\alpha_i = w_i / \sum_h w_h$, average effects
are $\sum_i \alpha_i m_{ijk}$, where $m_{ijk}$ is an individual effect.
The default reference profile is $\bar x_w = \sum_i \alpha_i x_i$.
Equal weights give the usual arithmetic means. Zero-weight observations
do not contribute to these summaries or determine automatic endpoints.
This weighted averaging follows Mullahy's Appendix 1; whether the result
represents a population depends on the meaning and validity of the weights.

The default is `"atmean"`. In a nonlinear model, the effect at the mean
generally differs from the mean of the effects. A mean profile can also
contain fractional values of binary variables and need not describe an
actual observation. Wulff discusses why both summaries can be informative
and why either can hide important variation.

Printing marginal effects, or their summary, shows a compact table with one
row for each covariate and outcome. A sentence above the table describes how
the effects were evaluated. The SE method is stated separately, including
the coefficient covariance, simulation draws or bootstrap refits, and cluster
count where applicable. Effects at a profile show its covariate values;
discrete changes show their endpoints.

For example, calculate average marginal effects of the income index and
average discrete changes in the urban factor (from 0 to 2 and from 1 to 2).
First, calculate the continuous marginal effects with cluster-robust inference:

```r
# Use 1000 Krinsky-Robb draws in practice. Fewer draws save time in package preparation.
ame <- effects.fmlogit(
  fit.cluster, effect = "marginal", marg.type = "aveacr",
  varlist = "income", se = "KR1", R = 50, seed = 123
)
summary(ame)
```

```
Marginal effects on expected shares are averaged over 100 observations using the
model weights.
Standard errors: Krinsky-Robb KR1 (50 draws; CR1 coefficient covariance; 20 clusters)

   Term Outcome Estimate Std. Error z value Pr(>|z|)
 income    home  0.00505    0.00729   0.693    0.488
 income  travel -0.11100    0.00350 -31.700   <2e-16
 income   other  0.10600    0.00717  14.800   <2e-16
Optimisation took 0.29 seconds, Krinsky-Robb simulation with 50 draws took 0.58 seconds
```

The returned summary keeps the unrounded long table in `$table`, with
`Term` and `Outcome` identifying each row. `$tables` retains the numeric
results by covariate, while `$at` and `$contrasts` retain the reference
profile and change endpoints where relevant.

For the three-level factor, predict shares for every observation at each
urbanisation level, keeping its income fixed. Change both dummy indicators
together so that each counterfactual profile represents a valid category,
then take the weighted average of the differences in predicted shares.

```r
p.urban <- lapply(0:2, function(k) predict(fit.cluster, newdata = data.frame(
  income = x$income, urban1 = as.integer(k == 1), urban2 = as.integer(k == 2))))
avg <- function(z) colSums(z*weights)/sum(weights)
urban_change <- cbind(`0 to 2` = avg(p.urban[[3]] - p.urban[[1]]),
                     `1 to 2` = avg(p.urban[[3]] - p.urban[[2]]))
round(urban_change, 4)
```

```
        0 to 2  1 to 2
home    0.0569  0.0791
travel  0.1491 -0.0239
other  -0.2060 -0.0552
```

These are weighted average discrete effects across the same observations,
not differences between the observed means of the urban groups. They are
point estimates only: standard errors for these joint factor contrasts
require the joint covariance. With the matrix fit used here,
`effects.fmlogit()` changes one design column at a time. A formula fit
can change the original factor directly and calculate its standard error.
For example, the following valid single-column change compares levels 0
and 2 at income 4, with `urban1` fixed at zero:

```r
# Use 1000 Krinsky-Robb draws in practice. Fewer draws save time in package preparation.
summary(effects.fmlogit(fit.cluster, effect = "discrete", varlist = "urban2",
                        at = c(4, 0, 0), se = "KR1", R = 50))
```

```
Changes in expected shares from each covariate's minimum to its maximum are
evaluated at the supplied covariate profile.
Reference profile: income = 4, urban1 = 0, urban2 = 0
Standard errors: Krinsky-Robb KR1 (50 draws; CR1 coefficient covariance; 20 clusters)

   Term Outcome Contrast Estimate Std. Error z value Pr(>|z|)
 urban2    home   0 -> 1    0.146     0.0659    2.22 0.026417
 urban2  travel   0 -> 1    0.168     0.0328    5.14 2.77e-07
 urban2   other   0 -> 1   -0.315     0.0856   -3.68 0.000235
Optimisation took 0.29 seconds, Krinsky-Robb simulation with 50 draws took 0.04 seconds
```

With `marg.type = "atmean"`, `at` supplies a custom reference profile:

```r
at <- colSums(fit.cluster$x[, -1, drop = FALSE]*fit.cluster$weights)/sum(fit.cluster$weights)
at["income"] <- 4
at[c("urban1", "urban2")] <- c(0, 0)
effects.fmlogit(fit.cluster, varlist = "income", at = at)$effects
```

```
            income
home   -0.06447080
travel -0.08051844
other   0.14498924
```

The values in `at` must follow the order of the non-intercept columns of
`fit.cluster$x`. An explicit profile is used as supplied; it is not averaged
again. For multi-level factors or interactions, a change in one design
column may not represent a valid change in the original variable. Use
valid covariate profiles and update all related design columns when
constructing such comparisons. When differentiating a raw variable that
also enters through powers or interactions, account for those terms.

### Predictions

Predictions describe expected share levels; marginal effects describe
their slopes. Looking at both helps avoid confusing a large share with a
large effect, or a declining positive slope with a declining share.

```r
newdata <- data.frame(income = c(2, 6), urban1 = c(0, 0), urban2 = c(0, 1))
predict(fit.cluster, newdata = newdata)
```

```
       home     travel     other
1 0.3344576 0.37100435 0.2945381
2 0.3272560 0.07181181 0.6009322
```

```r
head(residuals(fit.cluster))
```

```
         home      travel      other
1  0.23687345 -0.07742273 -0.1594507
2  0.11652059  0.08418575 -0.2007063
3  0.07687345  0.08257727 -0.1594507
4  0.18284130  0.04613585 -0.2289771
5  0.11498242  0.09140680 -0.2063892
6 -0.14104977 -0.01543880  0.1564886
```

For the matrix fit above, supply the numeric design columns in model order,
excluding the intercept. The two indicators represent urbanisation levels 0
and 2.

With a formula fit, supply the original covariates. For an observation at
urbanisation level 1, moving income from 2 to 6 changes both income and its
interaction with that level. Predictions and discrete effects rebuild both
columns from the formula, using the same fitted coefficients.

```r
fit.interaction <- fmlogit(cbind(home, travel, other) ~ income*urban,
                          data = d, weights = weights, cluster = cluster, method = "NR")
profiles <- data.frame(income = c(2, 6), urban = "1")
predict(fit.interaction, newdata = profiles)
effects.fmlogit(fit.interaction, effect = "discrete", varlist = "income",
                at = data.frame(urban = "1"), endpoints = list(income = c(2, 6)),
                se = "CR1")
```

### Plotting

Following Wulff’s emphasis on graphical interpretation, inspect how
effects vary across observations or meaningful covariate values. The
margins plot uses the observation-level matrices saved by
`marg.type = "aveacr"`:

```r
png("man/figures/average-marginal-effects.png", 600, 450, type = "cairo")
plot(ame, x.data = fit.cluster$x, against.x = "income", group = x$urban)
dev.off()

plot.data <- plot(ame, x.data = fit.cluster$x, against.x = "income", plot.show = FALSE)
head(plot.data$effects)
```

![Marginal effects of income](man/figures/average-marginal-effects.png)

```
  income:home income:travel income:other
1  0.04006551   -0.18167632    0.1416108
2  0.03963881   -0.18164210    0.1420033
3  0.04006551   -0.18167632    0.1416108
4 -0.01149971   -0.15704315    0.1685429
5  0.03769819   -0.18144005    0.1437419
6 -0.08154867   -0.04491695    0.1264656
```

Both plot methods return axis values, an effect matrix, an optional SE
matrix, and grouping information. Observation-level margins plots have
no individual SEs: the SEs in `ame` describe its average effects. Lines
through effects at chosen profiles and plots of individual effects also
answer different questions; choose the display to match the question.
Automatic profile curves use the weighted means for the other covariates
and a grid spanning the positive-weight observations. Fitted shares,
residuals, individual effects, and plotted points remain observation-level
values; the package does not multiply them by their observation weights.

### Standard errors for partial effects

With `se = TRUE`, `effects.fmlogit()` inherits the fitted model's inference
method. The HC1 or CR1 covariance is propagated through the exact effect
Jacobian by the analytical delta method. To examine observation-level
inference for a clustered fit, select HC1 explicitly:

```r
ame.delta <- effects.fmlogit(fit.cluster, marg.type = "aveacr",
                            varlist = "income", se = TRUE)
summary(ame.delta, se = "HC1")
```

```
Marginal effects on expected shares are averaged over 100 observations using the
model weights.
Standard errors: delta method (HC1)

   Term Outcome Estimate Std. Error z value Pr(>|z|)
 income    home  0.00505    0.00406    1.24    0.214
 income  travel -0.11100    0.00280  -39.70   <2e-16
 income   other  0.10600    0.00325   32.50   <2e-16
Optimisation took 0.29 seconds
```

```r
summary(fit, se = "CR1", cluster = cluster)
```

```
Call:
(home*, travel, other) ~ (Intercept) + income + urban1 + urban2

Baseline: home (coefficients fixed at zero)
Standard errors: CR1 (20 clusters)

Coefficients:
                   Estimate Std. Error z value Pr(>|z|)
travel:(Intercept)   1.1824     0.1820    6.50  8.1e-11 ***
travel:income       -0.5393     0.0472  -11.43  < 2e-16 ***
travel:urban1        0.8712     0.2569    3.39  0.00069 ***
travel:urban2        0.5369     0.1788    3.00  0.00268 **
other:(Intercept)   -1.0619     0.3852   -2.76  0.00584 **
other:income         0.4674     0.0986    4.74  2.2e-06 ***
other:urban1        -0.5965     0.2600   -2.29  0.02181 *
other:urban2        -1.1348     0.4001   -2.84  0.00457 **
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

<truncated>
```

Fitted-model summaries accept `se = "HC1"`, `"CR1"` or `"boot"`;
partial-effect summaries also accept `"KR1"`. The unadjusted options
`"HC0"`, `"CR0"` and `"KR0"` omit the finite-sample multipliers.
Overrides return a new summary without changing the input object.
Replacement cluster identifiers can follow either the original or retained rows.

To save a single bootstrap for coefficient and effect inference, use
`boot = TRUE` in the initial fit. `summary(fit.boot)` uses those saved refits
by default. Use `se = "boot"` in `fmlogit()` to select bootstrap inference for
the fitted object and its covariance as well.

```r
# Use 1000 bootstrap replications in practice. Fewer refits save time in package preparation.
fit.boot <- fmlogit(y, x, weights = weights, cluster = cluster, method = "NR",
                   boot = TRUE, R = 10, seed = 123)
summary(fit.boot)
```

```
Call:
(home*, travel, other) ~ (Intercept) + income + urban1 + urban2

Baseline: home (coefficients fixed at zero)
Standard errors: bootstrap (10 successful refits; 20 clusters)

Coefficients:
               Term Estimate Boot Mean Boot SE z value  Pr(>|z|)   2.5 %  97.5 %
 travel:(Intercept)   1.1820    1.2220 0.17900   6.606 3.954e-11  1.0590  1.5750
      travel:income  -0.5393   -0.5575 0.07529  -7.162 7.931e-13 -0.6946 -0.4622
      travel:urban1   0.8709    0.8120 0.21000   4.147 3.365e-05  0.4362  1.0810
      travel:urban2   0.5368    0.6459 0.30200   1.778 0.0754262  0.3444  1.2500
  other:(Intercept)  -1.0620   -0.8450 0.29000  -3.663 0.0002494 -1.1690 -0.2934
       other:income   0.4676    0.4387 0.07139   6.549 5.783e-11  0.3173  0.5395
       other:urban1  -0.5972   -0.6392 0.13090  -4.561 5.090e-06 -0.8341 -0.4329
       other:urban2  -1.1350   -1.2900 0.44570  -2.547 0.0108585 -1.9220 -0.5619

Optimisation took 0.09 seconds, bootstrapping 10 replications took 0.75 seconds

<truncated>
```

```r
ame.boot <- effects.fmlogit(fit.boot, marg.type = "aveacr",
                           varlist = "income", se = "boot")
summary(ame.boot)
```

```
Marginal effects on expected shares are averaged over 100 observations using the
model weights.
Standard errors: bootstrap (10 successful refits; 20 clusters)

   Term Outcome  Estimate Boot Mean  Boot SE  z value Pr(>|z|)     2.5 %   97.5 %
 income    home  0.005038  0.005337 0.005452   0.9241   0.3554 -0.001585  0.01393
 income  travel -0.110900 -0.109800 0.005193 -21.3600   <2e-16 -0.120300 -0.10480
 income   other  0.105900  0.104500 0.005504  19.2300   <2e-16  0.096470  0.11370
Optimisation took 0.09 seconds, bootstrapping 10 replications took 0.77 seconds
```

The pairs bootstrap draws complete observations with replacement: all
outcome shares, covariate values and the original weight travel together.
Each row is equally likely to be drawn. With cluster identifiers, we draw
whole clusters with equal probability and retain every row within each
sampled cluster. We refit the coefficients on each resample, using the
sampled rows and their weights. The weights do not determine the
probability of drawing a row or cluster.

For average partial effects (`marg.type = "aveacr"`), we then return to the
original retained observations. Each coefficient refit is used to calculate
effects at those original covariate values, and we average them using the
original normalised weights. We do not average over the resampled rows.
For `"atmean"`, every refit is evaluated at the same original mean profile
or explicit `at` profile. The profiles and discrete-change endpoints are
not recomputed from each resample.

[Mullahy (2015)](https://doi.org/10.1515/jem-2012-0006) distinguishes three
approaches to bootstrap inference for average partial effects in Appendix 1,
pp. 95--96. All three resample observations and refit the coefficients; they
differ in how each refit's effects are averaged:

| Approach | Covariate values used for averaging | Averaging weights |
|:---|:---|:---|
| (a) | Resampled rows | Equal |
| (b) | Original rows | Equal |
| (c) | Original rows | Original weights |

The package follows the evaluation convention of **(b)** with equal
weights and **(c)** with unequal weights. Mullahy's Tables 4 and 7 use
**(c)**. In this package, supplied weights also enter coefficient
estimation and bootstrap refitting; his application describes survey
weights for APE averaging. Thus the fixed evaluation convention agrees,
while the use of weights in estimation is a separate modelling choice.
Approach **(a)** also allows the empirical covariate distribution to vary;
that additional source of uncertainty is not included here.

Coefficient SEs use the sample covariance of successful refits; effect SEs
use the sample covariance of their effects on the original evaluation data.
Failed or non-convergent refits are omitted with a warning; at least two must succeed.
`fit.boot$bootstrap` saves successful `estimates`, a logical `success`
vector for all attempts, the resampling `units`, and the native `boot`
object in `result`. Its final `result$t` column records convergence codes;
`boot::boot.array(fit.boot$bootstrap$result, indices = TRUE)` recovers sampled unit indices.
Effects reuse all successful saved coefficients regardless of their `R`
argument, so repeated summaries need no new optimisation.

Bootstrap summary tables give the original estimate, the bootstrap mean,
bootstrap SE, z statistic and p-value, followed by Efron percentile
confidence limits. At the default `level = 0.95`, these are the 2.5th and
97.5th percentiles of the successful bootstrap estimates. Change `level`
in `summary()` to request another confidence level. The bootstrap mean is
shown separately from the original point estimate. Means, SEs and quantiles
give equal weight to successful replications; the estimation and averaging
weights have already entered each replicate's calculation. Bootstrap
tables default to four significant digits and show significance stars only
when requested. The numeric results retain full precision.

The expanded numeric results are in `summary(fit.boot)$coefficients`
for coefficients and `summary(ame.boot)$table` for margins. For a valued
aggregate, pass bootstrap margins to `wtp()` and extract
`summary(result)$table`.
The `$tables` field and `"tables"` attribute retain the original numeric
estimates, SEs and Wald tests.

`fit.boot$bootstrap$elapsed` retains the time spent generating and fitting
the bootstrap samples. Reusing these refits preserves their original time.
Bootstrap margins save their effect draws in `$bootstrap.estimates` and
add the time spent evaluating those draws to the bootstrap timing. Changes
to the summary's confidence level or printing precision reuse the saved
draws without resampling.

The bootstrap accepts `parallel = "no"`, `"multicore"`, or `"snow"`, plus
`ncpus` and an optional `cl` for snow workers, as in `boot::boot()`. For
example, use two processes and display percentage progress as follows:

```r
# Use 1000 bootstrap replications in practice. Fewer refits save time in package preparation.
fit.boot2 <- fmlogit(y, x, weights = weights, cluster = cluster, method = "NR",
                    boot = TRUE, R = 10, seed = 123,
                    parallel = "snow", ncpus = 2, progress = TRUE)
```

Snow workers also work on Windows; multicore operation is unavailable there.
These controls also apply when effects or summaries first request a bootstrap.
Progress defaults to `interactive()`; use `progress = TRUE` in scripts or
`progress = FALSE` to suppress the bars. Refitting percentages count attempted
replications, including failures. Parallel bars advance after batches complete
in the main process. Saved refits are reused without new optimisation;
calculating bootstrap effects from them can display a separate evaluation bar.
Supplying only `progress` leaves the summary's default inference in place.

The first partial-effect examples select the simulation-based **Krinsky–Robb
method** explicitly with `se = "KR1"`. It draws the entire non-baseline
coefficient vector from an estimated joint normal distribution with the HC1
or CR1 covariance, then recomputes the requested effects for each draw using
the same fixed observation weights.
The ordinary sample standard deviation across these equally likely draws
is the SE. Observation weights apply within each effect calculation;
they are not weights for the simulation draws.

Krinsky--Robb simulation is timed separately, including the coefficient
draws, effect evaluations and sample covariance. The effects object's
`$timings` retains the fitted model's optimisation and bootstrap times and
adds its simulation time. Summaries report these on one line to two
decimal places. A `wtp` result inherits these times from its input margins.

The fitted model supplies the HC or CR family, unless explicit cluster
identifiers request CR. For a fit using bootstrap inference, cluster
identifiers select CR1 and their absence selects HC1. KR1 uses the
corresponding analytical covariance. The examples above use CR1.
All valid positive semi-definite matrices use their principal symmetric
square root, avoiding arbitrary eigenvector signs or bases. Using the
same construction throughout also avoids switching methods near
singularity. Small numerical differences between platforms may remain.

All three methods preserve covariance across outcomes and covariates.
`ame$cov.list` stores a `J`-by-`J` covariance matrix of the outcome effects
for each selected covariate, and
`ame$weights` retains the observation weights used for averaging.

These effect SEs describe coefficient uncertainty while holding the
evaluation covariates and averaging weights, or the chosen reference
profile, fixed. They do not describe the spread of individual effects across the sample. They
use normal Wald tests. For bootstrap or Krinsky--Robb simulation, set a seed
for reproducibility and increase `R` if Monte Carlo variation is appreciable.
The default is `seed = 1`, so these simulations are
reproducible without changing the caller's random-number generator state.
Use `seed = NULL` to control the simulation externally with `set.seed()`.

The reported z statistics divide each effect estimate by its selected
SE; p-values use the standard normal distribution. Approximate 95% Wald
intervals can be formed as the estimate plus or minus 1.96 SEs. Bootstrap
summaries also report percentile intervals from the saved draws. Their z
statistics and p-values remain normal Wald tests based on the original
estimate and bootstrap SE; they are not calculated from bootstrap tail
counts. Wulff uses the delta method in his examples. Mullahy's Tables 4
and 7 report Hansen C2 bootstrap confidence intervals, which use a
different construction from the percentile intervals reported here.

### Weighted aggregates of effects

Interpret `wtp()` as an aggregate of share changes valued by the user. For
example, assign external values of 0, 10, and 5 to the three categories
and combine the average marginal effects of income:

```r
values <- c(home = 0, travel = 10, other = 5)
valued_change <- wtp(ame, wtp.vec = values, indv.obs = TRUE)
valued_change$wtp
```

```
         Estimate Std. Error   z value    Pr(>|z|)
income -0.5798445 0.04452303 -13.02347 8.99816e-39
```

```r
summary(valued_change)
```

```
Marginal effects on the valued aggregate are averaged over 100 observations
using the model weights.
Outcome values: home = 0, travel = 10, other = 5
Standard errors: Krinsky-Robb KR1 (50 draws; CR1 coefficient covariance; 20 clusters)

   Term Estimate Std. Error z value Pr(>|z|)
 income    -0.58     0.0445     -13   <2e-16
Optimisation took 0.29 seconds, Krinsky-Robb simulation with 50 draws took 0.58 seconds
```

```r
png("man/figures/weighted-aggregate.png", 400, 300, type = "cairo")
curve <- plot(
  fit.cluster, wtp.vec = values, varlist = "income", against = "income",
  effect = "marginal", t = 40, se = TRUE
)
dev.off()
```

![Combined marginal effects of income](man/figures/weighted-aggregate.png)

Printing `valued_change`, or its summary, uses the same compact style as
marginal effects, with one row per covariate. The explanation identifies an
effect on the valued aggregate, and the display shows the supplied outcome
values, evaluation profile or discrete contrast where relevant, and the SE
method. The original numeric results are in `$wtp`, and the unrounded
summary table is in `summary(valued_change)$table`.

Values are used in outcome-column order. The aggregate estimates describe
changes measured on the supplied value scale, and `wtp.obs` contains the
observation-level changes when requested from average effects.
Observation weights have already entered the average effects; the supplied
category values are a separate aggregation across outcomes. The aggregate
plot shows how the marginal effect of income varies over its observed range,
with the other design columns held at their weighted means. Its bars extend
one standard error in each direction. With a factor, its weighted mean
indicators describe a synthetic reference profile rather than an actual
category.

When effect SEs are available, `wtp()` uses the joint outcome covariance
from the selected inference method: for values $v$ and effect covariance
$C_k$, the aggregate variance is $v'C_kv$. Optional plot bars use the same
calculation. This retains the covariance required by the adding-up
constraint. If all categories have the same value, reallocating shares
changes neither the total value nor its estimated uncertainty, apart
from numerical rounding.

## Additional utilities

For an independent simulation with automatically generated coefficients and
covariates, `simulatedShares()` produces both Dirichlet and multinomial
shares with the same conditional means. Here `K` includes the intercept.

```r
sim <- simulatedShares(N = 100, J = 3, K = 3)
summary(fmlogit(sim$y.dirichlet, sim$x))
summary(fmlogit(sim$y.multinom, sim$x))
```

Starting values are computed automatically by `fmlogit()`. If you want to
inspect the pairwise fractional-logit starting values separately or supply
your own via `beta0`, use `initEst()` with a design matrix including the
intercept:

```r
beta0 <- initEst(y, model.matrix(~ income + urban, x), weights = weights)
beta0
```

```
travel:(Intercept)      travel:income      travel:urban1      travel:urban2
         1.1263563         -0.5218126          0.8755059          0.5481588
 other:(Intercept)       other:income       other:urban1       other:urban2
        -1.0297095          0.4611341         -0.6481316         -1.1237663
```

## Practical concerns

**Prepare a meaningful share system.** Supply all mutually exclusive and
exhaustive categories on a zero-to-one scale, with each row summing to one.
Convert percentages before fitting. Shares based on a total of zero are
undefined; decisions about excluding those observations affect the
population to which results apply. Ye and Pendyala’s time-use application
and Mullahy’s portfolio example illustrate why defining the total and the
categories matters.
All row-total discrepancies are re-normalised to one;
discrepancies above `1e-6` produce a warning.
Invalid share values are rejected. `initEst()` follows the same rule.

**Check the estimation sample and design.** Rows with missing responses
or covariates, and missing identifiers when `cluster` is supplied, are
removed together. Weights and cluster identifiers follow the same rows.
`fit$row.no` records the retained original positions.
Consider rescaling covariates when their numerical scales differ greatly,
and investigate redundant columns or poorly identified outcomes when
optimisation or covariance estimation fails.

**Use weights consistently.** The optional `weights` argument
supplies relative observation weights that are retained after fitting and
inherited by average effects, default mean profiles, and profile plots.
Multiplying all weights by a common positive constant changes none of
these summaries. Appropriate survey weights can make the represented
distribution differ from the unweighted sample; arbitrary weights do not by
themselves establish a population interpretation.

**Assess the mean specification and the sampling assumptions.** Robust
SEs do not repair a poorly specified conditional mean. Logit imposes a
particular relationship between relative shares and the covariates, and
sample averages can conceal heterogeneous effects. Examine predictions
and effects over meaningful profiles, avoiding combinations with little
support in the data. Conditional associations acquire a causal
interpretation only with an appropriate research design and assumptions.

**Match the model to the question.** A model for expected allocation does
not describe the entire distribution of allocations or separately model
the decision to participate in an activity. Ramalho, Ramalho, and
Murteira discuss cases where a separate participation and allocation
model can be useful. Standard beta and Dirichlet models offer other
approaches, usually with stronger distributional assumptions and, in
their basic forms, restrictions on boundary observations. Those models,
two-part specifications, and the tests of model specification discussed
in the cited papers are not implemented here.

**Use appropriate inference for dependent observations.** The default
sandwich estimator treats observations as independent. Use `cluster`
when dependence may occur within groups, such as repeated observations
on the same unit; the groups must be independent of one another.
Observation weights alone do not specify this grouping. The cluster
option does not account for survey strata or finite-population corrections.
Population-average effects may also require accounting for uncertainty in
the covariate distribution; the calculations here hold the evaluation data fixed.
Ordinary likelihood-ratio procedures for fully specified probability
models should not be applied automatically to the quasi-likelihood.

**Update older scripts explicitly.** Use lowercase `x`; the former `X`
argument is accepted as a deprecated alias and issues a warning. Supplying
both is an error. See [NEWS.md](NEWS.md) for other changes to arguments and
stored results.

## References

- **Cameron, A. C., and Miller, D. L. (2015).**
  [A practitioner's guide to cluster-robust inference](https://doi.org/10.3368/jhr.50.2.317).
  *Journal of Human Resources*, 50(2), 317--372.

- **Mullahy, J. (2015).** [Multivariate fractional regression estimation of
  econometric share models](https://doi.org/10.1515/jem-2012-0006).
  *Journal of Econometric Methods*, 4(1), 71–100.
  The main reference for the multivariate mean specification, robust
  inference, and share-scale partial effects.

- **Wulff, J. N. (2014).**
  [Interpreting results from the multinomial logit model: Demonstrated by
  foreign market entry](https://doi.org/10.1177/1094428114560024).
  *Organizational Research Methods*, 18(2), 300–325.
  Guidance on coefficients, marginal effects, predicted outcomes, and plots.

- **Papke, L. E., and Wooldridge, J. M. (1996).** [Econometric methods for
  fractional response variables with an application to 401(k) plan
  participation rates.](https://doi.org/10.1002/(SICI)1099-1255(199611)11:6%3C619::AID-JAE418%3E3.0.CO;2-1)
  *Journal of Applied Econometrics*, 11(6), 619–632.
  The foundational univariate fractional-response approach.

- **Ramalho, E. A., Ramalho, J. J. S., and Murteira, J. M. R. (2011).**
  [Alternative estimating and testing empirical strategies for fractional
  regression models](https://doi.org/10.1111/j.1467-6419.2009.00602.x).
  *Journal of Economic Surveys*, 25(1), 19–68.
  An overview of univariate fractional-regression specifications and tests.

- **Ye, X., and Pendyala, R. M. (2005).** A model of daily time use allocation
  using fractional logit methodology. In H. S. Mahmassani (Ed.),
  *[Transportation and Traffic Theory: Flow, Dynamics and Human
  Interaction](https://shop.elsevier.com/books/transportation-and-traffic-theory/mahmassani/978-0-08-044680-6)*,
  pp. 507--524. Elsevier.
  An application to daily time allocation.
  
- **MacKinnon, J. G., Nielsen M. Ø., and Webb, M. D. (2023).** [Cluster-robust inference:
  A guide to empirical practice](https://doi.org/10.1016/j.jeconom.2022.04.001).
  *Journal of Econometrics*, 232(2), 272--299.
  An explanation of standard-error computation in clustered settings.

The original R implementation was developed by James Xinde Ji. Current
development and maintenance are by Andreï V. Kostyrka; see `DESCRIPTION`
for package authorship details.
