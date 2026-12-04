# fmlogit 4.dev roadmap (2027-XX-XX)

- Compare functionality with Stata's [fmlogit](https://maartenbuis.nl/software/fmlogit.html), add missing features
- Test and improve the plotting codes; implement plotting methods for objects
- This about parallelilising estimation for large data sets (when convergence is slow)
- Think about borrowing more `maxLik` capabilities to streamline diagnostics and reporting
- DEV: apply 15 tips from [this page](https://kostyrka.lu/en/blog/ai-prompts-chatgpt-claude-for-r-package-development-and-maintenance)
- DEV: with each minor release, try choosing different sample sizes (40, 50, 60, 70), optimiser (BFGS, BHHH, NR),
  and seed (between 1 and 10), keeping J=3 outcomes, K=4 regressors, R=8 bootstrap replications and R=50 KR replications.
  Consider this a hyper-parameter grid, and 
  the goal is to choose the fastest simulation among these and only these parameters. For each combination of these,
  run the computationally expensive estimation 3 times; compute the average timing that is saved inside the object.
  Pick the most economical combination of sample size, optimiser, and seed for unit tests.

# fmlogit 4.0.0

* Feature: added standard coefficient, sample, weight and confidence interval extractors, plus score and bread methods for sandwich inference.
* Feature: added HC1 and CR1 finite-sample covariance corrections (now the defaults)
* Feature: added KR1 for Krinsky--Robb inference using the selected HC1 or CR1 coefficient covariance
* Feature: added optional percentage progress bars for bootstrap refits and effect evaluations
* Feature: packaged `citybudget` data and added an example reproducing the published Stata numerical reference
* Feature: added analytical delta-method standard errors for partial effects using the exact Jacobian
* Feature: added row and whole-cluster pairs bootstraps, with saved refits shared by coefficient and partial-effect inference
* Feature: added `boot = TRUE` to save bootstrap refits in any case; `se = "boot"` saves and selects bootstrap inference
* Feature: added inference-method overrides to coefficient and partial-effect summaries, including replacement cluster IDs
* Feature: added native `boot` parallel controls (`parallel`, `ncpus`, and `cl`)
* Feature: summaries report elapsed optimisation, bootstrap and simulation times in seconds to two decimal places
* Feature: bootstrap summaries report bootstrap means, SEs and Efron percentile confidence intervals, with a choice of confidence level
* Improvement: sped up many evaluations by 70% through vectorising softmax, reusing probabilities, and evaluate all KR draws together 
* Fix: reject duplicate design names immediately after factor expansion as a safety check
* Breaking: estimation now uses Newton–Raphson (`method = "NR"`) by default.
* Breaking: partial effects always include uncertainty. By default they use saved bootstrap refits when available and
  otherwise inherit the fitted inference method. Printing shows point estimates and the summary shows inference.
* Misc: bootstrap seeds now preserve the caller's RNG state

# fmlogit 3.0.0

Major rewrite of the package; development and maintenance taken over by Andreï V. Kostyrka.

* Feature: added observation weights throughout estimation and post-estimation
* Feature: added analytical one-way cluster-robust standard errors (CR0), replacing the cluster bootstrap
* Feature: added `vcov()` for extracting the full joint coefficient covariance matrix
* Feature: added weighted average partial effects and weighted reference profiles
* Feature: plotting methods can return the underlying data without producing plots
* Fix: corrected the sandwich covariance calculation to account for covariance between coefficients across outcomes
* Fix: corrected the propagation of observation weights through estimation, inference, partial effects, and plotting
* Fix: corrected Krinsky--Robb simulations to draw coefficients jointly
* Fix: corrected standard errors of willingness-to-pay estimates to account for covariance between outcome effects
* Fix: corrected the handling of missing observations, weights, and cluster identifiers
* Fix: zero-weight observations no longer affect weighted means or automatic endpoints for discrete effects
* Fix: improved dimension, rank, and condition-number checks
* Fix: re-normalise response shares with sum discrepancies (with a warning if the deviation from unity is too strong)
* Improvement: rewrote the quasi-log-likelihood, score, and Hessian calculations
* Improvement: more numerically stable calculation of fitted shares (shifted softmax)
* Improvement: improved starting values using pairwise fractional logit regressions with a zero-coefficient fall-back
* Improvement: normalise observation weights internally to make optimisation invariant to their scale
* Improvement: use the principal symmetric matrix square root in Krinsky–Robb simulations, including for singular covariance matrices
* Improvement: added `seed` to `effects.fmlogit()` for reproducible Krinsky--Robb simulations by default
* Improvement: rewrote the calculation of marginal and discrete effects
* Improvement: rewrote prediction, fitted-value, and residual methods
* Improvement: rewrote summary and willingness-to-pay methods
* Improvement: replaced ggplot2-based plotting with base R graphics for flexibility and stability
* Improvement: removed duplicated code and standardised internal notation and terminology
* Breaking: renamed `X` to `x`; `X` remains a deprecated alias
* Breaking: the third positional argument of `fmlogit()` is now `weights`, not `beta0`; use named arguments
* Breaking: replaced `MLEmethod`, `maxit`, and `abstol` with `method`, `iterlim`, and `reltol`; review convergence tolerances
* Breaking: changed the default optimiser from CG to BHHH
* Breaking: removed `reps` from `fmlogit()`; clustering no longer requires bootstrap replications
* Breaking: the intercept is now the first design column; adjust user-supplied starting values accordingly
* Breaking: rank-deficient designs now produce an error rather than automatically dropping collinear covariates
* Breaking: renamed fitted-object components `X`, `rowNo`, `conv_code`, and `vcov_full` to `x`, `row.no`, `conv.code`, and `vcov.full`
* Misc: standardised Wald table column names
* Misc: added an extensive unit-test suite
* Misc: improved CRAN compatibility and cleaned up the namespace
* Misc: rewrote the documentation, README, and vignette, following the notation of Mullahy (2015)
* Misc: reduced package dependencies


The section below describes development by James Xinde Ji ([github.com/f1kidd](https://github.com/f1kidd),
33 commits since May 2016) and contributors ([github.com/aakarner](https://github.com/aakarner), 6 commits;
[github.com/johnwoodill](https://github.com/johnwoodill), 4 commits).
The following entries are reconstructed from the original GitHub commit history.

# fmlogit 2.3.1 (2022-06-22)

* Misc: updated maintainer contact information
* Misc: specified the MIT licence (2022-03-28)

# fmlogit 2.3.0 (2019-09-04)

* Feature: added bootstrap-based cluster-robust standard errors
* Feature: added support for intercept-only models
* Fix: corrected the handling of invalid cluster identifiers
* Misc: corrected documentation

# fmlogit 2.2.2 (2018-09-22)

* Fix: marginal effects are now returned in the order specified
  by `varlist`
* Fix: corrected argument handling in marginal-effect plots

# fmlogit 2.2.1 (2017-11-21)

* Fix: corrected collinearity checks for full-rank but
  ill-conditioned design matrices
* Misc: corrected documentation and cleaned up repository files

# fmlogit 2.2.0 (2017-09-23)

* Feature: extended plotting methods for partial effects
* Feature: added summary methods for fitted models, partial effects,
  and willingness-to-pay estimates
* Feature: added tabular output, including LaTeX tables
* Fix: corrected estimation with categorical covariates
* Fix: corrected handling of `NULL` arguments in marginal-effect
  calculations
* Misc: updated documentation

# fmlogit 2.1.0 (2016-10-13)

* Feature: added plotting methods for marginal effects
* Feature: added collinearity checks
* Fix: enforce an intercept in the estimation to ensure correct
  marginal-effect calculations
* Misc: updated documentation

# fmlogit 2.0.0 (2016-09-26)

* Feature: added marginal and discrete effects at the means and
  averaged across observations
* Feature: added Krinsky–Robb standard errors for partial effects
* Feature: added `predict()`, `fitted()`, and `residuals()` methods
* Feature: added aggregate willingness-to-pay calculations
* Feature: automatic conversion of categorical covariates into
  dummy variables
* Improvement: introduced maxLik-based optimisation
* Misc: extended the econometric documentation


# fmlogit 1.0.0 (2016-05-18)

* Initial development version by James Xinde Ji
* Fractional multinomial logit estimation by quasi-maximum likelihood
* Optimisation using `optim()`
* Automatic intercept and baseline-outcome handling
* Robust standard errors and coefficient hypothesis tests
* Support for matrix and data-frame inputs
* User-supplied starting values and optimisation controls
