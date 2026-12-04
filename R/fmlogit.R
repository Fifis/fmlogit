#' Obtain starting values from pairwise fractional logits
#'
#' @description
#' Fits a separate fractional binary logit for each non-baseline outcome
#' against the first outcome, weighted by their combined share. Under correct
#' specification, they estimate the same conditional-mean
#' coefficients as the joint fractional multinomial model, though the
#' estimates generally differ in finite samples.
#'
#' @param y Numeric `N`-by-`J` matrix of observed shares, with `J >= 2`.
#'   Each row must sum to one. Departures above `1e-6` give a warning.
#'   All rows are re-normalised in any case for accuracy.
#' @param x Numeric `N`-by-`K` *design matrix*, including a column of ones first.
#'   The columns must follow the same order as in joint estimation.
#' @param weights Optional vector of `N` non-negative observation weights.
#' @return Named numeric vector of length `(J-1)*K`. Coefficients are grouped
#'   by non-baseline outcome; the baseline coefficients are omitted.
#'
#' @details
#' For outcome `j > 1`, fit a fractional binary logit with response
#' \eqn{y_j / (y_1 + y_j)}{y_j / (y_1 + y_j)} and prior weights
#' \eqn{w (y_1 + y_j)}{w * (y_1 + y_j)}.
#' Observations with \eqn{y_1 + y_j = 0}{y_1 + y_j = 0} make no contribution.
#' In the event of failure or non-finite pairwise estimates, the corresponding
#' coefficients are initialised to zero, and a warning is issued.
#'
#' The first outcome has a zero coefficient vector, omitted from optimisation.
#' With this normalisation,
#' \eqn{\mathbb{E}(y_{ij}\mid x_i) = p_{ij}}{E(y_ij | x_i) = p_ij} and
#' \eqn{p_{ij}/p_{i1} = \exp (x_i' \beta_j)}{p_ij / p_i1 = exp(x_i' beta_j)}.
#' Now define \eqn{\pi_{ij} = \frac{p_{ij}}{p_{i1} + p_{ij}}}{pi_ij = p_ij / (p_i1 + p_ij)}.
#' Substituting the multinomial-logit conditional means gives
#' \eqn{\pi_{ij} = \frac{\exp(x_i' \beta_j)}{1 + \exp(x_i' \beta_j)} =
#' \Lambda(x_i' \beta_j)}{pi_ij = exp(x_i' beta_j) / (1 + exp(x_i' beta_j)) =
#' Lambda(x_i' beta_j)}.
#' This applies the fractional quasi-likelihood argument of
#' \insertCite{papke1996econometric}{fmlogit} and
#' \insertCite{mullahy2015multivariate}{fmlogit}.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [fmlogit()]
#'
#'
#' @export
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' y <- sim$y.dirichlet
#' x <- sim$x
#'
#' # Starting values from pairwise fractional logits
#' beta0 <- initEst(y, x)
#' beta0
#'
#' # Weighted starting values
#' weights <- runif(nrow(y), 1, 5)
#' beta0.w <- initEst(y, x, weights = weights)
#'
#' # Estimate the joint model using the supplied starting values
#' fit <- fmlogit(y, x, weights = weights, beta0 = beta0.w, method = "NR")
#' summary(fit)
initEst <- function(y, x, weights = NULL) {
  y <- as.matrix(y)
  x <- as.matrix(x)

  if (!is.numeric(y) || !is.numeric(x) ||
      length(dim(y)) != 2L || length(dim(x)) != 2L ||
      nrow(y) != nrow(x) || ncol(y) < 2L || ncol(x) < 1L ||
      any(!is.finite(y)) || any(!is.finite(x))) {
    stop("'y' and 'x' must be conformable, finite numeric matrices.")
  }
  if (any(abs(x[, 1L] - 1) > 1e-12)) {
    stop("The first column of 'x' must contain ones for the intercept.")
  }
  y <- normaliseShares(y)

  N <- nrow(y)
  J <- ncol(y)
  K <- ncol(x)
  if (is.null(weights)) weights <- rep(1, N)
  if (!is.numeric(weights) || length(weights) != N ||
      any(!is.finite(weights)) || any(weights < 0) || !any(weights > 0)) {
    stop("'weights' must be non-negative, finite, aligned with 'y', and not all zero.")
  }
  if (is.null(colnames(y))) colnames(y) <- paste0("y", seq_len(J))
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(K))
  colnames(x)[1L] <- "(Intercept)"
  pairwiseStart(y, x, weights/mean(weights))
}

# The fit already has a validated design, normalised shares and relative weights.
pairwiseStart <- function(y, x, weights) {
  J <- ncol(y)
  K <- ncol(x)
  xnames <- colnames(x)
  ynames <- colnames(y)
  beta <- matrix(0, nrow = J, ncol = K, dimnames = list(ynames, xnames))

  family <- stats::quasibinomial()
  for (j in seq.int(2L, J)) {
    pair.total <- y[, 1L] + y[, j]
    prior.weights <- pair.total*weights
    keep <- prior.weights > 0

    if (!any(keep)) {
      warning(sprintf("No positive pairwise weight for '%s'; using zeros.", ynames[j]))
      next
    }

    response <- y[keep, j]/pair.total[keep]
    fit <- tryCatch(
      stats::glm.fit(
        x = x[keep, , drop = FALSE], y = response, weights = prior.weights[keep],
        family = family, intercept = TRUE
      ),
      error = function(e) NULL
    )

    if (is.null(fit) || !isTRUE(fit$converged) ||
        length(fit$coefficients) != K || any(!is.finite(fit$coefficients))) {
      warning(sprintf("Pairwise GLM for '%s' failed; using zeros.", ynames[j]))
      next
    }

    beta[j, ] <- fit$coefficients
  }

  theta <- as.vector(t(beta[-1L, , drop = FALSE]))
  names(theta) <- paste(rep(ynames[-1L], each = K),
                        rep(xnames, times = J-1L), sep = ":")
  theta
}
#' Estimate a fractional multinomial logit model
#'
#' @description
#' Estimates a multinomial-logit conditional-mean model for compositional
#' outcomes by maximising the weighted multinomial *quasi*-log-likelihood.
#' The first outcome is the reference category. Robust standard errors are
#' computed using the full joint sandwich covariance matrix. Observations
#' contribute separate scores by default; `cluster` groups their contributions.
#'
#' @param y Numeric `N`-by-`J` matrix or data frame of observed shares, `J >= 2`,
#'   or a formula such as `cbind(share_a, share_b, share_c) ~ income + urban`.
#'   The response in a formula can also be the name of a share matrix.
#'   The first column is automatically treated as the baseline.
#'   Values must lie in \[0, 1\]. Each row must sum to one.
#'   Departures above `1e-6` give a warning.
#'   All rows are re-normalised in any case for accuracy.
#'   Unnamed outcome columns are labelled `y1`, `y2`, and so on.
#' @param x `N`-row matrix or data frame of regressors. Numeric, factor, and
#'   character columns are allowed in data frames. An intercept is added
#'   automatically as the first column. Any supplied constant columns are
#'   removed before creating the design matrix. No variable selection is made.
#'   Unnamed regressor columns are labelled `x1`, `x2`, and so on.
#'   Omit `x` when supplying a formula.
#' @param data Base data frame or matrix for a formula. Convert subclasses
#'   such as tibbles and data.tables with `as.data.frame()` first. If omitted,
#'   the variables are looked up in the formula's environment.
#'   The formula must include an intercept. Offsets are unsupported.
#' @param weights Optional non-negative observation weights, length `N`. The
#'   default is equal weights. These relative weights multiply the individual
#'   quasi-log-likelihood contributions; rescaling them leaves estimates and
#'   the robust covariance unchanged. They are inherited by mean profiles and
#'   average partial effects.
#'   The weights are normalised to mean one for numerical stability;
#'   the object retains the original weights and quasi-log-likelihood scale.
#' @param cluster Optional vector of cluster identifiers of length `N`. Clusters
#'   are assumed independent, while observations within a cluster may be
#'   dependent. At least two clusters must contain positive-weight observations.
#'   The default, NULL, uses observation-level HC1 inference.
#' @param X Deprecated alias for `x`. Supply only
#'   one of `x` and `X`; using `X` gives a warning.
#' @param beta0 Optional starting coefficients, length `(J-1)*K`, where `K` is
#'   the number of columns in the *processed* design matrix including the
#'   intercept. Coefficients are grouped by non-baseline outcome, with the
#'   intercept first in each block. If NULL, compare the pairwise fractional
#'   binary logits from [initEst()] with zero coefficients and use whichever
#'   gives the larger quasi-log-likelihood.
#' @param method Optimiser for [maxLik::maxLik()]; default `"NR"`. Use `"CG"`
#'   if estimation is slow.
#' @param iterlim Positive iteration limit passed to `maxLik()`.
#' @param reltol Positive relative convergence tolerance passed to `maxLik()`.
#' @param print.level Optimiser verbosity. The default is 0 for silent operation.
#' @param se Coefficient standard errors: `"HC1"` for observation-level sandwich
#'   covariance, `"CR1"` for one-way cluster-robust covariance, or `"boot"` for
#'   a pairs-bootstrap covariance. The default is `"CR1"` when `cluster` is
#'   supplied and `"HC1"` otherwise. `"HC0"` and `"CR0"` omit the finite-sample
#'   multipliers.
#' @param boot Save bootstrap coefficient estimates and resampling information?
#'   Defaults to FALSE. Setting TRUE leaves the selected `se` method unchanged;
#'   `se = "boot"` also requests and saves bootstrap refits.
#' @param R Number of bootstrap replications; an integer of at least two.
#' @param seed Integer bootstrap seed, or NULL to use the current RNG state.
#'   A supplied seed preserves the caller's RNG state. Defaults to 1.
#' @param parallel Bootstrap parallel mode: `"no"`, `"multicore"`, or `"snow"`,
#'   as in [boot::boot()]. Multicore operation is unavailable on Windows.
#' @param ncpus Number of bootstrap processes; defaults to `getOption("boot.ncpus", 1L)`.
#' @param cl Optional cluster for `parallel = "snow"`, as in [boot::boot()].
#' @param progress Show percentage progress for bootstrap work? Defaults to
#'   `interactive()`. Use `TRUE` in scripts or `FALSE` to suppress the bar.
#' @param ... Additional arguments forwarded to [maxLik::maxLik()].
#'
#' @details
#' For the first, reference category, \eqn{\beta_1 = 0}{beta_1 = 0}.
#' The linear index is \eqn{\eta_{ij} = x_i'\beta_j}{eta_ij = x_i' beta_j}.
#' The conditional mean shares are
#' \eqn{p_{ij} = \exp(x_i' \beta_j) / \sum_h \exp(x_i' \beta_h)}{p_ij =
#' exp(x_i' beta_j) / sum_h exp(x_i' beta_h)}.
#' Here, \eqn{p_{ij}} corresponds to \eqn{\xi_k(x;\beta)} in
#' \insertCite{mullahy2015multivariate}{fmlogit},
#' with his outcome index \eqn{k} relabelled \eqn{j}. He normalises the last
#' outcome instead; fitted shares and partial effects are invariant to the
#' choice of baseline.
#' The objective is \eqn{\sum_i w_i \sum_j y_{ij} \log p_{ij}}{sum_i w_i sum_j y_ij log(p_ij)},
#' as described by \insertCite{mullahy2015multivariate}{fmlogit}.
#' The HC1 covariance places the sum of outer products of the weighted *full*
#' scores between two copies of the inverse weighted negative Hessian, with
#' a finite-sample multiplier. For unweighted scores \eqn{s_i}, this is
#' \eqn{\frac{N}{N-d}H^{-1}(\sum_i w_i^2 s_i s_i')H^{-1}}, where
#' \eqn{H = -\sum_i w_i\partial s_i/\partial\theta'}.
#' The squared weights arise because each score already contains its weight.
#' With `cluster`, scores are first summed within each cluster:
#' \eqn{S_c = \sum_{i\in c} w_i s_i}. The covariance then becomes
#' \eqn{\frac{G}{G-1}\frac{N-1}{N-d}H^{-1}(\sum_c S_c S_c')H^{-1}}.
#' This analytical CR1 calculation requires no bootstrap. With a separate
#' cluster for each observation, it reproduces HC1. Normal z tests are used,
#' so reliable inference requires enough independent clusters.
#' These covariance estimates follow the robust fractional-regression approach
#' of \insertCite{papke1996econometric}{fmlogit}; neither observation weights
#' nor the one-way cluster option supply stratification or finite-population
#' corrections for a complex survey design.
#' Rows with missing responses, covariates, or cluster identifiers
#' are removed before estimation; weights and cluster labels are removed with them.
#'
#' When observations are grouped into \eqn{G}{G} mutually independent clusters,
#' cluster-robust covariance estimation allows for arbitrary heteroskedasticity
#' and dependence within each cluster without explicitly modelling the dependence
#' structure. Let \eqn{\ell_i(\theta)}{l_i(theta)} denote the individual
#' (quasi-)log-likelihood contribution, \eqn{w_i}{w_i} the observation weight,
#' and \eqn{\mathcal{C}_g}{C_g} the set of observations belonging to cluster
#' \eqn{g}{g}. The cluster-level score vector and the negative Hessian of the
#' weighted objective function, evaluated at \eqn{\hat{\theta}}{theta_hat}, are
#' \eqn{
#'   S_g(\hat{\theta}) = \sum_{i \in \mathcal{C}_g} w_i
#'   \frac{\partial \ell_i(\hat{\theta})}{\partial \theta},
#' }{
#'   S_g(theta_hat) = sum_{i in C_g} w_i * d l_i(theta_hat) / d theta,
#' }
#' and
#' \eqn{
#'   H(\hat{\theta}) =
#'   -\sum_{i=1}^{N} w_i
#'   \frac{\partial^2 \ell_i(\hat{\theta})}{\partial \theta \partial \theta'}.
#' }{
#'   H(theta_hat) = -sum_{i=1}^{N} w_i * d^2 l_i(theta_hat) / (d theta d theta').
#' }
#' The CR1 sandwich covariance estimator is
#' \eqn{
#'   \widehat{\mathrm{Var}}_{\mathrm{CR1}}(\hat{\theta}) =
#'   \frac{G}{G-1}\frac{N-1}{N-d}H(\hat{\theta})^{-1}
#'   \left(\sum_{g=1}^{G} S_g(\hat{\theta}) S_g(\hat{\theta})'\right)
#'   H(\hat{\theta})^{-1}.
#' }{
#'   Var_CR1(theta_hat) = G/(G-1) * (N-1)/(N-d) * H(theta_hat)^(-1) *
#'   (sum_{g=1}^{G} S_g(theta_hat) S_g(theta_hat)') * H(theta_hat)^(-1).
#' }
#' Summing the scores within clusters before forming their outer products accounts
#' for within-cluster score covariances. This estimator reduces to the
#' heteroskedasticity-robust HC1 estimator when each observation constitutes a
#' separate cluster. Under appropriate regularity conditions, it is consistent
#' as the number of clusters tends to infinity, allowing for heterogeneous and
#' growing cluster sizes (\insertCite{hansen2019asymptotic}{fmlogit}, Section 10;
#' \insertCite{mackinnon2023cluster}{fmlogit}, Section 4.4, equation 29).
#' In the finite-sample multipliers, \eqn{N} counts retained observations with
#' positive weights, \eqn{G} counts clusters containing them, and \eqn{d=K(J-1)}
#' counts all free coefficients, including the intercepts for non-baseline
#' outcomes. The fixed baseline coefficients are excluded.
#' \insertCite{cameron2015practitioner;textual}{fmlogit}, equation (12),
#' gives this CR1 multiplier for OLS. Their parameter count \eqn{K}
#' (pp. 323 and 351) is denoted \eqn{d} here, since this package uses
#' \eqn{K} for design columns.
#' The same multiplier is applied to the joint quasi-likelihood sandwich.
#' HC1 and CR1 require \eqn{N>d}. These adjustments do not make Wald inference
#' exact in small samples. Inference may remain unreliable with few or
#' dominant clusters.
#'
#' Bootstrap inference draws complete observations with replacement, keeping
#' all outcome shares, covariate values and the original weight together.
#' With cluster identifiers, it draws whole clusters and retains all their
#' rows. Rows or clusters have equal resampling probabilities; supplied weights
#' enter the refitted likelihood. Each refit uses the sampled design rows,
#' keeps the same design-column specification, and starts from the fitted
#' coefficients. Failed or non-convergent refits are counted
#' and omitted with a warning; at least two successful refits are required.
#' The covariance is the ordinary sample covariance of the successful coefficient
#' vectors. Summary methods can select another inference method without changing
#' the fitted object. Supplying `boot = TRUE` saves the refits for reuse in
#' coefficient and marginal-effect summaries, avoiding repeated optimisation.
#' Fitted-model summaries and [effects.fmlogit()] use these refits by default.
#' Bootstrap summaries add the bootstrap mean, bootstrap SE and percentile
#' confidence limits to the original estimate and normal Wald test. The limits
#' are empirical quantiles of successful refits, with their confidence level
#' selected through [summary.fmlogit()].
#' The progress bar counts attempted refits, including failures. With parallel
#' workers, it advances after batches complete in the main process. Reusing
#' saved refits does not repeat optimisation or show a refitting bar.
#' When calculating average partial effects from these refits,
#' [effects.fmlogit()] uses the original retained covariates and original
#' averaging weights. This follows the evaluation convention of
#' \insertCite{mullahy2015multivariate;textual}{fmlogit}, Appendix 1,
#' approaches (b) and (c); his approach (a) instead averages over resampled
#' covariates. The effect calculation holds evaluation data fixed, although
#' coefficient refitting resamples both outcomes and covariates.
#'
#' Printing the fitted object shows a pseudo formula under `Call` for the
#' processed design, including `(Intercept)` and factor columns, followed by
#' numeric coefficients for every outcome. An asterisk marks the baseline
#' outcome in the pseudo formula; its coefficients are fixed at zero.
#' [summary.fmlogit()] prints a numeric coefficient table labelled by
#' non-baseline outcome and covariate using the selected standard errors,
#' together with response-scale diagnostics and compact optimisation details.
#' Its observed and fitted mean shares, RMSE, and endpoint summaries describe weighted in-sample fit;
#' they are not cross-validation results or formal specification tests.
#' Null and residual deviances use relative weights normalised to mean one
#' among retained positive-weight observations. Their degrees of freedom are
#' descriptive, counting `J-1` response dimensions per positive-weight row
#' under an independence convention without a clustering adjustment.
#' AIC is calculated as `-2*likelihood + 2*K*(J-1)` on the original weight
#' scale. This is a descriptive criterion based on the quasi-log-likelihood,
#' rather than a full distributional likelihood.
#' Optimisation and bootstrap work are timed separately with `Sys.time()`.
#' `timings` stores elapsed seconds at full precision; summaries print them on
#' one line to two decimal places. The optimisation timer surrounds the
#' `maxLik()` call and excludes data preparation, starting values and the
#' analytical covariance calculation. Bootstrap timing includes the resampling
#' and refitting work, including elapsed parallel work. Saved refits retain
#' their original timing when reused.
#'
#' @return An object of class `"fmlogit"`. `raw.estimates` contains the stacked
#'   non-baseline coefficients; `estimates` contains their selected Wald tables.
#'   `baseline` names the first outcome, and `likelihood` is the maximised
#'   quasi-log-likelihood. `conv.code` and `convergence` describe optimisation.
#'   `call` retains the actual function call, while `formula.text` describes
#'   the processed design used in the printed pseudo formula. `optimiser`
#'   records the method, iteration count, convergence code, and message.
#'   A formula fit also retains its `terms`, factor levels and contrasts.
#'   `formula.data` contains the original covariate values for the retained rows.
#'   `timings` contains elapsed seconds for `optimisation` and, when computed,
#'   `bootstrap`.
#'   `count`, `y`, `x`, `weights`, and `row.no` describe the retained sample.
#'   `cluster` contains the retained cluster labels, and `n.clusters` counts
#'   clusters with positive weights; both are NULL without cluster identifiers.
#'   `coefficient` is `J`-by-`K`, with an all-zero first row. `vcov.full` is
#'   the complete `K(J-1)`-by-`K(J-1)` joint covariance for `se.method`.
#'   `vcov` is a list of `J` diagonal blocks of `vcov.full`, with a zero
#'   block for the normalised baseline (cross-category blocks are only in
#'   `vcov.full`). `fitted.values` holds the `N`-by-`J` fitted shares.
#'   When requested, `bootstrap` contains successful `estimates`, a logical
#'   `success` vector for all attempted replications, and `units` mapping sampled
#'   observations or clusters to retained rows. Its `result` is a `boot` object;
#'   `boot::boot.array(result, indices = TRUE)` recovers the sampled unit indices. The final column
#'   of `result$t` contains optimiser convergence codes, after the coefficients.
#'   `bootstrap$elapsed` stores elapsed seconds for the bootstrap refits.
#'   `fit.control` retains the optimisation settings for bootstrap refits.
#'
#' @references
#' \insertAllCited{}
#'
#' @export
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3, seed = 1)
#'
#' # Dirichlet shares with a matrix response in the formula
#' d <- data.frame(sim$y.dirichlet, sim$x[, -1L, drop = FALSE])
#' fit <- fmlogit(cbind(share1, share2, share3) ~ x1 + x2, data = d)
#' summary(fit)
#'
#' # Compare the true and estimated coefficients
#' cbind(true = sim$beta, est = fit$coefficient)
#'
#' # Multinomial shares: BFGS optimiser and unequal observation weights
#' weights <- runif(nrow(sim$x), 1, 5)
#' fit.w <- fmlogit(sim$y.multinom, sim$x, weights = weights,
#'                  method = "BFGS", reltol = 1e-10)
#' summary(fit.w)
#'
#' # Clustered data: repeat each simulated observation three times
#' cluster <- rep(seq_len(nrow(sim$x)), each = 3)
#' y <- sim$y.multinom[cluster, ]
#' x <- sim$x[cluster, ]
#' w <- weights[cluster]
#'
#' # Compare HC1 and CR1 standard errors from the same fit
#' fit.cr <- fmlogit(y, x, weights = w, cluster = cluster, method = "NR")
#' v.hc <- attr(summary(fit.cr, se = "HC1"), "vcov.full")
#' se <- cbind(HC1 = sqrt(diag(v.hc)), CR1 = sqrt(diag(vcov(fit.cr))))
#' round(cbind(se, ratio = se[, "CR1"]/se[, "HC1"]), 3)
#'
#' # Save one bootstrap for use by both coefficient and effects summaries
#' # Use 1000 bootstrap replications in practice. Four refits keep this example quick.
#' sim.boot <- simulatedShares(N = 60L, J = 3L, K = 2L, seed = 1L)
#' fit.b <- fmlogit(sim.boot$y.dirichlet, sim.boot$x, boot = TRUE, R = 4L, seed = 93L)
#' summary(fit.b)
#' ame <- effects.fmlogit(fit.b, marg.type = "aveacr")
#' summary(ame)
#'
#' # Parallel bootstrap, including on Windows
#' \dontrun{
#' # Use 1000 bootstrap replications in practice. Here each worker handles two refits.
#' fit.b <- fmlogit(sim.boot$y.dirichlet, sim.boot$x, boot = TRUE, R = 4L, seed = 93L,
#'                  parallel = "snow", ncpus = 2L, progress = TRUE)
#' }
fmlogit <- function(y, x, weights = NULL, beta0 = NULL,
                    method = "NR", iterlim = 2000L, cluster = NULL, X = NULL,
                    reltol = 1e-8, print.level = 0L,
                    se = NULL, boot = FALSE,
                    R = 1000, seed = 1, parallel = c("no", "multicore", "snow"),
                    ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                    progress = interactive(), ..., data = NULL) {
  call <- match.call()
  if (!is.logical(boot) || length(boot) != 1L || is.na(boot)) stop("'boot' must be TRUE or FALSE.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (is.null(se)) se <- if (is.null(cluster)) "HC1" else "CR1"
  se <- match.arg(se, c("HC0", "HC1", "CR0", "CR1", "boot"))
  if (se %in% c("CR0", "CR1") && is.null(cluster)) {
    stop("CR0 and CR1 require cluster identifiers.")
  }
  terms <- NULL
  if (inherits(y, "formula")) {
    if (!missing(x) || !missing(X)) stop("Supply formula data through 'data'.")
    if (length(y) != 3L) stop("The formula must have a share matrix on its left-hand side.")
    if (is.matrix(data) && all(class(data) %in% c("matrix", "array"))) {
      data <- as.data.frame(data, optional = TRUE, stringsAsFactors = FALSE)
    } else if (!is.null(data) && !identical(class(data), "data.frame")) {
      stop("'data' must be a base data.frame or matrix. Use as.data.frame() to convert '",
           paste(class(data), collapse = "/"), "' first.")
    }
    # Keep all rows until shares, regressors, weights and clusters can be aligned.
    frame <- stats::model.frame(y, data = data, na.action = stats::na.pass)
    terms <- attr(frame, "terms")
    if (attr(terms, "intercept") != 1L) stop("The formula must include an intercept.")
    if (length(attr(terms, "offset"))) stop("Offsets are not supported in the formula.")
    y <- stats::model.response(frame)
    x <- frame[-1L]
  } else {
    if (!is.null(data)) stop("'data' is only used with a formula.")
    if (!missing(X)) {
      if (!missing(x)) stop("Supply only one of 'x' and the deprecated 'X' argument.")
      warning("'X' is deprecated; use 'x' instead.")
      x <- X
    }
    if (missing(x)) stop("'x' must be supplied.")
  }
  y <- as.matrix(y)
  if (!is.numeric(y) || ncol(y) < 2L || nrow(y) < 1L) {
    stop("'y' must have at least two numeric share columns and one row.")
  }
  N0 <- nrow(y)
  x.data <- as.data.frame(x, stringsAsFactors = FALSE)
  if (is.null(colnames(x))) names(x.data) <- paste0("x", seq_len(ncol(x.data)))
  if (nrow(x.data) != N0) {
    stop("'x' and 'y' must have the same number of rows.")
  }
  if (is.null(colnames(y))) colnames(y) <- paste0("y", seq_len(ncol(y)))
  if (anyNA(colnames(y)) || anyDuplicated(colnames(y)) || any(!nzchar(colnames(y)))) {
    stop("'y' must have unique, non-empty column names.")
  }
  if (ncol(x.data) && (anyNA(names(x.data)) || anyDuplicated(names(x.data)) ||
                       any(!nzchar(names(x.data))))) {
    stop("'x' must have unique, non-empty column names.")
  }

  if (is.null(weights)) weights <- rep(1, N0)
  if (!is.numeric(weights) || length(weights) != N0 ||
      any(!is.finite(weights)) || any(weights < 0)) {
    stop("'weights' must be a finite, non-negative numeric vector of length nrow(y).")
  }
  if (!is.null(cluster) && (!is.atomic(cluster) || !is.null(dim(cluster)) || length(cluster) != N0)) {
    stop("'cluster' must be a vector with one cluster identifier per row of 'y'.")
  }

  keep.rows <- if (ncol(x.data)) stats::complete.cases(y, x.data) else stats::complete.cases(y)
  if (!is.null(cluster)) keep.rows <- keep.rows & !is.na(cluster)
  row.no <- which(keep.rows)
  if (!length(row.no)) stop("No complete observations remain.")
  y <- y[keep.rows, , drop = FALSE]
  x.data <- x.data[keep.rows, , drop = FALSE]
  weights <- weights[keep.rows]
  if (!any(weights > 0)) stop("All retained observation weights are zero.")
  n.clusters <- NULL
  if (!is.null(cluster)) {
    cluster <- cluster[keep.rows]
    n.clusters <- length(unique(cluster[weights > 0]))
    if (n.clusters < 2L) stop("'cluster' must identify at least two clusters with positive weights.")
  }
  weight.scale <- mean(weights)
  optim.weights <- weights / weight.scale

  y <- normaliseShares(y)

  # Construct a single design matrix for starting values and estimation.
  # The intercept occupies the first column.
  if (is.null(terms) && ncol(x.data) > 0L) {
    good.type <- vapply(x.data, function(v) {
      is.numeric(v) || is.factor(v) || is.character(v) || is.logical(v)
    }, logical(1))
    if (!all(good.type)) {
      stop("'x' contains unsupported column types in columns ", which(!good.type), ".")
    }
    x.data <- lapply(x.data, function(v) {
      if (is.factor(v)) droplevels(v) else v
    })
    x.data <- as.data.frame(x.data, check.names = FALSE)
    is.constant <- vapply(x.data, function(v) length(unique(v)) <= 1L, logical(1))
    x.data <- x.data[, !is.constant, drop = FALSE]
  }
  x <- if (!is.null(terms)) {
    frame <- frame[keep.rows, , drop = FALSE]
    for (variable in names(frame)) {
      values <- frame[[variable]]
      if (is.factor(values) && nlevels(values) > length(unique(values))) {
        if (!is.null(attr(values, "contrasts"))) {
          warning("Contrasts for '", variable, "' were dropped with unused factor levels.")
        }
        frame[[variable]] <- droplevels(values)
      }
    }
    formulaDesign(list(terms = terms), frame, fitting = TRUE)
  } else if (ncol(x.data) > 0L) {
    stats::model.matrix(~ ., data = x.data)
  } else {
    matrix(1, nrow = nrow(y), ncol = 1L, dimnames = list(NULL, "(Intercept)"))
  }
  duplicate <- anyDuplicated(colnames(x))
  if (duplicate) {
    stop("Duplicate design column name after factor expansion: '", colnames(x)[duplicate],
         "'. Rename the conflicting covariates.")
  }
  if (any(!is.finite(x))) stop("'x' contains non-finite design values.")
  if (colnames(x)[1L] != "(Intercept)" || any(x[, 1L] != 1)) {
    stop("Internal error: the design matrix must have an intercept first.")
  }
  rank.x <- qr(x[weights > 0, , drop = FALSE])$rank
  if (rank.x != ncol(x)) {
    stop("The x design matrix is rank-deficient. Remove redundant regressors before fitting.")
  }

  N <- nrow(y)
  J <- ncol(y)
  K <- ncol(x)
  d <- K * (J-1L)  # Number of free coefficients, excluding the first, baseline outcome.
  xnames <- colnames(x)
  ynames <- colnames(y)
  nonbase <- seq.int(2L, J)
  functions <- modelFunctions(y, x, optim.weights)
  loglikObs <- functions$loglikObs
  scoreObs <- functions$scoreObs
  hessian <- functions$hessian

  if (is.null(beta0)) {
    theta.init <- rep(0, d)
    theta.pairwise <- pairwiseStart(y, x, optim.weights)
    if (sum(loglikObs(theta.pairwise)) > sum(loglikObs(theta.init))) theta.init <- theta.pairwise
  } else {
    if (!is.numeric(beta0) || length(beta0) != d || any(!is.finite(beta0))) {
      stop("'beta0' must contain (J-1)*K finite numeric coefficients, grouped by outcome.")
    }
    theta.init <- beta0
  }

  param.names <- paste(rep(ynames[nonbase], each = K),
                       rep(xnames, times = J-1L), sep = ":")
  names(theta.init) <- param.names

  tic0 <- Sys.time()
  opt <- maxLik::maxLik(logLik = loglikObs, grad = scoreObs, hess = hessian,
                        start = theta.init, method = method,
                        control = list(iterlim = iterlim, reltol = reltol,
                                       printLevel = print.level), ...)
  optimisation.time <- as.numeric(difftime(Sys.time(), tic0, units = "secs"))
  theta.hat <- as.numeric(stats::coef(opt))
  names(theta.hat) <- param.names
  if (any(!is.finite(theta.hat))) stop("The optimiser returned non-finite coefficients.")
  optimiser <- list(type = maxLik::maximType(opt), iterations = unname(maxLik::nIter(opt)),
                     code = as.integer(maxLik::returnCode(opt)), message = maxLik::returnMessage(opt))
  if (!optimiser$code %in% c(0L, 1L, 2L, 8L)) {
    warning("The optimiser did not report ordinary convergence: ", optimiser$message)
  }

  model <- functions$modelAt(theta.hat)
  beta <- model$beta
  dimnames(beta) <- list(ynames, xnames)
  p <- model$p
  dimnames(p) <- list(rownames(y), ynames)

  formula.text <- modelFormula(y, x)
  object <- structure(list(
    call = call,
    formula.text = formula.text,
    timings = c(optimisation = optimisation.time),
    optimiser = optimiser,
    raw.estimates = theta.hat,
    init.val = theta.init,
    baseline = ynames[1L],
    likelihood = opt$maximum*weight.scale,
    conv.code = optimiser$code,
    convergence = paste(optimiser$type, paste(optimiser$iterations, "iterations"),
                        optimiser$message, sep = ", "),
    count = c(Obs = N, Explanatories = K-1L, Choices = J),
    y = y,
    x = x,
    weights = weights,
    cluster = cluster,
    n.clusters = n.clusters,
    row.no = row.no,
    n.original = N0,
    coefficient = beta,
    fitted.values = p,
    fit.control = list(method = method, iterlim = iterlim, reltol = reltol, arguments = list(...))
  ), class = "fmlogit")
  if (!is.null(terms)) {
    object$terms <- terms
    object$xlevels <- stats::.getXlevels(terms, frame)
    object$contrasts <- attr(x, "contrasts")
    # Retain row-level inputs, including variables inside transformed terms.
    raw <- data.frame(row.names = seq_len(N0))
    for (variable in all.vars(stats::delete.response(terms))) {
      value <- if (variable %in% names(data)) data[[variable]]
        else get0(variable, envir = environment(terms), inherits = TRUE)
      if (NROW(value) == N0) raw[[variable]] <- value
    }
    object$formula.data <- raw[keep.rows, , drop = FALSE]
    rownames(object$formula.data) <- rownames(x)
  }
  if (boot || se == "boot") {
    object$bootstrap <- bootstrapModel(object, R, seed, parallel, ncpus, cl, progress = progress)
  }
  modelInference(object, se = se, progress = progress)
}

#' Extract the full joint covariance matrix of an fmlogit fit
#'
#' @param object An object of class `"fmlogit"`.
#' @param ... Unused.
#' @return The selected joint covariance matrix, excluding the normalised
#'   baseline coefficients and retaining covariance blocks between outcomes.
#' @export
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#'
#' # Full joint coefficient covariance matrix
#' V <- vcov(fit)
#' V
#'
#' # Robust standard errors and coefficient correlations
#' sqrt(diag(V))
#' cov2cor(V)
vcov.fmlogit <- function(object, ...) {
  object$vcov.full
}

#' Extract AIC from a fractional multinomial logit model
#'
#' @param object An object of class \code{"fmlogit"}.
#' @param ... Further \code{fmlogit} models to compare.
#' @param k Penalty per free coefficient; defaults to two.
#' @return A numeric value for one model, or a data frame with columns
#'   \code{df} (the number of free coefficients) and \code{AIC} for several models.
#' @details The criterion is \eqn{-2Q(\hat\theta) + kd}, where \eqn{Q} is the
#'   maximised quasi-log-likelihood and \eqn{d = K(J-1)} counts the free,
#'   non-baseline coefficients. It uses the original weight scale and agrees
#'   with the AIC in \code{summary(object)} when \code{k = 2}.
#'   This is a descriptive criterion based on the quasi-log-likelihood,
#'   rather than a full distributional likelihood. Compare models fitted to
#'   the same response, observations, and weight scale.
#' @seealso \code{\link{summary.fmlogit}}
#' @export
#' @examples
#' x <- data.frame(income = seq(-1, 1, length.out = 30))
#' y <- cbind(base = 0.3 + 0.05*x$income, other = 0.7 - 0.05*x$income)
#' fit <- fmlogit(y, x, method = "NR")
#' null <- fmlogit(y, matrix(1, nrow(y), 1), method = "NR")
#' AIC(fit)
#' AIC(null, fit)
AIC.fmlogit <- function(object, ..., k = 2) {
  models <- list(object, ...)
  if (!all(vapply(models, inherits, logical(1), what = "fmlogit"))) {
    stop("All models must be fmlogit objects.")
  }
  df <- vapply(models, function(object) length(object$raw.estimates), integer(1))
  likelihood <- vapply(models, function(object) object$likelihood, numeric(1))
  aic <- -2*likelihood + k*df
  if (length(models) == 1L) return(aic[1L])

  out <- data.frame(df = df, AIC = aic)
  call <- match.call()
  call$k <- NULL
  rownames(out) <- as.character(call[-1L])
  out
}
