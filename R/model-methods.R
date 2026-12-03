#' Extract coefficients, sample information, log-likelihood and intervals from an fmlogit fit
#'
#' `coef()` returns the named vector of estimated coefficients in the order
#' used by `vcov()`. The baseline coefficients are fixed and omitted. The
#' intercept is first within each outcome.
#'
#' `nobs()` counts the rows retained after removing missing observations,
#' including rows with zero weight. `weights()` returns the original relative
#' observation weights in that same order, before scaling for optimisation.
#'
#' `logLik()` returns the maximised quasi-log-likelihood on the original
#' weight scale.
#'
#' `confint()` gives two-sided normal Wald intervals using the covariance
#' stored in the fitted object. For bootstrap percentile limits, use
#' `summary(object, se = "boot", level = level)$coefficients`. Saving
#' bootstrap refits with `boot = TRUE` does not by itself change the stored
#' covariance used by `vcov()` or `confint()`.
#'
#' @param object A fitted `fmlogit` object.
#' @param parm Coefficient names or positions. If omitted, use all estimated
#'   coefficients.
#' @param level Confidence level, strictly between zero and one.
#' @param ... Unused additional arguments.
#' @return `coef()` and `weights()` return numeric vectors. `nobs()` returns
#'   the number of retained rows. `logLik()` returns a `logLik` object with
#'   the number of free coefficients (`df`) and retained rows (`nobs`).
#'   `confint()` returns a matrix of lower and upper limits.
#' @seealso [vcov.fmlogit()], [summary.fmlogit()]
#' @name fmlogit-extractors
#' @examples
#' sim <- simulatedShares(N = 30, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#' coef(fit)
#' nobs(fit)
#' head(weights(fit))
#' logLik(fit)
#' confint(fit, parm = "share2:x1")
NULL

#' @rdname fmlogit-extractors
#' @method coef fmlogit
#' @exportS3Method NULL
coef.fmlogit <- function(object, ...) object$raw.estimates

#' @rdname fmlogit-extractors
#' @method nobs fmlogit
#' @exportS3Method NULL
nobs.fmlogit <- function(object, ...) nrow(object$y)

#' @rdname fmlogit-extractors
#' @method weights fmlogit
#' @exportS3Method NULL
weights.fmlogit <- function(object, ...) fitWeights(object)

#' @rdname fmlogit-extractors
#' @method logLik fmlogit
#' @exportS3Method NULL
logLik.fmlogit <- function(object, ...) {
  structure(object$likelihood, df = length(coef.fmlogit(object)),
            nobs = nobs.fmlogit(object), class = "logLik")
}

#' @rdname fmlogit-extractors
#' @method confint fmlogit
#' @exportS3Method NULL
confint.fmlogit <- function(object, parm, level = 0.95, ...) {
  checkConfidenceLevel(level)
  stats::confint.default(object, parm, level)
}

checkConfidenceLevel <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be a number strictly between zero and one.")
  }
}
