#' Observation scores and analytical bread for sandwich inference
#'
#' Methods for the optional `sandwich` package, evaluated at the fitted free coefficients.
#'
#' @param x A fitted `fmlogit` object.
#' @param ... Unused.
#' @return `estfun()` gives a matrix with one row per retained observation and
#'   one column per free coefficient. `bread()` gives the inverse of the mean
#'   negative analytical Hessian, in the same coefficient order as `vcov(x)`.
#' @details Scores and curvature use the original weight scale. Each score is
#'   multiplied by its observation weight once. Zero-weight observations
#'   contribute zero and retain their rows. The mean Hessian is taken over
#'   all retained rows, including those with zero weight, to agree with the
#'   scaling used by `sandwich`.
#'
#'   `sandwich::sandwich(fit)` reproduces HC0.
#'   `sandwich::vcovCL(fit, cluster = fit$cluster, type = "HC0", cadjust = FALSE)`
#'   reproduces CR0 on a clustered fit. The cluster vector must be aligned with
#'   the retained rows. Finite-sample adjustments in external tools may count
#'   observations and clusters differently when some weights are zero. Use
#'   `vcov(fit)` to extract the covariance selected for the fit.
#' @seealso [vcov.fmlogit()]
#' @rdname fmlogit-sandwich
#' @method estfun fmlogit
#' @exportS3Method NULL
#' @examples
#' if (requireNamespace("sandwich", quietly = TRUE)) {
#'   sim <- simulatedShares(N = 24, J = 3, K = 3)
#'   weights <- seq_len(nrow(sim$x))
#'   cluster <- rep(1:6, each = 4)
#'   fit <- fmlogit(sim$y.dirichlet, sim$x, weights = weights, cluster = cluster,
#'                  method = "NR", se = "CR0")
#'   head(sandwich::estfun(fit))
#'   V <- sandwich::vcovCL(fit, cluster = fit$cluster, type = "HC0", cadjust = FALSE)
#'   all.equal(V, vcov(fit))
#' }
estfun.fmlogit <- function(x, ...) {
  weights <- fitWeights(x)
  functions <- modelFunctions(x$y, x$x, weights)
  scores <- functions$scoreObs(x$raw.estimates)
  dimnames(scores) <- list(rownames(x$y), names(x$raw.estimates))
  scores
}

#' @rdname fmlogit-sandwich
#' @method bread fmlogit
#' @exportS3Method NULL
bread.fmlogit <- function(x, ...) {
  weights <- fitWeights(x)
  weight.scale <- mean(weights)
  functions <- modelFunctions(x$y, x$x, weights/weight.scale)
  information <- -functions$hessian(x$raw.estimates)
  bread <- (nrow(x$y)/weight.scale)*inverseInformation(information)
  param.names <- names(x$raw.estimates)
  dimnames(bread) <- list(param.names, param.names)
  bread
}

# Use base R hooks to register methods without requiring sandwich at load time.
registerSandwichMethods <- function() {
  register <- function(...) {
    ns <- asNamespace("sandwich")
    registerS3method("estfun", "fmlogit", estfun.fmlogit, envir = ns)
    registerS3method("bread", "fmlogit", bread.fmlogit, envir = ns)
  }
  if (isNamespaceLoaded("sandwich")) register()
  else setHook(packageEvent("sandwich", "onLoad"), register)
}
