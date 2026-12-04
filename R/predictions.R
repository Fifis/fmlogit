#' Extract fitted shares, residuals, and predictions
#'
#' @name fitted.fmlogit
#' @aliases residuals.fmlogit predict.fmlogit
#' @description
#' Extract fitted conditional shares, response residuals, or predictions from
#' a fractional multinomial logit model.
#'
#' @param object An object of class \code{"fmlogit"}.
#' @param newdata Data frame or named matrix of original covariates for a
#'   formula fit. For a matrix fit or with \code{design = TRUE}, supply the
#'   finite numeric design columns in model order, excluding the intercept.
#'   A numeric vector supplies one observation in that case.
#'   If \code{NULL}, use the retained estimation observations.
#' @param design Use the processed design columns of a formula fit? The
#'   default uses its original covariates.
#' @param newbeta Optional finite \code{J}-by-\code{K} coefficient matrix, with
#'   outcomes and design columns in the same order as \code{object$coefficient},
#'   including the intercept column and baseline row. This applies even when
#'   \code{newdata = NULL}.
#' @param type Prediction scale. Use \code{"response"} for fitted shares
#'   (the default), \code{"link"} for linear indices, or \code{"score"} for
#'   observation-level scores on the retained estimation sample.
#' @param se.fit Logical. If \code{TRUE}, return standard errors of the
#'   estimated indices or mean shares using \code{vcov(object)}.
#'   Supply neither \code{newbeta} nor \code{type = "score"} with this option.
#' @param ... Unused additional arguments.
#'
#' @details
#' Predictions use \eqn{p_{ij} = \exp(x_i' \beta_j) /
#'   \sum_h \exp(x_i' \beta_h)}, evaluated with the estimator's stable softmax.
#' Prediction from original covariates uses the fitted formula, factor levels
#' and contrasts to rebuild the design. This updates interaction columns
#' whenever one of their covariates changes. The first design column is the
#' intercept. Response residuals are
#' \eqn{y_{ij} - p_{ij}}; their rows sum to zero.
#' The first outcome is the baseline. Before prediction, its coefficients are
#' subtracted from every row of \code{newbeta}, leaving the first row zero.
#' On the link scale, \eqn{\eta_{ij} = x_i'\beta_j = \log(p_{ij}/p_{i1})}
#' is the log of the fitted share relative to the baseline share. The baseline
#' index and its standard error are zero. Standard errors on the response
#' scale use the delta method and the full covariance across outcomes.
#'
#' A score is the slope of one observation's contribution to the
#' quasi-log-likelihood with respect to a coefficient. At the fitted
#' coefficients, a positive score means that a small increase in that
#' coefficient would improve that observation's contribution. Each score
#' includes the observation weight. The intercept-score columns give
#' the slopes with respect to the corresponding linear indices.
#' Scores use observed shares and are available only at the fitted coefficients
#' on the estimation sample. They are the same as \code{sandwich::estfun(object)}.
#'
#' In-sample results cover the retained estimation rows. Their original
#' positions are in \code{object$row.no}. Observation weights affect fitted
#' coefficients and their covariance. To obtain a mean prediction over
#' a weighted population, take a weighted average of the predicted shares.
#'
#' @return \code{fitted()}, \code{residuals()} and response and link
#'   predictions give data frames with one column per outcome.
#'   With \code{se.fit = TRUE}, \code{predict()} returns a list with
#'   \code{fit} and \code{se.fit} data frames and \code{residual.scale = NA_real_}
#'   because there is no separate dispersion estimate.
#'   Score predictions give a matrix with one column per free coefficient
#'   in the order of \code{coef(object)}.
#'
#' @rdname fitted.fmlogit
#' @export fitted.fmlogit
#' @exportS3Method
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#'
#' # Fitted shares and response residuals
#' head(fitted(fit))
#' head(residuals(fit))
#'
#' # Predictions for two new observations
#' predict(fit, newdata = data.frame(x1 = c(-1, 1), x2 = c(0, 0)))
#'
#' # Linear indices and their standard errors at a reference profile
#' predict(fit, newdata = c(0, 0), type = "link", se.fit = TRUE)
#'
#' # Each row shows how one observation contributes to the coefficient scores
#' head(predict(fit, type = "score"))
#'
#' # Predictions using the true simulation coefficients
#' head(predict(fit, newbeta = sim$beta))
#'
#' # Compare observed, fitted, and true conditional mean shares
#' rbind(observed = colMeans(sim$y.dirichlet),
#'       fitted = colMeans(fitted(fit)),
#'       expected = colMeans(sim$p))
fitted.fmlogit <- function(object, ...) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  as.data.frame(object$fitted.values)
}

#' @rdname fitted.fmlogit
#' @export residuals.fmlogit
#' @exportS3Method
residuals.fmlogit <- function(object, ...) {
  as.data.frame(object$y - as.matrix(fitted.fmlogit(object)))
}

#' @rdname fitted.fmlogit
#' @export predict.fmlogit
#' @exportS3Method
predict.fmlogit <- function(object, newdata = NULL, newbeta = NULL,
                            type = c("response", "link", "score"), se.fit = FALSE, ..., design = FALSE) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  type <- match.arg(type)
  if (!is.logical(design) || length(design) != 1L || is.na(design)) {
    stop("'design' must be TRUE or FALSE.")
  }
  if (!is.logical(se.fit) || length(se.fit) != 1L || is.na(se.fit)) {
    stop("'se.fit' must be TRUE or FALSE.")
  }
  if (type == "score") {
    if (!is.null(newdata) || !is.null(newbeta) || se.fit) {
      stop("Scores use the fitted coefficients and estimation data and have no standard errors.")
    }
    return(estfun.fmlogit(object))
  }
  if (se.fit && !is.null(newbeta)) {
    stop("Standard errors are available only for the fitted coefficients.")
  }
  J <- ncol(object$y)
  K <- ncol(object$x)

  if (is.null(newdata)) {
    x <- object$x
    row.names <- rownames(object$y)
  } else if (!design && !is.null(object$formula.data)) {
    x <- formulaDesign(object, newdata)
    row.names <- rownames(x)
  } else {
    # A vector represents one observation; a matrix has one observation per row.
    x <- if (is.null(dim(newdata))) matrix(newdata, nrow = 1L) else as.matrix(newdata)
    if (!is.numeric(x) || nrow(x) < 1L || ncol(x) != K-1L || any(!is.finite(x))) {
      stop("'newdata' must contain finite numeric values in K - 1 design columns, excluding the intercept.")
    }
    row.names <- rownames(x)
    x <- cbind("(Intercept)" = 1, x)
  }

  beta <- if (is.null(newbeta)) object$coefficient else as.matrix(newbeta)
  if (!is.numeric(beta) || !identical(dim(beta), c(J, K)) || any(!is.finite(beta))) {
    stop("'newbeta' must be a finite J-by-K coefficient matrix, including the baseline and intercept.")
  }
  # Common coefficient shifts cancel in expected-share ratios; normalise beta_1.
  beta <- sweep(beta, 2L, beta[1L, ], FUN = "-")
  eta <- tcrossprod(x, beta)
  fit <- if (type == "link") eta else softmaxEta(eta)$p
  dimnames(fit) <- list(row.names, colnames(object$y))
  if (!se.fit) return(as.data.frame(fit))

  vcov <- stats::vcov(object)
  nonbase <- seq.int(2L, J)
  se <- matrix(0, nrow(x), J, dimnames = dimnames(fit))
  if (type == "link") {
    # Var(eta_ij) = x_i' V_jj x_i. The baseline index is fixed at zero.
    for (j in nonbase) {
      block <- seq_len(K) + (j-2L)*K
      se[, j] <- predictionSE(x, vcov[block, block, drop = FALSE])
    }
  } else {
    # The derivative of p_ij with respect to beta_h is p_ij*(1{j=h} - p_ih)*x_i.
    p <- fit
    for (j in seq_len(J)) {
      jacobian <- do.call(cbind, lapply(nonbase, function(h) {
        x * (p[, j]*(as.numeric(j == h) - p[, h]))
      }))
      se[, j] <- predictionSE(jacobian, vcov)
    }
  }
  list(fit = as.data.frame(fit), se.fit = as.data.frame(se), residual.scale = NA_real_)
}

predictionSE <- function(jacobian, vcov) {
  sqrt(pmax(0, rowSums((jacobian %*% vcov)*jacobian)))
}
