#' Use marginaleffects with an fmlogit model
#'
#' @description
#' Evaluate predictions, comparisons or slopes with the optional
#' \pkg{marginaleffects} package.
#'
#' @param object A fitted \code{fmlogit} model.
#' @param fun A function from \pkg{marginaleffects}, such as
#'   \code{marginaleffects::predictions} or \code{marginaleffects::comparisons}.
#' @param ... Arguments passed to \code{fun}.
#' @return The result returned by \code{fun}, with one outcome per
#'   \code{group} in the output.
#' @details
#' Use the original covariate names in \code{variables} and \code{newdata}
#' for a formula fit, or the processed design names for a matrix fit.
#' Predictions can be evaluated on the response or link
#' scale. You can supply a \code{marginaleffects::datagrid()} call
#' to evaluate several profiles. To average across the estimation sample
#' with the original fitting weights, pass \code{wts = weights(object)}
#' to \code{marginaleffects::avg_comparisons()} or a similar function.
#'
#' Standard errors use the joint coefficient covariance of the fitted model.
#' To supply a different covariance, pass a matrix with the same coefficient
#' names. Use \code{vcov = FALSE} to omit standard errors.
#'
#' @export
#' @examples
#' if (requireNamespace("marginaleffects", quietly = TRUE) &&
#'     utils::packageVersion("marginaleffects") >= "1.0.0") {
#'   sim <- simulatedShares(N = 24, J = 3, K = 3)
#'   fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#'   withMarginaleffects(fit, marginaleffects::predictions,
#'                       newdata = marginaleffects::datagrid(x1 = c(-1, 0, 1)))
#'   withMarginaleffects(fit, marginaleffects::comparisons,
#'                       variables = list(x1 = c(-0.5, 0.5)),
#'                       newdata = marginaleffects::datagrid(x2 = c(-1, 1)))
#' }
withMarginaleffects <- function(object, fun, ...) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  if (!requireNamespace("marginaleffects", quietly = TRUE) ||
      utils::packageVersion("marginaleffects") < "1.0.0") {
    stop("This adapter requires 'marginaleffects' version 1.0.0 or later.")
  }
  methods <- list(get_coef = get_coef.fmlogit, set_coef = set_coef.fmlogit,
                  get_vcov = get_vcov.fmlogit, get_predict = get_predict.fmlogit)
  ns <- asNamespace("marginaleffects")
  for (generic in names(methods)) {
    registerS3method(generic, "fmlogit", methods[[generic]], envir = ns)
  }

  # The extension API uses a session option to recognise additional model classes.
  classes <- getOption("marginaleffects_model_classes")
  old <- options(marginaleffects_model_classes = union(classes, "fmlogit"))
  on.exit(options(old), add = TRUE)
  data <- object$formula.data
  if (is.null(data)) data <- as.data.frame(object$x[, -1L, drop = FALSE])
  # Some marginaleffects functions re-evaluate arguments in the caller.
  env <- new.env(parent = parent.frame())
  env$.fmlogit.object <- marginaleffects::set_modeldata(object, data)
  arguments <- as.list(match.call(expand.dots = FALSE)$...)
  eval(as.call(c(list(fun, quote(.fmlogit.object)), arguments)), envir = env)
}

get_coef.fmlogit <- function(model, ...) stats::coef(model)

set_coef.fmlogit <- function(model, coefs, ...) {
  model$raw.estimates[] <- coefs[names(model$raw.estimates)]
  model$coefficient[-1L, ] <- matrix(model$raw.estimates, ncol = ncol(model$x), byrow = TRUE)
  model
}

get_vcov.fmlogit <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) return(NULL)
  if (is.null(vcov) || isTRUE(vcov)) return(stats::vcov(model))
  if (is.matrix(vcov)) {
    param.names <- names(stats::coef(model))
    return(vcov[param.names, param.names, drop = FALSE])
  }
  stop("Use the fitted covariance, a named covariance matrix or 'vcov = FALSE'.")
}

get_predict.fmlogit <- function(model, newdata, type = "response", ...) {
  type <- match.arg(type, c("response", "link"))
  xnames <- if (is.null(model$formula.data)) colnames(model$x)[-1L] else names(model$formula.data)
  newdata <- as.data.frame(newdata)
  p <- stats::predict(model, newdata = newdata[, xnames, drop = FALSE], type = type)
  rowid <- if ("rowid" %in% names(newdata)) newdata$rowid else seq_len(nrow(p))
  data.frame(rowid = rep(rowid, times = ncol(p)),
             group = rep(names(p), each = nrow(p)),
             estimate = as.vector(as.matrix(p)))
}
