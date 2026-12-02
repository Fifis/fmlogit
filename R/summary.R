#' Generate summary tables for fmlogit objects
#'
#' Generate tables of coefficient estimates, partial effects, and aggregates
#' calculated from supplied outcome values in a fractional multinomial logit model.
#'
#' @name summary.fmlogit
#' @aliases summary.fmlogit.margins
#' @aliases summary.fmlogit.wtp
#'
#' @param object An object of class \code{"fmlogit"}, \code{"fmlogit.margins"},
#'   or \code{"fmlogit.wtp"}.
#' @param varlist Covariate names to select, in the desired output order.
#'   Defaults to all available covariates. Unrecognised names are omitted
#'   with a warning.
#' @param sepline Show estimates and their standard errors on separate rows?
#' @param digits Number of significant digits; defaults to three.
#' @param add.info Include details of the sample, baseline, or reported effects?
#' @param list Return a list instead of a data frame? Used by the fitted-model
#'   and margins methods.
#' @param sigcode Decreasing p-value thresholds for significance symbols.
#' @param print Also print the returned table?
#' @param se Inference method to use instead of the stored method. Fitted-model
#'   summaries accept \code{"HC"}, \code{"CR"}, or \code{"boot"}; margins
#'   summaries also accept \code{"KR"}, \code{TRUE}, or \code{FALSE}.
#'   The default, \code{NULL}, retains the stored inference.
#' @param cluster Optional cluster identifiers for replacement inference.
#' @param R Number of bootstrap replications or Krinsky-Robb draws.
#' @param seed Integer simulation seed, or \code{NULL} to use the current RNG state.
#' @param parallel Bootstrap parallelisation method: \code{"no"},
#'   \code{"multicore"}, or \code{"snow"}.
#' @param ncpus Number of processes for bootstrap parallelisation.
#' @param cl Optional cluster for \code{parallel = "snow"}.
#' @param progress Show percentage progress when bootstrap work is requested?
#'   Defaults to \code{interactive()}; use \code{TRUE} in scripts or
#'   \code{FALSE} to suppress the bars. This argument alone retains stored inference.
#' @param ... Unused additional arguments.
#' @return For fitted models and margins, a list with \code{estimates} and
#'   optional descriptive fields, or a data frame when \code{list = FALSE}.
#'   For aggregates without SEs, a matrix of point estimates; with SEs, a
#'   data frame or, when \code{sepline = TRUE}, a character vector.
#'   Fitted-model and margins lists also contain \code{se.method} and compact
#'   \code{inference} metadata. All returned tables carry attributes
#'   \code{se.method}, \code{inference}, \code{tables} (unformatted numeric
#'   estimates), and, where available, \code{vcov.full} and \code{bootstrap}.
#'
#' @details These methods summarise objects of three classes:
#' \code{fmlogit}, \code{fmlogit.margins}, and \code{fmlogit.wtp}.
#'
#' Coefficient tables omit the first, baseline outcome because its coefficients
#' are fixed at zero. The intercept remains the first design column unless
#' \code{varlist} requests another output order. Partial-effect tables include
#' the baseline outcome: its share can change even though its coefficients
#' are zero.
#'
#' By default, standard errors use the inference stored in the input object.
#' Coefficient summaries can select HC0, cluster-robust CR0, or bootstrap
#' inference. Margins summaries can also select analytic delta-method or
#' Krinsky-Robb inference. Aggregate SEs use the joint covariance of outcome
#' effects from the selected method.
#' Supplying inference arguments returns a new summary without changing the
#' input object. Margins overrides require the saved model and effect
#' specification in current margins objects. Fit with \code{boot = TRUE} to
#' save bootstrap replications for reuse across summaries. A bootstrap computed
#' only for a summary is available through \code{attr(result, "bootstrap")}.
#' Progress counts attempted refits, including failures; parallel bars advance
#' after batches complete in the main process. Saved refits are not rerun.
#' Recomputing bootstrap effects can show a separate evaluation bar.
#' Bootstrap coefficient refits resample complete outcome/covariate rows, or
#' whole clusters, carrying their original weights. Average-effect summaries
#' evaluate those refits on the original covariates with the original averaging
#' weights, following the evaluation convention in
#' \insertCite{mullahy2015multivariate;textual}{fmlogit}, Appendix 1,
#' approaches (b) and (c); the fitted coefficients vary, but these evaluation
#' data do not. Approach (a), which averages over resampled covariates, is not
#' implemented. See \code{\link{effects.fmlogit}} for the weighting details.
#' Mullahy's tables use Hansen C2 bootstrap intervals; these summaries report
#' standard errors and normal Wald inference.
#' The significance symbols follow the stored two-sided normal p-values.
#' Fitted-model summaries report the maximised quasi-log-likelihood, rather
#' than a likelihood for a fully specified distribution.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' x <- data.frame(income = seq(-1, 1, length.out = 30))
#' y <- cbind(base = 0.3 + 0.05*x$income,
#'            other = 0.7 - 0.05*x$income)
#' fit <- fmlogit(y, x, print.level = 0)
#' summary(fit)
#' margins <- effects.fmlogit(fit)
#' summary(margins, list = FALSE)
#' summary(wtp(margins, wtp.vec = c(0, 100)))
#' @rdname summary.fmlogit
#' @export summary.fmlogit
#' @exportS3Method
#' @examples
#' sim <- simulatedShares(N = 100, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, print.level = 0)
#'
#' # Default coefficient table
#' summary(fit)
#'
#' # Selected covariates, with standard errors on separate rows
#' summary(fit, varlist = c("x1", "x2"), sepline = TRUE,
#'         digits = 4, list = FALSE, add.info = FALSE)
#'
#' # Summarise average marginal effects
#' ame <- effects.fmlogit(fit, marg.type = "aveacr", se = TRUE, R = 200)
#' summary(ame)
#' summary(ame, varlist = "x1", digits = 4, list = FALSE)
#'
#' # Summarise effects on a valued aggregate
#' aggregate <- wtp(ame, wtp.vec = c(0, 10, 20))
#' summary(aggregate)
#' summary(aggregate, sepline = TRUE, digits = 4)
#'
#' # Compare coefficient inference without changing the fit
#' hc <- summary(fit, se = "HC")
#' attr(hc, "vcov.full")
#' attr(hc, "tables")
summary.fmlogit <- function(object, varlist = NULL, sepline = FALSE, digits = 3,
                            add.info = TRUE, list = TRUE,
                            sigcode = c(0.1, 0.05, 0.01, 0.001), print = FALSE,
                            se = NULL, cluster = NULL, R = 1000, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive(), ...) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit object.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (!is.null(se) || !is.null(cluster) || !missing(R) || !missing(seed) ||
      !missing(parallel) || !missing(ncpus) || !is.null(cl)) {
    object <- modelInference(object, se = se, cluster = cluster, R = R, seed = seed,
                             parallel = parallel, ncpus = ncpus, cl = cl,
                             progress = progress)
  }
  ynames <- names(object$estimates)
  xnames <- rownames(object$estimates[[1L]])
  if (length(varlist) == 0) varlist <- xnames
  var.col.no <- match(varlist, xnames)
  if (anyNA(var.col.no)) warning("Some requested covariates were not found and have been omitted.")
  var.col.no <- var.col.no[!is.na(var.col.no)]
  J <- object$count[3]
  n.vars <- length(var.col.no)
  if (n.vars == 0L) stop("No matching variables in 'varlist'.")
  varlist <- xnames[var.col.no]
  est <- se.mat <- p.values <- matrix(NA_real_, nrow = n.vars, ncol = J-1L,
                                      dimnames = list(varlist, ynames))
  for (j in seq.int(2L, J)) {
    tab <- object$estimates[[j-1L]][var.col.no, , drop = FALSE]
    est[, j-1L] <- tab[, 1L]
    se.mat[, j-1L] <- tab[, 2L]
    p.values[, j-1L] <- tab[, 4L]
  }
  store.mat <- formatSummary(est, se.mat, p.values, sepline, digits, sigcode)
  if (sepline) rownames(store.mat)[seq.int(2L, 2L*n.vars, by = 2L)] <- " "
  sig.print <- paste("Significance code: ",
                     paste0(sigcode, " ", asterisk(sigcode*0.99999999, sigcode), collapse = "  "))
  if (add.info) {
    nc <- paste("N=", object$count[1], sep = "")
    llf <- paste("quasi-log-likelihood=", round(object$likelihood, digits = 2), sep = "")
    bl <- paste("Baseline outcome:", object$baseline)
  }
  if (list) {
    outlist <- list(estimates = store.mat)
    if (add.info) {
      outlist$N <- nc
      outlist$llf <- llf
      outlist$baseline <- bl
      outlist$sigcode <- sig.print
    }
    outlist$se.method <- summaryInference(object)$method
    outlist$inference <- summaryInference(object)
    outlist <- summaryMetadata(outlist, object,
                               tables = lapply(object$estimates, function(tab) {
                                 tab[var.col.no, , drop = FALSE]
                               }))
    if (print) print(outlist)
    return(outlist)
  } else {
    if (add.info) {
      info <- matrix(ncol = J-1, nrow = 4)
      info[, 1] <- c(nc, llf, bl, sig.print)
      store.mat <- rbind(store.mat, info)
    }
    out <- summaryMetadata(as.data.frame(store.mat), object,
                            tables = lapply(object$estimates, function(tab) {
                              tab[var.col.no, , drop = FALSE]
                            }))
    if (print) print(out)
    return(out)
  }
}

#' @rdname summary.fmlogit
#' @export summary.fmlogit.margins
#' @exportS3Method

summary.fmlogit.margins <- function(object, varlist = NULL, sepline = FALSE,
                                    digits = 3, add.info = TRUE, list = TRUE,
                                    sigcode = c(0.05, 0.01, 0.001),
                                    print = FALSE, se = NULL, cluster = NULL,
                                    R = 1000, seed = 1,
                                    parallel = c("no", "multicore", "snow"),
                                    ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                                    progress = interactive(), ...) {
  if (!inherits(object, "fmlogit.margins")) stop("'object' must be an fmlogit.margins object.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (!is.null(se) || !is.null(cluster) || !missing(R) || !missing(seed) ||
      !missing(parallel) || !missing(ncpus) || !is.null(cl)) {
    if (is.null(object$model) || is.null(object$specification)) {
      stop("Inference overrides require a saved model and specification; ",
           "recompute this margins object with effects.fmlogit().")
    }
    if (is.null(se)) {
      se <- object$se.method
      if (is.null(se)) se <- if (!is.null(object$ztable)) "KR" else FALSE
      if (identical(se, "none")) se <- FALSE
      if (!is.null(cluster) && (identical(se, "HC") || identical(se, FALSE))) se <- "CR"
    }
    override <- list(se = se, cluster = cluster, R = R, seed = seed,
                      parallel = parallel, ncpus = ncpus, cl = cl, progress = progress)
    object <- do.call(effects.fmlogit,
                      c(list(object = object$model), object$specification, override))
  }
  ynames <- rownames(object$effects)
  xnames <- colnames(object$effects)
  if (length(varlist) == 0) varlist <- xnames
  var.col.no <- match(varlist, xnames)
  if (anyNA(var.col.no)) warning("Some requested covariates were not found and have been omitted.")
  var.col.no <- var.col.no[!is.na(var.col.no)]
  J <- length(ynames)
  n.vars <- length(var.col.no)
  if (n.vars == 0L) stop("No matching variables in 'varlist'.")
  varlist <- xnames[var.col.no]

  est <- t(object$effects[, var.col.no, drop = FALSE])
  se.mat <- p.values <- NULL
  if (!is.null(object$ztable) || !is.null(object[["se"]])) {
    se.mat <- p.values <- matrix(NA_real_, nrow = n.vars, ncol = J,
                                 dimnames = list(varlist, ynames))
    for (k in seq_len(n.vars)) {
      tab <- if (is.null(object$ztable)) {
        waldTable(object$effects[, var.col.no[k]], object[["se"]][, var.col.no[k]])
      } else object$ztable[[var.col.no[k]]]
      se.mat[k, ] <- tab[, 2L]
      p.values[k, ] <- tab[, 4L]
    }
  }
  store.mat <- formatSummary(est, se.mat, p.values, sepline, digits, sigcode)
  sig.print <- paste("Significance code: ",
                     paste0(sigcode, " ", asterisk(sigcode*0.99999999, sigcode), collapse = "  "))
  if (add.info) {
    expl <- object$expl
  }
  if (list) {
    outlist <- list(estimates = store.mat)
    if (add.info) {
      outlist$expl <- expl
      outlist$sigcode <- sig.print
    }
    outlist$se.method <- summaryInference(object)$method
    outlist$inference <- summaryInference(object)
    tables <- summaryMarginTables(object, var.col.no)
    outlist <- summaryMetadata(outlist, object, tables = tables)
    if (print) print(outlist)
    return(outlist)
  } else {
    if (add.info) {
      info <- matrix(ncol = J, nrow = 2)
      info[, 1] <- c(expl, sig.print)
      store.mat <- rbind(store.mat, info)
    }
    tables <- summaryMarginTables(object, var.col.no)
    out <- summaryMetadata(as.data.frame(store.mat), object, tables = tables)
    if (print) print(out)
    return(out)
  }
}

#' @rdname summary.fmlogit
#' @export summary.fmlogit.wtp
#' @exportS3Method

summary.fmlogit.wtp <- function(object, varlist = NULL, sepline = FALSE,
                                digits = 3, sigcode = c(0.05, 0.01, 0.001),
                                print = FALSE, ...) {
  if (!inherits(object, "fmlogit.wtp")) stop("'object' must be an fmlogit.wtp object.")
  has.se <- identical(colnames(object$wtp), c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  xnames <- if (has.se) rownames(object$wtp) else colnames(object$wtp)
  if (length(varlist) == 0) varlist <- xnames
  var.col.no <- match(varlist, xnames)
  if (anyNA(var.col.no)) warning("Some requested covariates were not found and have been omitted.")
  var.col.no <- var.col.no[!is.na(var.col.no)]
  n.vars <- length(var.col.no)
  if (n.vars == 0L) stop("No matching variables in 'varlist'.")
  varlist <- xnames[var.col.no]
  if (!has.se) {
    store.mat <- object$wtp[, var.col.no, drop = FALSE]
    store.mat <- summaryMetadata(store.mat, object, tables = store.mat)
    if (print) print(store.mat)
    return(store.mat)
  }
  sig.print <- paste("Significance code: ",
                     paste0(sigcode, " ", asterisk(sigcode*0.99999999, sigcode), collapse = "  "))
  tab <- object$wtp[var.col.no, , drop = FALSE]
  est <- matrix(tab[, 1L], ncol = 1L, dimnames = list(varlist, NULL))
  se.mat <- matrix(tab[, 2L], ncol = 1L)
  p.values <- matrix(tab[, 4L], ncol = 1L)
  store.mat <- formatSummary(est, se.mat, p.values, sepline, digits, sigcode)
  if (!sepline) {
    store.mat <- as.data.frame(store.mat)
    colnames(store.mat) <- NULL
  } else {
    store.mat <- stats::setNames(as.vector(store.mat), rownames(store.mat))
  }
  store.mat <- summaryMetadata(store.mat, object, tables = tab)
  if (print) {
    print(store.mat)
    print(sig.print)
  }
  return(store.mat)
}

# Keep inference details compact while making numeric results available for reuse.
summaryInference <- function(object) {
  method <- object$se.method
  if (is.null(method)) {
    method <- if (inherits(object, "fmlogit")) {
      if (is.null(object$cluster)) "HC" else "CR"
    } else if (!is.null(object$ztable) || !is.null(object[["se"]]) ||
               identical(colnames(object$wtp),
                         c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))) {
      "KR"
    } else "none"
  }
  info <- list(method = method)
  if (!is.null(object$coefficient.se.method)) {
    info$coefficient.method <- object$coefficient.se.method
  }
  n.clusters <- object$n.clusters
  if (is.null(n.clusters)) n.clusters <- object$model$n.clusters
  if (!is.null(n.clusters)) info$clusters <- n.clusters
  if (!is.null(object$R) && object$R > 0) info$R <- object$R
  bootstrap <- object$bootstrap
  if (is.null(bootstrap)) bootstrap <- object$model$bootstrap
  if (identical(method, "boot") && !is.null(bootstrap)) {
    info$replications <- nrow(bootstrap$estimates)
    if (!is.null(bootstrap$success)) {
      info$attempted <- length(bootstrap$success)
      info$failed <- sum(!bootstrap$success)
    }
  }
  info
}

summaryMetadata <- function(out, object, tables) {
  attr(out, "se.method") <- summaryInference(object)$method
  attr(out, "inference") <- summaryInference(object)
  attr(out, "tables") <- tables
  attr(out, "vcov.full") <- object$vcov.full
  attr(out, "cov.list") <- object$cov.list
  bootstrap <- object$bootstrap
  if (is.null(bootstrap)) bootstrap <- object$model$bootstrap
  attr(out, "bootstrap") <- bootstrap
  if (inherits(object, c("fmlogit", "fmlogit.margins"))) {
    class(out) <- c("summary.fmlogit", class(out))
  }
  out
}

summaryMarginTables <- function(object, var.col.no) {
  if (!is.null(object$ztable)) return(object$ztable[var.col.no])
  if (is.null(object[["se"]])) return(t(object$effects[, var.col.no, drop = FALSE]))
  tables <- lapply(var.col.no, function(k) waldTable(object$effects[, k], object[["se"]][, k]))
  stats::setNames(tables, colnames(object$effects)[var.col.no])
}

#' @rdname summary.fmlogit
#' @param x A summary table returned by a fitted-model or margins summary.
#' @export
print.summary.fmlogit <- function(x, ...) {
  out <- x
  for (field in c("vcov.full", "cov.list", "tables", "bootstrap")) attr(out, field) <- NULL
  class(out) <- setdiff(class(out), "summary.fmlogit")
  if (is.list(out) && !is.data.frame(out)) {
    attr(out, "se.method") <- attr(out, "inference") <- NULL
  }
  base::print(out, ...)
  invisible(x)
}

# Format variables in rows and outcomes in columns, keeping p-values unrounded.
formatSummary <- function(est, se.mat, p.values, sepline, digits, sigcode) {
  est <- signif(est, digits = digits)
  if (is.null(se.mat)) return(est)

  stars <- matrix(asterisk(p.values, sigcode), nrow = nrow(est), ncol = ncol(est))
  se.text <- matrix(paste0("(", signif(se.mat, digits = digits), ")"),
                    nrow = nrow(est), ncol = ncol(est))
  if (!sepline) {
    return(matrix(paste0(est, se.text, stars), nrow = nrow(est), ncol = ncol(est),
                  dimnames = dimnames(est)))
  }

  n.vars <- nrow(est)
  store.mat <- matrix("", nrow = 2L*n.vars, ncol = ncol(est),
                      dimnames = list(rep("", 2L*n.vars), colnames(est)))
  for (k in seq_len(n.vars)) {
    store.mat[2L*k-1L, ] <- paste0(est[k, ], stars[k, ])
    store.mat[2L*k, ] <- se.text[k, ]
    rownames(store.mat)[2L*k-1L] <- rownames(est)[k]
  }
  store.mat
}
