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
#' @param sepline Show estimates and their standard errors on separate rows
#'   in the formatted table?
#' @param digits Number of significant digits for printing and formatted
#'   tables; defaults to four for bootstrap inference and three otherwise.
#'   Unformatted numeric results retain their precision.
#' @param add.info Include details of the sample, baseline, or reported effects?
#' @param list Return a structured summary instead of the formatted
#'   data frame? Used by fitted-model and margins summaries.
#' @param sigcode Decreasing p-value thresholds for significance symbols in
#'   formatted tables. Printed model summaries use the usual R codes.
#' @param print Also print the returned table?
#' @param se Inference method to use instead of the stored method. Fitted-model
#'   summaries accept \code{"HC1"}, \code{"CR1"}, or \code{"boot"}; margins
#'   summaries also accept \code{"KR1"}, \code{TRUE}, or \code{FALSE}.
#'   The options \code{"HC0"}, \code{"CR0"}, and \code{"KR0"} omit
#'   finite-sample adjustments.
#'   The default, \code{NULL}, uses saved bootstrap refits for a fitted model
#'   when available and retains the stored inference otherwise.
#' @param cluster Optional cluster identifiers for replacement inference.
#' @param R Number of bootstrap replications or Krinsky-Robb draws.
#' @param seed Integer simulation seed, or \code{NULL} to use the current RNG state.
#' @param parallel Bootstrap parallelisation method: \code{"no"},
#'   \code{"multicore"}, or \code{"snow"}.
#' @param ncpus Number of processes for bootstrap parallelisation.
#' @param cl Optional cluster for \code{parallel = "snow"}.
#' @param progress Show percentage progress when bootstrap work is requested?
#'   Defaults to \code{interactive()}; use \code{TRUE} in scripts or
#'   \code{FALSE} to suppress the bars. This argument alone leaves the default inference in place.
#' @param level Confidence level for two-sided bootstrap percentile intervals;
#'   defaults to \code{0.95}. Must lie strictly between zero and one.
#' @param ... Further arguments passed to the corresponding table-printing
#'   function by print methods; unused by the summary methods.
#' @return For fitted models, a structured summary containing a stacked numeric
#'   coefficient table in \code{coefficients}, per-outcome numeric \code{tables},
#'   a \code{response} diagnostics table, and optimisation and inference metadata.
#'   It also includes \code{deviance}, \code{null.deviance}, \code{df.residual},
#'   \code{df.null}, \code{aic}, \code{nobs}, and \code{timings}. The \code{estimates}
#'   field contains a formatted table, and
#'   \code{list = FALSE} returns the formatted data frame.
#'   For margins, an object of class \code{summary.fmlogit.margins} with a
#'   long data frame in \code{table},
#'   retaining numeric estimates and, when computed, SEs, z statistics and
#'   p-values. It also contains \code{description}, \code{nobs}, the evaluation
#'   profile in \code{at}, discrete-change endpoints in \code{contrasts},
#'   unformatted numeric \code{tables}, and \code{timings}. The \code{estimates}
#'   field and \code{list = FALSE} provide formatted tables.
#'   For aggregates without SEs, a matrix of point estimates; with SEs, a
#'   data frame or, when \code{sepline = TRUE}, a character vector. These
#'   formats are retained, with class \code{summary.fmlogit.wtp} and compact
#'   display metadata in attributes.
#'   Fitted-model and margins lists also contain \code{se.method} and compact
#'   \code{inference} metadata. All returned tables carry attributes
#'   \code{se.method}, \code{inference}, \code{tables} (unformatted numeric
#'   estimates), \code{timings}, and, where available, \code{vcov.full} and
#'   \code{bootstrap}.
#'
#' @details These methods summarise objects of three classes:
#' \code{fmlogit}, \code{fmlogit.margins}, and \code{fmlogit.wtp}.
#'
#' Fitted-model summaries print a numeric coefficient table with rows labelled by
#' non-baseline outcome and covariate. Columns contain estimates, standard
#' errors, z statistics, and two-sided normal p-values from the selected
#' inference method, accompanied by significance symbols.
#' The baseline coefficients are fixed at zero and are not tested.
#' The intercept remains the first design column unless
#' \code{varlist} requests another output order. Partial-effect tables include
#' the baseline outcome: its share can change even though its coefficients
#' are zero.
#'
#' Margins and their summaries print the same compact table. A full sentence
#' first describes whether effects are averaged over observations or evaluated
#' at the mean or a supplied profile. For effects at a profile, its covariate
#' values are shown; discrete changes also show their endpoints. The table
#' contains one row per covariate and outcome, with separate columns for the
#' term, outcome and estimate, followed by SE, z statistic and p-value when
#' available. Numeric fields retain their precision; rounding affects only
#' the display and the formatted tables.
#' The SE method is stated separately: analytical delta-method inference
#' identifies the coefficient covariance, Krinsky-Robb inference also gives
#' the number of draws, and bootstrap inference reports the refits used.
#' Cluster counts and failed bootstrap refits are shown where applicable.
#'
#' Bootstrap tables show the original estimate, the mean and standard deviation
#' of the successful bootstrap estimates, z statistics, two-sided normal
#' p-values, and Efron percentile confidence limits. With \code{level = 0.95},
#' the limits are the 2.5th and 97.5th percentiles. The original estimate remains
#' the point estimate; the bootstrap mean is reported separately. Bootstrap
#' means, SEs and quantiles give equal weight to successful replications.
#' The z statistic divides the original estimate by its bootstrap SE, and its
#' p-value uses the normal approximation. These tests are separate from the
#' percentile intervals. The saved coefficient or effect draws are reused
#' when the confidence level or printing precision changes.
#' The expanded numeric table is in \code{coefficients} for model summaries,
#' \code{table} for margins, and \code{attr(result, "summary")$table} for
#' valued aggregates. The \code{tables} field and attribute retain the original
#' numeric estimates, SEs and Wald tests.
#'
#' Valued aggregates use the same presentation, with one row per covariate.
#' The explanation describes the effect on the valued aggregate, and the
#' supplied outcome values are shown separately. Numeric results remain
#' available through \code{attr(result, "tables")}; attributes also retain
#' the description, supplied values, profile, contrasts and inference details.
#' Printing the aggregate object directly gives the same compact display.
#'
#' Fitted-model summaries use saved bootstrap refits by default when available.
#' Other summaries default to the inference stored in the input object.
#' Coefficient summaries can select HC1, cluster-robust CR1, or bootstrap
#' inference. Margins summaries propagate these covariance choices by the
#' analytical delta method; KR1 instead simulates from the corresponding
#' HC1 or CR1 coefficient covariance.
#' Aggregate SEs use the joint covariance of outcome effects from the
#' selected method.
#' Supplying inference arguments returns a new summary without changing the
#' input object. Margins overrides require the saved model and effect
#' specification in margins objects. Fit with \code{boot = TRUE} to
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
#' Mullahy's tables use Hansen C2 bootstrap intervals. Bootstrap summaries here
#' report Efron percentile intervals alongside SEs and normal Wald inference.
#' Significance symbols in coefficient and compact tables follow the stored
#' two-sided normal p-values.
#' Fitted-model summaries report the maximised quasi-log-likelihood, rather
#' than a likelihood for a fully specified distribution.
#'
#' The fitted-model print method shows a pseudo formula under \code{Call},
#' describing the processed design, including \code{(Intercept)} and factor
#' columns. It then prints the numeric coefficients for all outcomes,
#' including the all-zero baseline column. The original function call is saved
#' separately in the fitted object. An asterisk marks the baseline outcome
#' in the pseudo formula.
#'
#' Fitted-model summaries compare the observed and fitted mean share for each
#' outcome, report response-scale RMSE, and describe observations at the zero
#' and one endpoints. These weighted, in-sample summaries describe fit in the
#' spirit of \insertCite{mullahy2015multivariate;textual}{fmlogit}; they are
#' neither cross-validation results nor formal specification tests.
#' The residual quasi-deviance measures discrepancy from the observed shares:
#' \deqn{D = 2\sum_i a_i\sum_j y_{ij}\log(y_{ij}/\hat p_{ij}),}
#' with zero terms omitted. The null model replaces fitted shares by their
#' weighted observed means. These are descriptive discrepancies, not
#' likelihood-ratio tests. The quasi-log-likelihood retains the original weight
#' scale; null and residual deviances use relative weights normalised to mean one
#' among retained observations with positive weights. They therefore do not
#' change when all input weights are rescaled. The displayed deviance degrees
#' of freedom count \eqn{J-1} response dimensions per retained positive-weight
#' row under an independence convention; they are descriptive and do not
#' adjust for clustering. The joint Wald test of all non-intercept coefficients
#' uses the selected covariance, and is unavailable if its slope block is
#' numerically rank deficient. AIC is calculated as
#' \eqn{-2Q(\hat\theta) + 2K(J-1)}, where \eqn{Q} is the maximised
#' quasi-log-likelihood on the original weight scale. It is returned as a
#' numeric descriptive criterion; it does not arise from a full distributional
#' likelihood and changes when the input weights are rescaled.
#' Optimisation details report the \code{maxLik} method,
#' iteration count, convergence code, and message.
#'
#' The \code{timings} vector stores elapsed seconds at full precision. Summaries
#' print optimisation, bootstrap and Krinsky-Robb simulation times on one line,
#' to two decimal places. Timings use \code{Sys.time()} and measure wall-clock
#' time, including elapsed parallel work rather than the sum of worker CPU
#' times. Data preparation, starting values and analytical covariance calculations
#' are outside these timings. Saved bootstrap refits retain their original
#' elapsed time; bootstrap-effect timing also includes evaluation of those
#' refits. Counts on the timing line include all attempted bootstrap replications,
#' while bootstrap tables use successful replications only. Timings vary with
#' the machine and current workload.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' x <- data.frame(income = seq(-1, 1, length.out = 30))
#' y <- cbind(base = 0.3 + 0.05*x$income,
#'            other = 0.7 - 0.05*x$income)
#' fit <- fmlogit(y, x, method = "NR")
#' summary(fit)
#' margins <- effects.fmlogit(fit)
#' summary(margins, list = FALSE)
#' summary(wtp(margins, wtp.vec = c(0, 100)))
#' @rdname summary.fmlogit
#' @export summary.fmlogit
#' @exportS3Method
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#'
#' # Structured coefficient summary and numeric results
#' summary(fit)
#' summary(fit)$coefficients
#' summary(fit)$tables
#'
#' # Selected covariates, with standard errors on separate rows
#' summary(fit, varlist = c("x1", "x2"), sepline = TRUE,
#'         digits = 4, list = FALSE, add.info = FALSE)
#'
#' # Summarise average marginal effects
#' ame <- effects.fmlogit(fit, marg.type = "aveacr", se = TRUE)
#' summary(ame)
#' summary(ame)$table
#' summary(ame, varlist = "x1", digits = 4, list = FALSE)
#'
#' # Summarise effects on a valued aggregate
#' aggregate <- wtp(ame, wtp.vec = c(0, 10, 20))
#' summary(aggregate)
#' summary(aggregate, sepline = TRUE, digits = 4)
#'
#' # Compare coefficient inference without changing the fit
#' hc <- summary(fit, se = "HC1")
#' attr(hc, "vcov.full")
#' attr(hc, "tables")
summary.fmlogit <- function(object, varlist = NULL, sepline = FALSE, digits = 3,
                            add.info = TRUE, list = TRUE,
                            sigcode = c(0.1, 0.05, 0.01, 0.001), print = FALSE,
                            se = NULL, cluster = NULL, R = 1000, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive(), level = 0.95, ...) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit object.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (is.null(se) && !is.null(object[["bootstrap"]])) se <- "boot"
  if (!is.null(se) || !is.null(cluster) || !missing(R) || !missing(seed) ||
      !missing(parallel) || !missing(ncpus) || !is.null(cl)) {
    object <- modelInference(object, se = se, cluster = cluster, R = R, seed = seed,
                             parallel = parallel, ncpus = ncpus, cl = cl,
                             progress = progress)
  }
  if (missing(digits) && identical(object$se.method, "boot")) digits <- 4L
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
  tables <- lapply(object$estimates, function(tab) tab[var.col.no, , drop = FALSE])
  if (list) {
    coefficients <- do.call(rbind, tables)
    rownames(coefficients) <- paste(rep(ynames, each = n.vars),
                                    rep(varlist, times = J-1L), sep = ":")
    if (identical(object$se.method, "boot")) {
      columns <- unlist(lapply(seq_len(J-1L), function(j) {
        var.col.no + (j-1L)*length(xnames)
      }), use.names = FALSE)
      coefficients <- bootstrapTable(coefficients,
        object$bootstrap$estimates[, columns, drop = FALSE], level)
    }
    optimiser <- object$optimiser
    if (is.null(optimiser)) {
      optimiser <- list(type = object$fit.control$method, iterations = NA,
                         code = object$conv.code, message = object$convergence)
    }
    out <- c(list(call = object$call, formula.text = modelFormula(object$y, object$x),
                   coefficients = coefficients, tables = tables, estimates = store.mat,
                   baseline = object$baseline, likelihood = object$likelihood,
                   se.method = summaryInference(object)$method,
                   inference = summaryInference(object), timings = object$timings,
                   level = level, maximType = optimiser$type, iterations = optimiser$iterations,
                   returnCode = optimiser$code, returnMessage = optimiser$message,
                   digits = digits, add.info = add.info), modelFitStatistics(object))
    if (add.info) {
      out$N <- nc
      out$llf <- llf
      out$sigcode <- sig.print
    }
  } else {
    if (add.info) {
      info <- matrix(ncol = J-1L, nrow = 4L)
      info[, 1L] <- c(nc, llf, bl, sig.print)
      store.mat <- rbind(store.mat, info)
    }
    out <- as.data.frame(store.mat)
  }
  out <- summaryMetadata(out, object, tables = tables)
  if (print) print(out)
  out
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
                                    progress = interactive(), level = 0.95, ...) {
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
      if (!is.null(se)) se <- switch(se, HC = "HC0", CR = "CR0", KR = "KR0", se)
      if (is.null(se)) se <- if (!is.null(object$ztable)) "KR0" else FALSE
      if (identical(se, "none")) se <- FALSE
      if (!is.null(cluster)) {
        if (se %in% c("HC0", "HC1")) se <- paste0("CR", substr(se, 3L, 3L))
        if (identical(se, FALSE)) se <- "CR1"
      }
    }
    override <- list(se = se, cluster = cluster, R = R, seed = seed,
                      parallel = parallel, ncpus = ncpus, cl = cl, progress = progress)
    object <- do.call(effects.fmlogit,
                      c(list(object = object$model), object$specification, override))
  }
  if (missing(digits) && identical(object$se.method, "boot")) digits <- 4L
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
  tables <- summaryMarginTables(object, var.col.no)
  if (list) {
    tab <- if (is.null(se.mat)) {
      matrix(as.vector(object$effects[, var.col.no, drop = FALSE]), ncol = 1L,
              dimnames = list(NULL, "Estimate"))
    } else do.call(rbind, tables)
    if (identical(object$se.method, "boot")) {
      columns <- unlist(lapply(var.col.no, function(k) seq_len(J) + (k-1L)*J),
                          use.names = FALSE)
      tab <- bootstrapTable(tab, object$bootstrap.estimates[, columns, drop = FALSE], level)
    }
    tab <- data.frame(Term = rep(varlist, each = J),
                       Outcome = rep(ynames, times = n.vars), tab,
                       row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
    out <- c(list(estimates = store.mat, table = tab, tables = tables,
                   digits = digits, add.info = add.info, level = level,
                   timings = object$timings), marginSpecification(object, varlist))
    if (add.info) {
      out$expl <- expl
      out$sigcode <- sig.print
    }
    out$se.method <- summaryInference(object)$method
    out$inference <- summaryInference(object)
    out <- summaryMetadata(out, object, tables = tables)
    class(out) <- c("summary.fmlogit.margins", class(out))
  } else {
    if (add.info) {
      info <- matrix(ncol = J, nrow = 2L)
      info[, 1L] <- c(expl, sig.print)
      store.mat <- rbind(store.mat, info)
    }
    out <- summaryMetadata(as.data.frame(store.mat), object, tables = tables)
  }
  if (print) print(out)
  out
}

#' @rdname summary.fmlogit
#' @export summary.fmlogit.wtp
#' @exportS3Method

summary.fmlogit.wtp <- function(object, varlist = NULL, sepline = FALSE,
                                digits = 3, sigcode = c(0.05, 0.01, 0.001),
                                print = FALSE, level = 0.95, ...) {
  if (!inherits(object, "fmlogit.wtp")) stop("'object' must be an fmlogit.wtp object.")
  if (missing(digits) && identical(object$se.method, "boot")) digits <- 4L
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
    tab <- store.mat <- object$wtp[, var.col.no, drop = FALSE]
    numeric.table <- matrix(as.vector(tab), ncol = 1L, dimnames = list(NULL, "Estimate"))
  } else {
    tab <- object$wtp[var.col.no, , drop = FALSE]
    numeric.table <- if (identical(object$se.method, "boot")) {
      bootstrapTable(tab, object$bootstrap.estimates[, var.col.no, drop = FALSE], level)
    } else tab
    est <- matrix(tab[, 1L], ncol = 1L, dimnames = list(varlist, NULL))
    se.mat <- matrix(tab[, 2L], ncol = 1L)
    p.values <- matrix(tab[, 4L], ncol = 1L)
    store.mat <- formatSummary(est, se.mat, p.values, sepline, digits, sigcode)
    if (!sepline) {
      store.mat <- as.data.frame(store.mat)
      colnames(store.mat) <- NULL
    } else store.mat <- stats::setNames(as.vector(store.mat), rownames(store.mat))
  }
  store.mat <- summaryMetadata(store.mat, object, tables = tab)
  description <- object$description
  if (is.null(description)) description <- "The table reports effects on the valued aggregate."
  contrasts <- object$contrasts
  if (!is.null(contrasts)) contrasts <- contrasts[varlist, , drop = FALSE]
  attr(store.mat, "summary") <- list(
    table = data.frame(Term = varlist, numeric.table, row.names = NULL,
                        check.names = FALSE, stringsAsFactors = FALSE),
    description = description, at = object$at, contrasts = contrasts,
    values = object$values, inference = summaryInference(object),
    timings = object$timings, level = level, digits = digits, add.info = TRUE)
  class(store.mat) <- c("summary.fmlogit.wtp", class(store.mat))
  if (print) print(store.mat)
  store.mat
}

# Keep inference details compact while making numeric results available for reuse.
summaryInference <- function(object) {
  if (inherits(object, "fmlogit.wtp") && !is.null(object$inference)) return(object$inference)
  method <- object$se.method
  if (!is.null(method)) method <- switch(method, HC = "HC0", CR = "CR0", method)
  if (is.null(method)) {
    method <- if (inherits(object, "fmlogit")) {
      if (is.null(object$cluster)) "HC0" else "CR0"
    } else if (!is.null(object$ztable) || !is.null(object[["se"]]) ||
               identical(colnames(object$wtp),
                         c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))) {
      "KR0"
    } else "none"
  }
  info <- list(method = method)
  if (!is.null(object$coefficient.se.method)) {
    coefficient.method <- object$coefficient.se.method
    info$coefficient.method <- switch(coefficient.method, HC = "HC0", CR = "CR0", coefficient.method)
  }
  n.clusters <- object$n.clusters
  if (is.null(n.clusters)) n.clusters <- object$model$n.clusters
  if (!is.null(n.clusters)) info$clusters <- n.clusters
  if (!is.null(object$R) && object$R > 0) info$R <- object$R
  bootstrap <- object[["bootstrap"]]
  if (is.null(bootstrap)) bootstrap <- object$model[["bootstrap"]]
  if (!is.null(bootstrap)) {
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
  bootstrap <- object[["bootstrap"]]
  if (is.null(bootstrap)) bootstrap <- object$model[["bootstrap"]]
  attr(out, "bootstrap") <- bootstrap
  attr(out, "timings") <- object$timings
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
#' @param x A fitted-model or margins summary.
#' @param signif.stars Show the usual significance symbols? Analytical model
#'   summaries follow the R option; bootstrap and effect summaries default to
#'   \code{FALSE}.
#' @export
print.summary.fmlogit <- function(x, digits = NULL,
                                  signif.stars = getOption("show.signif.stars"), ...) {
  if (identical(x$se.method, "boot") && missing(signif.stars)) signif.stars <- FALSE
  if (is.null(digits)) {
    digits <- if (is.data.frame(x) || is.null(x$coefficients)) {
      getOption("digits")
    } else x$digits
  }
  # Compact data frames and older summaries retain their table layout.
  if (is.data.frame(x) || is.null(x$coefficients)) {
    out <- x
    for (field in c("vcov.full", "cov.list", "tables", "bootstrap")) attr(out, field) <- NULL
    class(out) <- setdiff(class(out), "summary.fmlogit")
    if (is.list(out) && !is.data.frame(out)) {
      attr(out, "se.method") <- attr(out, "inference") <- NULL
    }
    base::print(out, digits = digits, ...)
    return(invisible(x))
  }

  cat("\nCall:\n", x$formula.text, "\n", sep = "")
  cat("\nBaseline: ", x$baseline, " (coefficients fixed at zero)\n", sep = "")
  printInference(x$inference)
  cat("\nCoefficients:\n")
  if (identical(x$se.method, "boot")) {
    tab <- data.frame(Term = rownames(x$coefficients), x$coefficients,
                       row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
    printEstimates(tab, digits = digits, signif.stars = signif.stars, ...)
  } else stats::printCoefmat(x$coefficients, digits = digits, signif.stars = signif.stars, ...)

  if (x$add.info) {
    cat("\nIn-sample share diagnostics:\n")
    print.default(x$response, digits = digits)
    cat("\nObservations: ", x$nobs, "; free parameters: ", x$rank, "\n", sep = "")
    if (x$n.positive < x$nobs) cat("Positive-weight observations:", x$n.positive, "\n")
    cat("Quasi-log-likelihood:", format(x$likelihood, digits = digits), "\n")
    if (x$wald$parameter > 0L) {
      if (is.na(x$wald$statistic)) {
        cat("Joint Wald test of slopes: unavailable with this covariance\n")
      } else {
        cat("Joint Wald test of slopes: chi-squared = ",
            format(x$wald$statistic, digits = digits), " on ", x$wald$parameter,
            " df, p-value = ", format.pval(x$wald$p.value, digits = digits), "\n", sep = "")
      }
    }
    deviance <- format(c(x$null.deviance, x$deviance), digits = digits)
    df <- format(c(x$df.null, x$df.residual))
    cat("\n    Null quasi-deviance: ", deviance[1L],
        " on ", df[1L], " degrees of freedom\n", sep = "")
    cat("Residual quasi-deviance: ", deviance[2L],
        " on ", df[2L], " degrees of freedom\n", sep = "")
    cat("AIC:", format(x$aic, digits = digits), "\n")
    cat("\nOptimiser: ", x$maximType, "\nIterations: ", x$iterations,
        "\nConvergence code: ", x$returnCode, "\nMessage: ", x$returnMessage, "\n", sep = "")
    cat("\n")
    printTimings(x$timings, x$inference)
  }
  cat("\n")
  invisible(x)
}

#' @rdname summary.fmlogit
#' @export
print.summary.fmlogit.margins <- function(x, digits = x$digits, signif.stars = FALSE, ...) {
  printEffects(x, digits = digits, signif.stars = signif.stars, ...)
  invisible(x)
}

#' @rdname summary.fmlogit
#' @export
print.summary.fmlogit.wtp <- function(x, digits = attr(x, "summary")$digits,
                                      signif.stars = FALSE, ...) {
  printEffects(attr(x, "summary"), digits = digits, signif.stars = signif.stars, ...)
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
