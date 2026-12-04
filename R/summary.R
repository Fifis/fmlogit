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
#'   Defaults to all available covariates. For margins and valued effects,
#'   a covariate name selects it across profiles and groups, and a displayed
#'   label selects a single result. Unrecognised names are omitted with a warning.
#' @param digits Number of significant digits for printing. Defaults to four
#'   for bootstrap inference and three otherwise. Numeric results retain their
#'   full precision.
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
#' @return Each method returns a list with numeric results and inference details.
#'   A \code{summary.fmlogit} has a coefficient matrix in \code{coefficients},
#'   per-outcome matrices in \code{tables}, and share diagnostics in \code{response}.
#'   It also includes the quasi-deviances, degrees of freedom, AIC, observation
#'   count and optimiser details.
#'   A \code{summary.fmlogit.margins} has a data frame in \code{table}, with one
#'   row per covariate and outcome, and the results by covariate in \code{tables}.
#'   A \code{summary.fmlogit.wtp} has a data frame in \code{table}, with one row
#'   per covariate, and the supplied outcome \code{values}.
#'   Effect summaries describe how the effects were evaluated in \code{description},
#'   including the profile in \code{at} or discrete endpoints in \code{contrasts}
#'   where applicable.
#'   All summaries contain \code{se.method}, \code{inference}, and \code{timings}.
#'   Attributes retain these fields, the underlying numeric \code{tables} and,
#'   where available, \code{vcov.full}, \code{cov.list} and \code{bootstrap}.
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
#' available. Rounding and significance symbols are applied when printing.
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
#' and in \code{table} for margins and valued aggregates. The \code{tables}
#' attribute retains the original numeric estimates, SEs and Wald tests.
#'
#' Valued aggregates use the same presentation, with one row per covariate.
#' The explanation describes the effect on the valued aggregate, and the
#' supplied outcome values are shown separately.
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
#' summary(margins)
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
#' # Show selected covariates to four significant digits
#' summary(fit, varlist = c("x1", "x2"), digits = 4)
#'
#' # Summarise average marginal effects
#' ame <- effects.fmlogit(fit, marg.type = "aveacr", se = TRUE)
#' summary(ame)
#' summary(ame)$table
#' summary(ame, varlist = "x1", digits = 4)
#'
#' # Summarise effects on a valued aggregate
#' aggregate <- wtp(ame, wtp.vec = c(0, 10, 20))
#' summary(aggregate)
#' summary(aggregate)$table
#'
#' # Compare coefficient inference without changing the fit
#' hc <- summary(fit, se = "HC1")
#' attr(hc, "vcov.full")
#' attr(hc, "tables")
summary.fmlogit <- function(object, varlist = NULL, digits = 3, print = FALSE,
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
  var.col.no <- summaryTerms(varlist, xnames)
  varlist <- xnames[var.col.no]
  tables <- lapply(object$estimates, function(tab) tab[var.col.no, , drop = FALSE])
  coefficients <- do.call(rbind, tables)
  rownames(coefficients) <- paste(rep(ynames, each = length(varlist)),
                                  rep(varlist, times = length(ynames)), sep = ":")
  if (identical(object$se.method, "boot")) {
    columns <- unlist(lapply(seq_along(tables), function(j) {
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

  # Diagnostics use relative weights with mean one over positive-weight rows.
  # This scale is distinct from the original-weight quasi-log-likelihood.
  weights <- fitWeights(object)
  positive <- weights > 0
  y <- object$y[positive, , drop = FALSE]
  x <- object$x[positive, , drop = FALSE]
  weights <- weights[positive]/max(weights)
  weights <- weights/mean(weights)
  N <- nrow(y)
  J <- ncol(y)
  K <- ncol(x)
  model <- softmax(object$raw.estimates, x, J)
  averaging.weights <- weights/sum(weights)
  observed <- colSums(y*averaging.weights)
  response <- cbind(
    Observed = observed,
    Fitted = colSums(model$p*averaging.weights),
    RMSE = sqrt(colSums((y - model$p)^2*averaging.weights)),
    `Pr(y=0)` = colSums((y == 0)*averaging.weights),
    `Pr(y=1)` = colSums((y == 1)*averaging.weights)
  )

  positive.y <- y > 0
  share <- y[positive.y]
  log.share <- log(share)
  deviance <- function(log.p) {
    terms <- matrix(0, N, J)
    terms[positive.y] <- share*(log.share - log.p[positive.y])
    2*sum(weights*rowSums(terms))
  }
  null.log.p <- matrix(log(observed), N, J, byrow = TRUE)
  fitted.log.p <- model$eta - model$log.denom

  slopes <- which(rep(seq_len(K) != 1L, J-1L))
  q <- length(slopes)
  wald <- list(statistic = NA_real_, parameter = q, p.value = NA_real_)
  if (q > 0L) {
    covariance <- object$vcov.full[slopes, slopes, drop = FALSE]
    factor <- if (all(is.finite(covariance)) && qr(covariance)$rank == q) {
      tryCatch(chol(covariance), error = function(e) NULL)
    } else NULL
    if (!is.null(factor)) {
      wald$statistic <- sum(backsolve(factor, object$raw.estimates[slopes],
                                    transpose = TRUE)^2)
      wald$p.value <- stats::pchisq(wald$statistic, q, lower.tail = FALSE)
    }
  }

  diagnostics <- list(nobs = nrow(object$y), n.positive = N, rank = K*(J-1L),
                      response = response,
                      null.deviance = deviance(null.log.p),
                      deviance = deviance(fitted.log.p),
                      df.null = (N-1L)*(J-1L),
                      df.residual = (N-K)*(J-1L),
                      aic = stats::AIC(object), wald = wald)

  out <- c(list(call = object$call, formula.text = modelFormula(object$y, object$x),
                coefficients = coefficients, tables = tables,
                baseline = object$baseline, likelihood = object$likelihood,
                level = level, maximType = optimiser$type, iterations = optimiser$iterations,
                returnCode = optimiser$code, returnMessage = optimiser$message,
                digits = digits), diagnostics)
  out <- summaryMetadata(out, object, tables = tables)
  class(out) <- "summary.fmlogit"
  if (print) print(out)
  out
}

#' @rdname summary.fmlogit
#' @export summary.fmlogit.margins
#' @exportS3Method

summary.fmlogit.margins <- function(object, varlist = NULL, digits = 3,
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
  var.col.no <- summaryTerms(varlist, xnames, object$evaluation)
  J <- length(ynames)
  n.vars <- length(var.col.no)
  varlist <- xnames[var.col.no]

  tables <- if (!is.null(object$ztable)) {
    object$ztable[var.col.no]
  } else if (is.null(object[["se"]])) {
    t(object$effects[, var.col.no, drop = FALSE])
  } else {
    stats::setNames(lapply(var.col.no, function(k) {
      waldTable(object$effects[, k], object[["se"]][, k])
    }), colnames(object$effects)[var.col.no])
  }
  if (is.matrix(tables)) {
    tab <- matrix(as.vector(t(tables)), ncol = 1L, dimnames = list(NULL, "Estimate"))
  } else tab <- do.call(rbind, tables)
  if (identical(object$se.method, "boot")) {
    columns <- unlist(lapply(var.col.no, function(k) seq_len(J) + (k-1L)*J),
                      use.names = FALSE)
    tab <- bootstrapTable(tab, object$bootstrap.estimates[, columns, drop = FALSE], level)
  }
  tab <- data.frame(Term = rep(varlist, each = J),
                    Outcome = rep(ynames, times = n.vars), tab,
                    row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  out <- c(list(table = tab, tables = tables, digits = digits, level = level),
           marginSpecification(object, varlist))
  out <- summaryMetadata(out, object, tables = tables)
  class(out) <- c("summary.fmlogit.margins", "summary.fmlogit")
  if (print) print(out)
  out
}

#' @rdname summary.fmlogit
#' @export summary.fmlogit.wtp
#' @exportS3Method

summary.fmlogit.wtp <- function(object, varlist = NULL, digits = 3,
                               print = FALSE, level = 0.95, ...) {
  if (!inherits(object, "fmlogit.wtp")) stop("'object' must be an fmlogit.wtp object.")
  if (missing(digits) && identical(object$se.method, "boot")) digits <- 4L
  has.se <- identical(colnames(object$wtp), c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  xnames <- if (has.se) rownames(object$wtp) else colnames(object$wtp)
  var.col.no <- summaryTerms(varlist, xnames, object$evaluation)
  varlist <- xnames[var.col.no]
  if (has.se) {
    tables <- object$wtp[var.col.no, , drop = FALSE]
    tab <- tables
    if (identical(object$se.method, "boot")) {
      tab <- bootstrapTable(tab, object$bootstrap.estimates[, var.col.no, drop = FALSE], level)
    }
  } else {
    tables <- object$wtp[, var.col.no, drop = FALSE]
    tab <- matrix(as.vector(tables), ncol = 1L, dimnames = list(NULL, "Estimate"))
  }
  tab <- data.frame(Term = varlist, tab, row.names = NULL, check.names = FALSE,
                    stringsAsFactors = FALSE)
  description <- object$description
  if (is.null(description)) description <- "The table reports effects on the valued aggregate."
  contrasts <- object$contrasts
  if (!is.null(contrasts)) contrasts <- contrasts[varlist, , drop = FALSE]
  out <- list(table = tab, description = description, at = object$at, contrasts = contrasts,
              values = object$values, level = level, digits = digits)
  if (!is.null(object$profiles)) out$profiles <- object$profiles
  if (!is.null(object$evaluation)) out$evaluation <- object$evaluation[varlist, , drop = FALSE]
  out <- summaryMetadata(out, object, tables = tables)
  class(out) <- "summary.fmlogit.wtp"
  if (print) print(out)
  out
}

# Keep the requested order and omit covariates absent from the model or effects.
summaryTerms <- function(varlist, xnames, evaluation = NULL) {
  columns <- marginTerms(varlist, xnames, evaluation)
  if (anyNA(columns)) warning("Some requested covariates were not found and have been omitted.")
  columns <- columns[!is.na(columns)]
  if (!length(columns)) stop("No matching variables in 'varlist'.")
  columns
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
  out$inference <- summaryInference(object)
  out$se.method <- out$inference$method
  out["timings"] <- list(object$timings)
  attr(out, "se.method") <- out$se.method
  attr(out, "inference") <- out$inference
  attr(out, "tables") <- tables
  attr(out, "vcov.full") <- object$vcov.full
  attr(out, "cov.list") <- object$cov.list
  bootstrap <- object[["bootstrap"]]
  if (is.null(bootstrap)) bootstrap <- object$model[["bootstrap"]]
  attr(out, "bootstrap") <- bootstrap
  attr(out, "timings") <- out$timings
  out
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
  if (is.null(digits)) digits <- x$digits

  cat("\nCall:\n", x$formula.text, "\n", sep = "")
  cat("\nBaseline: ", x$baseline, " (coefficients fixed at zero)\n", sep = "")
  printInference(x$inference)
  cat("\nCoefficients:\n")
  if (identical(x$se.method, "boot")) {
    tab <- data.frame(Term = rownames(x$coefficients), x$coefficients,
                       row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
    printEstimates(tab, digits = digits, signif.stars = signif.stars, ...)
  } else stats::printCoefmat(x$coefficients, digits = digits, signif.stars = signif.stars, ...)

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
print.summary.fmlogit.wtp <- function(x, digits = x$digits,
                                      signif.stars = FALSE, ...) {
  printEffects(x, digits = digits, signif.stars = signif.stars, ...)
  invisible(x)
}
