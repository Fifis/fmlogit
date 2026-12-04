#' Partial effects of the covariates
#'
#' @description
#' Calculates marginal derivatives or discrete changes in the fitted shares of
#' a fractional multinomial logit model at reference profiles or averaged
#' over observations. A single call can evaluate several profiles and groups
#' and estimate their joint covariance.
#'
#' @param object An object of class \code{"fmlogit"}.
#' @param effect Either \code{"marginal"} for derivatives or \code{"discrete"}
#'   for changes between endpoints. The default endpoints use the range of
#'   the numeric covariate or the first and last observed category among
#'   positive-weight rows.
#' @param marg.type Either \code{"atmean"} (the default) to evaluate effects at
#'   a reference profile, or \code{"aveacr"} for weighted average effects.
#' @param se \code{FALSE} (the default) omits standard errors. \code{TRUE}
#'   inherits the fitted model's method. Select \code{"HC1"} or \code{"CR1"}
#'   for analytical delta-method standard errors, \code{"KR1"} for Krinsky-Robb
#'   simulation, or \code{"boot"} for bootstrap standard errors. The options
#'   \code{"HC0"}, \code{"CR0"}, and \code{"KR0"} omit finite-sample adjustments.
#' @param varlist Covariate names in the desired output order. For formula
#'   fits, use the original covariate names. Marginal effects default to the
#'   numeric covariates. Use \code{effect = "discrete"} for categories.
#'   For a processed design, the default is all non-intercept design columns.
#'   Use \code{"(Intercept)"} to select the intercept in that design.
#' @param at A named vector, matrix or data frame of covariate values.
#'   In a matrix or data frame, each row is a profile and its row name labels
#'   that profile. Name the columns to change and omit the intercept.
#'   For a processed design, an unnamed vector in design-column order is
#'   also accepted for \code{marg.type = "atmean"}.
#' @param by A covariate name or a grouping vector in original or retained
#'   row order. Each group uses its own normalised weights.
#' @param design Use the processed design columns of a formula fit? The
#'   default uses its original covariates.
#' @param endpoints For \code{effect = "discrete"}, a named list of
#'   \code{c(from, to)} pairs for selected covariates. An entry can also be a
#'   two-column matrix with one pair per profile in \code{at} order.
#'   For a categorical covariate, use category labels. The effect is the
#'   fitted share at \code{to} minus that at \code{from}.
#' @param R Number of joint coefficient draws for Krinsky-Robb simulation,
#'   or the requested number of bootstrap replications when no
#'   saved bootstrap is available. Defaults to 1000; must be an integer of at
#'   least two for simulation. A saved bootstrap
#'   always uses all successful replications, regardless of \code{R}.
#' @param seed Integer simulation seed, or \code{NULL} to use the current RNG
#'   state. Defaults to 1. A supplied seed preserves the caller's RNG state.
#' @param cluster Optional cluster identifiers for cluster-robust inference,
#'   clustered Krinsky-Robb inference, or a cluster bootstrap, in original or
#'   retained row order. Defaults to the cluster identifiers saved in the fit.
#' @param parallel Bootstrap parallel mode: \code{"no"}, \code{"multicore"},
#'   or \code{"snow"}, as in \code{boot::boot()}.
#' @param ncpus Number of bootstrap worker processes.
#' @param cl Optional cluster used by the \code{"snow"} bootstrap mode.
#' @param progress Show percentage progress for bootstrap refits and effect
#'   evaluations? Defaults to \code{interactive()}; use \code{TRUE} in scripts
#'   or \code{FALSE} to suppress the bars.
#' @param ... Unused additional arguments.
#'
#' @details
#' With the first outcome normalised to \eqn{\beta_1 = 0}{beta_1 = 0}, the
#' conditional mean shares and their marginal derivatives are
#' \deqn{p_{ij} = \frac{\exp(x_i' \beta_j)}{\sum_h \exp(x_i' \beta_h)},}
#' \deqn{\frac{\partial p_{ij}}{\partial x_{ik}} =
#'   p_{ij}\left(\beta_{jk} - \sum_h p_{ih}\beta_{hk}\right).}
#' Discrete effects replace the chosen covariate by each endpoint, keeping
#' the other covariates fixed, and take the difference between the resulting
#' shares. For a centred one-unit change about \eqn{a}, supply
#' \code{a + c(-0.5, 0.5)}. For a centred standard-deviation change, multiply
#' the offsets by the chosen standard deviation.
#' Effects sum to zero across outcomes because the fitted shares sum to one.
#'
#' Both summaries inherit \code{object$weights}, normalised to sum to one.
#' For \code{"atmean"}, each reference profile uses weighted means for
#' omitted numeric covariates and the most frequent category by weight for
#' omitted categorical covariates. For \code{"aveacr"}, the supplied
#' values are set for every row and other columns retain their observed values.
#' When grouping, the means and averages use observations within each group.
#' Every profile is evaluated for every group. The default discrete endpoints
#' are shared across groups and use the full positive-weight fitting sample.
#' Individual effects are unweighted, including those for zero-weight rows.
#' For a formula fit, changing a raw covariate rebuilds its factor indicators,
#' interactions and transformations. For continuous effects, symmetric finite
#' differences of the design give \eqn{\partial x_i/\partial z_{ik}} for a
#' change in the raw covariate \eqn{z_{ik}}. The softmax derivative then uses
#' this design derivative through the chain rule. Matrix fits and
#' \code{design = TRUE} change the selected design column directly.
#'
#' Delta-method standard errors use the analytical derivative of the effects
#' with respect to the coefficients and the selected joint coefficient covariance. All profiles and groups
#' share the same covariance or coefficient draws. Use \code{coef()} and
#' \code{vcov()} on the effects object to form differences between profiles
#' or groups. For two estimates \eqn{a} and \eqn{b}, the variance of their
#' difference is \eqn{\mathrm{Var}(a) + \mathrm{Var}(b) - 2\mathrm{Cov}(a,b)}.
#' See \code{\link{fmlogit}} for the finite-sample multipliers and their
#' parameter count. Krinsky-Robb draws the non-baseline coefficient vector
#' jointly from its estimated normal distribution and uses the ordinary
#' sample covariance of the resulting effects.
#' \code{"KR1"} uses HC1 or CR1. The fitted
#' model supplies the HC or CR family, unless explicit cluster identifiers
#' request CR. For a fit using bootstrap inference, cluster identifiers select
#' CR and their absence selects HC. These simulation methods therefore use
#' an analytical sandwich covariance rather than the bootstrap covariance.
#' The symmetric covariance square root permits singular covariance matrices
#' and avoids arbitrary eigenvector signs.
#'
#' Bootstrap inference evaluates each successful saved coefficient refit, or
#' first creates bootstrap refits when none are saved. Refitting resamples
#' complete observations, including all outcome shares, covariates and the
#' original weight, or whole clusters when identifiers are supplied. Each row
#' or cluster is equally likely to be drawn; the weights enter refitting but
#' do not determine the resampling probabilities.
#' Progress counts attempted refits, including failures, and advances in batches
#' in the main process with parallel workers. Saved refits are reused without
#' optimisation; their effect evaluations have a separate progress bar.
#' Successful bootstrap effect draws are saved for summaries. They provide
#' bootstrap means, SEs and percentile confidence limits without repeating the
#' coefficient refits or effect evaluations.
#'
#' For \code{marg.type = "aveacr"}, each coefficient refit is evaluated over
#' the original retained covariate rows and averaged with the original
#' normalised weights. The effect calculation does not use the resampled
#' rows. For \code{"atmean"}, the original weighted mean or explicit
#' \code{at} profile is used for every refit. Profiles and discrete endpoints
#' are not recomputed from each resample.
#'
#' \insertCite{mullahy2015multivariate;textual}{fmlogit}, Appendix 1,
#' pp. 95--96, distinguishes approaches (a), (b) and (c) for average partial
#' effects. Approach (a) averages over the resampled covariates; (b) averages
#' over the original covariates with equal weights; (c) uses the original
#' covariates and averaging weights. All three refit the coefficients on
#' resampled observations. The package follows the evaluation convention of
#' (b) with equal weights and (c) with unequal weights. His Tables 4 and 7
#' use (c). Here, supplied weights also enter coefficient estimation and
#' bootstrap refitting; his application describes survey weights for APE
#' averaging. These weighting choices should be distinguished when comparing
#' applications.
#'
#' Analytical, Krinsky-Robb and bootstrap effect SEs all hold the evaluation
#' covariates and averaging weights fixed. They measure coefficient uncertainty
#' for these evaluation data. They do not include the additional variation in
#' the covariate distribution covered by approach (a), survey stratification
#' or finite-population corrections. Mullahy's tables use Hansen C2 bootstrap
#' intervals. Bootstrap summaries here add Efron percentile intervals to SEs
#' and normal Wald inference; see \code{\link{summary.fmlogit}}.
#' A supplied seed preserves the caller's RNG state; use \code{seed = NULL}
#' to control reproducibility externally. All z statistics and two-sided
#' p-values use a normal approximation.
#' Elapsed Krinsky-Robb simulation time is measured with \code{Sys.time()},
#' including the coefficient draws, effect evaluations and sample covariance.
#' The \code{timings} vector retains the fitted model's optimisation and
#' bootstrap times, with simulation time added when computed. For bootstrap
#' effects, their evaluation time is added to the original refitting time.
#' Analytical effect calculations are not timed. Summaries print these elapsed
#' seconds on one line to two decimal places.
#'
#' @references
#' \insertAllCited{}
#'
#' @return An object of class \code{"fmlogit.margins"} with:
#' \describe{
#' \item{effects}{A matrix with one row per outcome and one column per
#'   covariate, profile and group combination.}
#' \item{evaluation}{A table identifying the covariate, profile and group
#'   for each effects column, in that order.}
#' \item{profiles, contrasts}{Resolved reference profiles for \code{"atmean"}
#'   and the endpoints used for discrete effects, respectively.}
#' \item{se}{A matching standard-error matrix, or \code{NULL} without inference.}
#' \item{ztable}{A named list of estimate, standard error, z statistic and p-value
#'   tables, present when standard errors are requested.}
#' \item{marg.list}{A named list of \code{N}-by-\code{J} observation-level effect
#'   matrices, present for \code{marg.type = "aveacr"}. For each group the rows
#'   outside that group contain \code{NA}.}
#' \item{weights}{The retained observation weights inherited from the fit.}
#' \item{cov.list}{A named list of \code{J}-by-\code{J} covariance matrices
#'   between outcome effects for each selected covariate, present when standard
#'   errors are requested. These are used for inference on aggregate effects in
#'   \code{wtp()}.}
#' \item{vcov.full}{Joint effect covariance in the same order as \code{coef()}
#'   on the effects object, by group, profile, covariate and outcome, with
#'   outcome varying fastest.}
#' \item{jacobian}{Exact effect Jacobian for analytical inference.}
#' \item{se.method, coefficient.se.method}{Selected effect and coefficient methods.}
#' \item{R}{Successful bootstrap replications or Krinsky-Robb draws, otherwise zero.}
#' \item{bootstrap.estimates}{A matrix with one row per successful bootstrap
#'   replication, in the same order as the joint covariance. Present for bootstrap
#'   inference and reused for percentile confidence intervals.}
#' \item{timings}{Elapsed seconds for optimisation and any bootstrap or
#'   simulation work used in producing the object.}
#' \item{model, specification}{The fitted model and effect specification, retained
#'   so a summary can select a different inference method.}
#' \item{expl}{A brief description of the effects and inference.}
#' }
#'
#' @examples
#' d <- data.frame(income = seq(1, 7, length.out = 30), urban = rep(0:1, 15))
#' d$home <- plogis(-1 + 0.2*d$income + 0.1*d$income*d$urban)
#' d$other <- 1 - d$home
#' fit <- fmlogit(cbind(home, other) ~ income*urban, data = d, method = "NR")
#'
#' # For an urban observation, both income and income:urban change from 2 to 6.
#' predict(fit, newdata = data.frame(income = c(2, 6), urban = 1))
#' effects.fmlogit(fit, effect = "discrete", varlist = "income",
#'                 at = data.frame(urban = 1), endpoints = list(income = c(2, 6)))
#'
#' @export effects.fmlogit
#' @exportS3Method NULL
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' weights <- runif(nrow(sim$x), 1, 5)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR", weights = weights)
#'
#' # Marginal effects at the weighted mean of the covariates
#' effects.fmlogit(fit)
#'
#' # Weighted average marginal effects with analytical standard errors
#' ame <- effects.fmlogit(fit, marg.type = "aveacr", se = TRUE)
#' summary(ame)
#'
#' # Discrete effect of changing x1 from its minimum to its maximum,
#' # holding x2 fixed at zero
#' # Use 1000 Krinsky-Robb draws in practice. Fewer draws save time in package preparation.
#' de <- effects.fmlogit(fit, effect = "discrete", varlist = "x1",
#'                       at = c(0, 0), se = "KR1", R = 50)
#' summary(de)
#'
#' # A one-unit change in x1 at two reference profiles for x2
#' profiles <- data.frame(x2 = c(-1, 1), row.names = c("low", "high"))
#' change <- effects.fmlogit(fit, effect = "discrete", varlist = "x1",
#'                           at = profiles, endpoints = list(x1 = c(-0.5, 0.5)),
#'                           se = TRUE)
#' ids <- c(1L, 1L + nrow(change$effects))
#' difference <- c(-1, 1)
#' c(estimate = sum(difference * coef(change)[ids]),
#'   se = sqrt(drop(crossprod(difference, vcov(change)[ids, ids] %*% difference))))
#'
#' # Average marginal effects within groups of observations
#' effects.fmlogit(fit, marg.type = "aveacr", varlist = "x1", by = sim$x[, "x2"] > 0)
#'
#' # Marginal effects for individual observations
#' head(ame$marg.list$x1)
effects.fmlogit <- function(object, effect = c("marginal", "discrete"),
                            marg.type = "atmean", se = FALSE,
                            varlist = NULL, at = NULL, R = 1000, seed = 1,
                            cluster = NULL, parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive(), ..., by = NULL, endpoints = NULL,
                            design = FALSE) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (!is.logical(design) || length(design) != 1L || is.na(design)) {
    stop("'design' must be TRUE or FALSE.")
  }
  effect <- match.arg(effect)
  marg.type <- match.arg(marg.type, c("atmean", "aveacr"))
  if (is.logical(se) && length(se) == 1L && !is.na(se)) {
    has.se <- se
    requested.method <- NULL
  } else if (is.character(se) && length(se) == 1L && !is.na(se) &&
             se %in% c("HC0", "HC1", "CR0", "CR1", "KR0", "KR1", "boot")) {
    has.se <- TRUE
    requested.method <- se
  } else {
    stop("'se' must be TRUE, FALSE, HC0, HC1, CR0, CR1, KR0, KR1 or boot.")
  }
  # theta stacks K coefficients for each non-baseline outcome, j = 2, ..., J.
  x <- object$x
  y <- object$y
  N <- nrow(y)
  J <- ncol(y)
  K <- ncol(x)
  d <- K*(J-1L)
  theta.hat <- object$raw.estimates
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) != N || K < 1L ||
      any(!is.finite(x)) || any(x[, 1L] != 1) ||
      !is.numeric(theta.hat) || length(theta.hat) != d || any(!is.finite(theta.hat))) {
    stop("'object' must contain the current fmlogit design and coefficients.")
  }
  weights <- fitWeights(object)
  raw <- !design && !is.null(object$formula.data)
  data <- if (raw) object$formula.data else x
  xnames <- colnames(data)
  ynames <- colnames(y)
  eligible <- if (raw) formulaEffectVariables(data, effect) else xnames
  if (is.null(varlist)) varlist <- if (raw) eligible else xnames[-1L]
  if (!is.character(varlist) || !length(varlist) ||
      anyNA(varlist) || anyDuplicated(varlist)) {
    stop("'varlist' must select distinct covariates. Use 'effect = \"discrete\"' for categories ",
         "or 'design = TRUE' with '(Intercept)' for an intercept-only formula.")
  }
  var.col.no <- match(varlist, xnames)
  if (anyNA(var.col.no)) stop("Unrecognised covariate names in 'varlist'.")
  if (!all(varlist %in% eligible)) {
    stop("Use scalar numeric covariates for marginal effects and 'effect = \"discrete\"' for categories.")
  }
  n.vars <- length(var.col.no)

  # Read profiles without changing the original arguments saved for inference.
  profile.columns <- if (raw) xnames else xnames[-1L]
  profiles <- at
  if (is.null(at)) {
    profiles <- if (raw) data.frame(row.names = 1L) else matrix(numeric(), 1L, 0L)
  } else {
    if (is.null(dim(at))) {
      columns <- names(at)
      if (is.null(columns)) {
        if (raw && (marg.type != "atmean" || length(at) != length(profile.columns))) {
          stop("An unnamed 'at' vector must give all raw covariates when evaluating at the mean.")
        }
        if (!raw) {
          if (marg.type != "atmean") {
            stop("An unnamed 'at' vector is only supported for 'marg.type = \"atmean\"'.")
          }
          if (!is.numeric(at) || length(at) != length(profile.columns) || any(!is.finite(at))) {
            stop("'at' must contain K - 1 finite numeric values, excluding the intercept.")
          }
        }
        columns <- profile.columns
      }
      if (raw) names(profiles) <- columns
      profiles <- if (raw) as.list(profiles) else matrix(at, nrow = 1L, dimnames = list(NULL, columns))
    }
    profiles <- if (raw) as.data.frame(profiles, optional = TRUE, stringsAsFactors = FALSE)
                else as.matrix(profiles)
    columns <- colnames(profiles)
    invalid.names <- anyDuplicated(columns) || !all(columns %in% profile.columns)
    if (raw && (!nrow(profiles) || anyNA(profiles) || invalid.names)) {
      stop("'at' must give non-missing values named by raw covariates in the formula.")
    }
    if (!raw && (!is.numeric(profiles) || !nrow(profiles) || any(!is.finite(profiles)) ||
                 length(columns) != ncol(profiles) || invalid.names)) {
      stop("'at' must supply finite numeric values named by non-intercept design columns.")
    }
    if (is.null(rownames(profiles))) rownames(profiles) <- as.character(seq_len(nrow(profiles)))
  }
  n.profiles <- nrow(profiles)

  rows <- seq_len(N)
  groups <- list(rows)
  if (!is.null(by)) {
    group <- by
    if (is.character(by) && length(by) == 1L) {
      if (by %in% colnames(data)) group <- data[, by]
      else if (by %in% colnames(x)) group <- x[, by]
    }
    if (!is.atomic(group) || !is.null(dim(group))) stop("'by' must be a grouping vector.")
    if (length(group) != N && isTRUE(length(group) == object$n.original)) {
      group <- group[object$row.no]
    }
    if (length(group) != N || anyNA(group)) {
      stop("'by' must name a design column or supply a group for each original or retained row.")
    }
    groups <- split(rows, factor(group, levels = unique(group)))
  }

  endpoint.pairs <- NULL
  if (effect == "marginal") {
    if (!is.null(endpoints)) stop("'endpoints' requires 'effect = \"discrete\"'.")
  } else {
    if (!is.null(endpoints) &&
        (!is.list(endpoints) || length(names(endpoints)) != length(endpoints) ||
         anyDuplicated(names(endpoints)) || !all(names(endpoints) %in% setdiff(varlist, "(Intercept)")))) {
      stop("'endpoints' must be a named list for the selected non-intercept covariates.")
    }
    endpoint.pairs <- lapply(varlist, function(variable) {
      ends <- endpoints[[variable]]
      if (is.null(ends)) {
        observed <- data[weights > 0, variable]
        if (raw && !is.numeric(observed)) {
          values <- if (is.factor(observed)) levels(droplevels(observed)) else sort(unique(observed))
          ends <- values[c(1L, length(values))]
        } else ends <- range(observed)
      }
      # Keep factor labels when extracting individual entries from endpoint pairs.
      if (raw && is.factor(ends)) ends <- as.character(ends)
      if ((raw || is.numeric(ends)) && is.null(dim(ends)) && length(ends) == 2L) {
        ends <- cbind(rep(ends[1L], n.profiles), rep(ends[2L], n.profiles))
      } else ends <- as.matrix(ends)
      if (!identical(dim(ends), c(n.profiles, 2L)) ||
          (!raw && (!is.numeric(ends) || any(!is.finite(ends)))) ||
          (raw && (!is.atomic(ends) || anyNA(ends)))) {
        stop("Each entry in 'endpoints' must give two values or a from/to pair per profile.")
      }
      ends
    })
  }

  # In each group, use either one weighted reference profile or all retained observations.
  group.designs <- lapply(groups, function(rows) {
    x.group <- data[rows, , drop = FALSE]
    group.weights <- weights[rows]
    if (!any(group.weights > 0)) stop("Each 'by' group must have positive total weight.")
    if (raw || marg.type == "aveacr") {
      group.weights <- group.weights/max(group.weights)
      group.weights <- group.weights/sum(group.weights)
    }
    if (marg.type == "atmean") {
      if (raw) {
        values <- lapply(x.group, function(column) {
          if (is.numeric(column) && is.null(dim(column))) return(sum(column*group.weights))
          if (is.factor(column) || is.character(column) || is.logical(column)) {
            categories <- if (is.factor(column)) levels(column) else sort(unique(column))
            totals <- vapply(categories, function(level) sum(group.weights[column == level]), numeric(1L))
            return(column[match(categories[which.max(totals)], column)])
          }
          stop("The formula's reference profile requires numeric or categorical covariates.")
        })
        x.group <- as.data.frame(values, optional = TRUE, stringsAsFactors = FALSE, row.names = 1L)
      } else {
        x.group <- rbind(weightedColMeans(x.group, group.weights))
        x.group[, 1L] <- 1
      }
      group.weights <- 1
    }
    list(x = x.group, weights = group.weights, rows = rows)
  })
  locations <- expand.grid(profile = seq_len(n.profiles), group = seq_along(groups),
                           KEEP.OUT.ATTRS = FALSE)
  evaluations <- lapply(seq_len(nrow(locations)), function(i) {
    profile <- locations$profile[i]
    evaluation <- group.designs[[locations$group[i]]]
    ends <- lapply(endpoint.pairs, function(ends) ends[profile, ])
    if (length(ends)) evaluation$endpoints <- do.call(rbind, ends)
    if (raw) {
      data <- evaluation$x
      values <- profiles[profile, , drop = FALSE]
      for (variable in names(values)) data <- setFormulaValue(data, variable, values[[variable]])
      if (marg.type == "atmean") evaluation$profile <- data
      evaluation$x <- formulaDesign(object, data)
      designAt <- function(variable, value) formulaDesign(object, setFormulaValue(data, variable, value))
      if (length(ends)) {
        evaluation$from <- Map(function(variable, pair) designAt(variable, pair[1L]), varlist, ends)
        evaluation$to <- Map(function(variable, pair) designAt(variable, pair[2L]), varlist, ends)
      } else {
        # Approximate dx/dz once and reuse the slope for every coefficient draw.
        evaluation$slope <- lapply(varlist, function(variable) {
          centre <- data[[variable]]
          step <- .Machine$double.eps^(1/3)*pmax(abs(centre), 1)
          from <- centre - step
          to <- centre + step
          (designAt(variable, to) - designAt(variable, from))/(to - from)
        })
      }
    } else {
      for (variable in colnames(profiles)) evaluation$x[, variable] <- profiles[profile, variable]
    }
    evaluation
  })

  grid <- !is.null(dim(at)) || n.profiles > 1L
  profile.names <- if (grid) rownames(profiles)[locations$profile] else NA_character_
  group.names <- if (is.null(by)) NA_character_ else names(groups)[locations$group]
  evaluation <- data.frame(Term = rep(varlist, times = nrow(locations)),
    Profile = rep(profile.names, each = n.vars),
    Group = rep(group.names, each = n.vars), stringsAsFactors = FALSE)
  labels <- evaluation$Term
  if (grid) labels <- paste(labels, evaluation$Profile, sep = " @ ")
  if (!is.null(by)) labels <- paste(labels, evaluation$Group, sep = " / ")
  labels <- make.unique(labels)
  rownames(evaluation) <- labels
  resolved <- if (marg.type == "atmean") {
    do.call(rbind, lapply(evaluations, function(e) {
      if (raw) e$profile else e$x[, -1L, drop = FALSE]
    }))
  }
  contrasts <- if (length(endpoint.pairs)) {
    do.call(rbind, lapply(evaluations, function(e) e$endpoints))
  }
  if (!is.null(contrasts)) dimnames(contrasts) <- list(labels, c("From", "To"))

  atEndpoint <- function(evaluation, v, end) {
    if (raw) {
      endpoints <- if (end == 1L) evaluation$from else evaluation$to
      return(endpoints[[v]])
    }
    x.eval <- evaluation$x
    x.eval[, var.col.no[v]] <- evaluation$endpoints[v, end]
    x.eval
  }
  coef.blocks <- lapply(seq_len(J-1L), function(j) seq_len(K) + (j-1L)*K)

  # All methods evaluate the same statistic at the original design and weights.
  evaluate <- function(evaluation, theta, keep = FALSE, derivatives = FALSE) {
    x.eval <- evaluation$x
    eval.weights <- evaluation$weights
    effects.mat <- matrix(NA_real_, J, n.vars, dimnames = list(ynames, varlist))
    marg.list <- if (keep) stats::setNames(vector("list", n.vars), varlist) else NULL
    jacobian <- if (derivatives) matrix(0, J*n.vars, d) else NULL
    if (effect == "marginal") {
      model <- softmax(theta, x.eval, J)
      p <- model$p
      beta <- model$beta
    }
    for (v in seq_len(n.vars)) {
      k <- var.col.no[v]
      block <- seq_len(J) + (v-1L)*J
      if (effect == "marginal") {
        if (raw) {
          slope <- evaluation$slope[[v]]
          eta.slope <- tcrossprod(slope, beta)
          centered <- eta.slope - rowSums(p*eta.slope)
        } else {
          beta.k <- beta[, k]
          beta.bar <- as.vector(p %*% beta.k)
          centered <- matrix(beta.k, nrow(p), J, byrow = TRUE) - beta.bar
        }
        marg.mat <- p*centered
        if (derivatives) {
          for (l in seq.int(2L, J)) {
            # The direct term in d m_j/d beta_lq is p_j(1{j=l}-p_l)*d x_q/d z.
            # For a design-column effect, d x_q/d z is 1{k=q}.
            a <- -marg.mat*p[, l] - p*(p[, l]*centered[, l])
            a[, l] <- a[, l] + marg.mat[, l]
            b <- -p*p[, l]
            b[, l] <- b[, l] + p[, l]
            jac.block <- t(crossprod(x.eval, a*eval.weights))
            if (raw) {
              jac.block <- jac.block + t(crossprod(slope, b*eval.weights))
            } else jac.block[, k] <- jac.block[, k] + colSums(b*eval.weights)
            columns <- coef.blocks[[l-1L]]
            jacobian[block, columns] <- jac.block
          }
        }
      } else {
        x.from <- atEndpoint(evaluation, v, 1L)
        x.to <- atEndpoint(evaluation, v, 2L)
        p.from <- softmax(theta, x.from, J)$p
        p.to <- softmax(theta, x.to, J)$p
        marg.mat <- p.to - p.from
        if (derivatives) {
          for (l in seq.int(2L, J)) {
            # d p_j/d beta_lq = p_j(1{j=l}-p_l)x_q at each endpoint.
            a.from <- -p.from*p.from[, l]
            a.to <- -p.to*p.to[, l]
            a.from[, l] <- a.from[, l] + p.from[, l]
            a.to[, l] <- a.to[, l] + p.to[, l]
            columns <- coef.blocks[[l-1L]]
            jacobian[block, columns] <- t(crossprod(x.to, a.to*eval.weights) -
                                         crossprod(x.from, a.from*eval.weights))
          }
        }
      }
      effects.mat[, v] <- crossprod(eval.weights, marg.mat)
      if (keep) {
        rows <- evaluation$rows
        if (length(rows) < N) {
          individual <- matrix(NA_real_, N, J)
          individual[rows, ] <- marg.mat
          marg.mat <- individual
        }
        dimnames(marg.mat) <- list(rownames(x), ynames)
        marg.list[[v]] <- marg.mat
      }
    }
    list(effects = effects.mat, marg.list = marg.list, jacobian = jacobian)
  }

  evaluateAll <- function(theta, keep = FALSE, derivatives = FALSE) {
    results <- lapply(evaluations, evaluate, theta = theta, keep = keep, derivatives = derivatives)
    effects <- do.call(cbind, lapply(results, "[[", "effects"))
    colnames(effects) <- labels
    list(effects = effects,
         marg.list = if (keep) stats::setNames(do.call(c, lapply(results, "[[", "marg.list")), labels),
         jacobian = if (derivatives) do.call(rbind, lapply(results, "[[", "jacobian")))
  }

  # Evaluate all coefficient draws together at each reference profile.
  evaluateProfileDraws <- function(evaluation, theta) {
    x.eval <- evaluation$x
    etaAt <- function(design) {
      eta <- vapply(coef.blocks, function(columns) {
        drop(theta[, columns, drop = FALSE] %*% drop(design))
      }, numeric(nrow(theta)))
      cbind(0, eta)
    }
    sharesAt <- function(design) softmaxEta(etaAt(design))$p
    if (effect == "marginal") p <- sharesAt(x.eval)
    by.variable <- lapply(seq_len(n.vars), function(v) {
      if (effect == "discrete") {
        x.from <- atEndpoint(evaluation, v, 1L)
        x.to <- atEndpoint(evaluation, v, 2L)
        return(sharesAt(x.to) - sharesAt(x.from))
      }
      eta.slope <- if (raw) etaAt(evaluation$slope[[v]]) else {
        columns <- var.col.no[v] + seq.int(0L, J-2L)*K
        cbind(0, unname(theta[, columns, drop = FALSE]))
      }
      p * (eta.slope - rowSums(p*eta.slope))
    })
    do.call(cbind, by.variable)
  }

  se.method <- "none"
  if (has.se) {
    coefficient.method <- requested.method
    if (!is.null(requested.method) && requested.method %in% c("KR0", "KR1")) {
      clustered <- !is.null(cluster) || isTRUE(object$se.method %in% c("CR0", "CR1", "CR")) ||
        ((is.null(object$se.method) || identical(object$se.method, "boot")) && !is.null(object$cluster))
      coefficient.method <- paste0(if (clustered) "CR" else "HC", substr(requested.method, 3L, 3L))
    }
    object <- modelInference(object,
      se = coefficient.method,
      cluster = cluster, R = R, seed = seed, parallel = parallel, ncpus = ncpus, cl = cl,
      progress = progress)
    se.method <- if (is.null(requested.method)) object$se.method else requested.method
  }
  analytical <- se.method %in% c("HC0", "HC1", "CR0", "CR1")
  result <- evaluateAll(theta.hat, keep = marg.type == "aveacr", derivatives = analytical)
  outlist <- list(effects = result$effects, se = NULL, weights = weights,
                   evaluation = evaluation, profiles = resolved,
                   contrasts = contrasts, timings = object$timings)
  draws <- 0L
  if (has.se) {
    coefficient.vcov <- object$vcov.full
    if (!is.matrix(coefficient.vcov) || !is.numeric(coefficient.vcov) ||
        !identical(dim(coefficient.vcov), c(d, d)) || any(!is.finite(coefficient.vcov)) ||
        !isSymmetric(coefficient.vcov, tol = 1e-8)) {
      stop("'object$vcov.full' must be a finite, symmetric d-by-d joint covariance matrix.")
    }
    coefficient.vcov <- (coefficient.vcov + t(coefficient.vcov))/2
    if (analytical) {
      effect.vcov <- result$jacobian %*% coefficient.vcov %*% t(result$jacobian)
      effect.vcov <- (effect.vcov + t(effect.vcov))/2
      outlist$jacobian <- result$jacobian
    } else {
      tic0 <- Sys.time()
      if (se.method %in% c("KR0", "KR1")) {
        validateSimulation(R, seed, "Krinsky-Robb")
        eigen.vcov <- eigen(coefficient.vcov, symmetric = TRUE)
        tol <- 1e-8*max(abs(eigen.vcov$values))
        if (any(eigen.vcov$values < -tol)) {
          stop("The joint covariance matrix must be positive semidefinite.")
        }
        # Q sqrt(lambda) Q' permits singularity and is invariant to eigenvector signs.
        root <- sweep(eigen.vcov$vectors, 2L, sqrt(pmax(eigen.vcov$values, 0)), FUN = "*")
        root <- tcrossprod(root, eigen.vcov$vectors)
        if (!is.null(seed)) {
          restore.seed <- preserveSeed()
          on.exit(restore.seed(), add = TRUE)
          set.seed(seed)
        }
        theta.draws <- sweep(matrix(stats::rnorm(R*d), nrow = R) %*% t(root),
                              2L, theta.hat, FUN = "+")
      } else if (se.method == "boot") {
        theta.draws <- object$bootstrap$estimates
        if (!is.matrix(theta.draws) || !is.numeric(theta.draws) ||
            ncol(theta.draws) != d || nrow(theta.draws) < 2L || any(!is.finite(theta.draws))) {
          stop("'object$bootstrap$estimates' must contain at least two finite coefficient draws.")
        }
      } else {
        stop("Unrecognised coefficient inference method in 'object'.")
      }
      draws <- nrow(theta.draws)
      bar <- if (se.method == "boot") progressBar(progress, draws, "Bootstrap effects") else NULL
      on.exit(if (!is.null(bar)) close(bar), add = TRUE)
      if (marg.type == "atmean" && is.null(bar)) {
        marg.draws <- do.call(cbind, lapply(evaluations, evaluateProfileDraws, theta = theta.draws))
      } else {
        marg.draws <- matrix(NA_real_, draws, length(outlist$effects))
        for (r in seq_len(draws)) {
          marg.draws[r, ] <- evaluateAll(theta.draws[r, ])$effects
          if (!is.null(bar)) utils::setTxtProgressBar(bar, r)
        }
      }
      # Observation weights have already entered each effect. Draws use ordinary covariance.
      effect.vcov <- stats::cov(marg.draws)
      draw.time <- as.numeric(difftime(Sys.time(), tic0, units = "secs"))
      if (se.method == "boot") {
        outlist$timings["bootstrap"] <- sum(c(object$bootstrap$elapsed, draw.time))
        outlist$bootstrap.estimates <- marg.draws
      } else outlist$timings["simulation"] <- draw.time
    }
    effect.names <- marginEffectNames(outlist$effects)
    dimnames(effect.vcov) <- list(effect.names, effect.names)
    if (se.method == "boot") colnames(outlist$bootstrap.estimates) <- effect.names
    if (analytical) {
      dimnames(outlist$jacobian) <- list(effect.names, colnames(coefficient.vcov))
    }
    cov.list <- lapply(seq_along(labels), function(v) {
      block <- seq_len(J) + (v-1L)*J
      vcov.k <- effect.vcov[block, block, drop = FALSE]
      dimnames(vcov.k) <- list(ynames, ynames)
      vcov.k
    })
    names(cov.list) <- labels
    se.mat <- matrix(sqrt(pmax(0, diag(effect.vcov))), J, length(labels),
                     dimnames = dimnames(outlist$effects))
    tabout <- lapply(labels, function(variable) {
      waldTable(outlist$effects[, variable], se.mat[, variable])
    })
    names(tabout) <- labels
    outlist$se <- se.mat
    outlist$ztable <- tabout
    outlist$cov.list <- cov.list
    outlist$vcov.full <- effect.vcov
  }
  if (marg.type == "aveacr") outlist$marg.list <- result$marg.list
  outlist$R <- draws
  outlist$se.method <- se.method
  outlist$coefficient.se.method <- object$se.method
  outlist$model <- object
  outlist$specification <- list(effect = effect, marg.type = marg.type,
                                varlist = varlist, at = at, by = by, endpoints = endpoints,
                                design = design)
  marg.type.out <- if (!is.null(by) || !is.null(dim(at))) "by profile or group,"
    else if (marg.type == "aveacr") "weighted average across observations,"
    else if (is.null(at)) "at the weighted mean," else "at the evaluation point,"
  inference.out <- switch(se.method,
    HC0 = "analytical HC0 standard error calculated",
    HC1 = "analytical HC1 standard error calculated",
    CR0 = "analytical CR0 standard error calculated",
    CR1 = "analytical CR1 standard error calculated",
    KR0 = "Krinsky-Robb KR0 standard error calculated",
    KR1 = "Krinsky-Robb KR1 standard error calculated",
    boot = "bootstrap standard error calculated",
    "standard error not computed")
  outlist$expl <- paste(effect, "effect", marg.type.out, inference.out)
  structure(outlist, class = "fmlogit.margins")
}

#' @rdname effects.fmlogit
#' @method coef fmlogit.margins
#' @exportS3Method NULL
coef.fmlogit.margins <- function(object, ...) {
  stats::setNames(as.vector(object$effects), marginEffectNames(object$effects))
}

#' @rdname effects.fmlogit
#' @method vcov fmlogit.margins
#' @exportS3Method NULL
vcov.fmlogit.margins <- function(object, ...) object$vcov.full

marginEffectNames <- function(effects) {
  make.unique(paste(rep(rownames(effects), times = ncol(effects)),
                    rep(colnames(effects), each = nrow(effects)), sep = ":"))
}
