#' Partial effects of the covariates
#'
#' @description
#' Calculates marginal derivatives or discrete changes in the fitted shares of
#' a fractional multinomial logit model, either at the weighted mean of the
#' design values or averaged over the retained observations.
#'
#' @param object An object of class \code{"fmlogit"}.
#' @param effect Either \code{"marginal"} for derivatives or \code{"discrete"}
#'   for changes from the minimum to the maximum among positive-weight rows.
#' @param marg.type Either \code{"atmean"} (the default) to evaluate effects at
#'   the weighted mean of the design values, or \code{"aveacr"} for weighted
#'   average effects.
#' @param se \code{FALSE} (the default) omits standard errors. \code{TRUE}
#'   inherits the fitted model's method. Select \code{"HC1"} or \code{"CR1"}
#'   for analytical delta-method standard errors, \code{"KR1"} for Krinsky-Robb
#'   simulation, or \code{"boot"} for bootstrap standard errors. The options
#'   \code{"HC0"}, \code{"CR0"}, and \code{"KR0"} omit finite-sample adjustments.
#' @param varlist Character vector of column names in \code{object$x}, in the
#'   desired output order. By default, all columns except the first, intercept
#'   column are selected. Use \code{"(Intercept)"} to select the intercept.
#' @param at Optional finite numeric vector of length \code{K - 1}, giving the
#'   non-intercept design values in the order of \code{colnames(object$x)[-1]}.
#'   Available only with \code{marg.type = "atmean"}.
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
#' Discrete effects replace design column \eqn{k} by its observed minimum and
#' maximum, keeping all other columns fixed, and take the difference between
#' the resulting shares.
#' Effects sum to zero across outcomes because the fitted shares sum to one.
#'
#' Both summaries inherit \code{object$weights}, normalised to sum to one.
#' For \code{"atmean"}, the reference profile uses weighted design means,
#' unless \code{at} supplies their values. For \code{"aveacr"}, the effects are
#' computed for each retained observation and then averaged with these weights.
#' Discrete endpoints are the minimum and maximum among positive-weight rows.
#' Individual effects remain unweighted, including those for zero-weight rows.
#' Effects refer to processed design columns. For factor indicators and
#' interactions, changing one column does not reconstruct the original data
#' or update related design columns.
#'
#' Analytical standard errors use the exact Jacobian of the requested effects
#' and the selected full joint coefficient covariance.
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
#' \item{effects}{A \code{J}-by-selected-covariates matrix of effects.}
#' \item{se}{A matching standard-error matrix, or \code{NULL} without inference.}
#' \item{ztable}{A named list of estimate, standard error, z statistic and p-value
#'   tables, present when standard errors are requested.}
#' \item{marg.list}{A named list of \code{N}-by-\code{J} observation-level effect
#'   matrices, present for \code{marg.type = "aveacr"}.}
#' \item{weights}{The retained observation weights inherited from the fit.}
#' \item{cov.list}{A named list of \code{J}-by-\code{J} covariance matrices
#'   between outcome effects for each selected covariate, present when standard
#'   errors are requested. These are used for inference on aggregate effects in
#'   \code{wtp()}.}
#' \item{vcov.full}{Joint effect covariance, ordered by covariate and then outcome.}
#' \item{jacobian}{Exact effect Jacobian for analytical inference.}
#' \item{se.method, coefficient.se.method}{Selected effect and coefficient methods.}
#' \item{R}{Successful bootstrap replications or Krinsky-Robb draws, otherwise zero.}
#' \item{bootstrap.estimates}{A matrix with one row per successful bootstrap
#'   replication, ordered by covariate and then outcome. Present for bootstrap
#'   inference and reused for percentile confidence intervals.}
#' \item{timings}{Elapsed seconds for optimisation and any bootstrap or
#'   simulation work used in producing the object.}
#' \item{model, specification}{The fitted model and effect specification, retained
#'   so a summary can select a different inference method.}
#' \item{expl}{A brief description of the effects and inference.}
#' }
#'
#' @examples
#' x <- data.frame(income = seq(-1, 1, length.out = 30))
#' y <- cbind(base = 0.3 + 0.05*x$income,
#'            other = 0.7 - 0.05*x$income)
#' fit <- fmlogit(y, x, method = "NR")
#' effects.fmlogit(fit)
#' effects.fmlogit(fit, effect = "discrete", varlist = "income")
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
#' # Marginal effects for individual observations
#' head(ame$marg.list$x1)
effects.fmlogit <- function(object, effect = c("marginal", "discrete"),
                            marg.type = "atmean", se = FALSE,
                            varlist = NULL, at = NULL, R = 1000, seed = 1,
                            cluster = NULL, parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive(), ...) {
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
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
  original.at <- at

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
  positive <- weights > 0
  xnames <- colnames(x)
  ynames <- colnames(y)
  if (is.null(varlist)) varlist <- xnames[-1L]
  if (!is.character(varlist) || !length(varlist) ||
      anyNA(varlist) || anyDuplicated(varlist)) {
    stop("'varlist' must select distinct covariate names; use '(Intercept)' for an intercept-only model.")
  }
  var.col.no <- match(varlist, xnames)
  if (anyNA(var.col.no)) stop("Unrecognised covariate names in 'varlist'.")
  n.vars <- length(var.col.no)

  if (!is.null(at) && marg.type != "atmean") {
    stop("'at' is only supported for 'marg.type = \"atmean\"'.")
  }
  marg.type.out <- if (marg.type == "aveacr") {
    "weighted average across observations,"
  } else if (is.null(at)) {
    "at the weighted mean,"
  } else {
    "at the evaluation point,"
  }
  x.eval <- x
  if (marg.type == "atmean") {
    if (is.null(at)) at <- weightedColMeans(x[, -1L, drop = FALSE], weights)
    if (!is.numeric(at) || !is.null(dim(at)) || length(at) != K-1L ||
        any(!is.finite(at))) {
      stop("'at' must be a finite numeric vector of length K - 1, excluding the intercept.")
    }
    x.eval <- matrix(c(1, at), nrow = 1L, dimnames = list(NULL, xnames))
  }
  eval.weights <- 1
  if (marg.type == "aveacr") {
    eval.weights <- weights/max(weights)
    eval.weights <- eval.weights/sum(eval.weights)
  }
  endpoints <- if (effect == "discrete") {
    lapply(var.col.no, function(k) range(x[positive, k]))
  } else NULL
  atEndpoint <- function(v, end) {
    design <- x.eval
    design[, var.col.no[v]] <- endpoints[[v]][end]
    design
  }
  coef.blocks <- lapply(seq_len(J-1L), function(j) seq_len(K) + (j-1L)*K)

  # All methods evaluate the same statistic at the original design and weights.
  evaluate <- function(theta, keep = FALSE, derivatives = FALSE) {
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
        beta.k <- beta[, k]
        beta.bar <- as.vector(p %*% beta.k)
        centered <- matrix(beta.k, nrow(p), J, byrow = TRUE) - beta.bar
        marg.mat <- p*centered
        if (derivatives) {
          for (l in seq.int(2L, J)) {
            # d m_jk/d beta_lq = x_q p_j[(1{j=l}-p_l)(beta_jk-beta.bar)
            #   - p_l(beta_lk-beta.bar)] + 1{k=q}p_j(1{j=l}-p_l).
            a <- -marg.mat*p[, l] - p*(p[, l]*centered[, l])
            a[, l] <- a[, l] + marg.mat[, l]
            b <- -p*p[, l]
            b[, l] <- b[, l] + p[, l]
            jac.block <- t(crossprod(x.eval, a*eval.weights))
            jac.block[, k] <- jac.block[, k] + colSums(b*eval.weights)
            columns <- coef.blocks[[l-1L]]
            jacobian[block, columns] <- jac.block
          }
        }
      } else {
        x.min <- atEndpoint(v, 1L)
        x.max <- atEndpoint(v, 2L)
        p.min <- softmax(theta, x.min, J)$p
        p.max <- softmax(theta, x.max, J)$p
        marg.mat <- p.max - p.min
        if (derivatives) {
          for (l in seq.int(2L, J)) {
            # d p_j/d beta_lq = p_j(1{j=l}-p_l)x_q at each endpoint.
            a.min <- -p.min*p.min[, l]
            a.max <- -p.max*p.max[, l]
            a.min[, l] <- a.min[, l] + p.min[, l]
            a.max[, l] <- a.max[, l] + p.max[, l]
            columns <- coef.blocks[[l-1L]]
            jacobian[block, columns] <- t(crossprod(x.max, a.max*eval.weights) -
                                         crossprod(x.min, a.min*eval.weights))
          }
        }
      }
      effects.mat[, v] <- crossprod(eval.weights, marg.mat)
      if (keep) {
        dimnames(marg.mat) <- list(rownames(x.eval), ynames)
        marg.list[[v]] <- marg.mat
      }
    }
    list(effects = effects.mat, marg.list = marg.list, jacobian = jacobian)
  }

  # At one profile, evaluate all coefficient draws together instead of
  # running a full effect evaluation separately for each draw.
  evaluateProfileDraws <- function(theta) {
    sharesAt <- function(design) {
      eta <- vapply(coef.blocks, function(columns) {
        drop(theta[, columns, drop = FALSE] %*% drop(design))
      }, numeric(nrow(theta)))
      softmaxEta(cbind(0, eta))$p
    }
    if (effect == "marginal") p <- sharesAt(x.eval)
    by.variable <- lapply(seq_len(n.vars), function(v) {
      if (effect == "discrete") return(sharesAt(atEndpoint(v, 2L)) - sharesAt(atEndpoint(v, 1L)))
      columns <- var.col.no[v] + seq.int(0L, J-2L)*K
      beta.k <- cbind(0, unname(theta[, columns, drop = FALSE]))
      p * (beta.k - rowSums(p*beta.k))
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
  result <- evaluate(theta.hat, keep = marg.type == "aveacr", derivatives = analytical)
  outlist <- list(effects = result$effects, se = NULL, weights = weights,
                   timings = object$timings)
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
        marg.draws <- evaluateProfileDraws(theta.draws)
      } else {
        marg.draws <- matrix(NA_real_, draws, length(outlist$effects))
        for (r in seq_len(draws)) {
          marg.draws[r, ] <- evaluate(theta.draws[r, ])$effects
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
    effect.names <- unlist(lapply(varlist, function(variable) paste(ynames, variable, sep = ":")),
                            use.names = FALSE)
    dimnames(effect.vcov) <- list(effect.names, effect.names)
    if (se.method == "boot") colnames(outlist$bootstrap.estimates) <- effect.names
    if (analytical) {
      dimnames(outlist$jacobian) <- list(effect.names, colnames(coefficient.vcov))
    }
    cov.list <- lapply(seq_len(n.vars), function(v) {
      block <- seq_len(J) + (v-1L)*J
      vcov.k <- effect.vcov[block, block, drop = FALSE]
      dimnames(vcov.k) <- list(ynames, ynames)
      vcov.k
    })
    names(cov.list) <- varlist
    se.mat <- matrix(sqrt(pmax(0, diag(effect.vcov))), J, n.vars,
                     dimnames = dimnames(outlist$effects))
    tabout <- lapply(varlist, function(variable) {
      waldTable(outlist$effects[, variable], se.mat[, variable])
    })
    names(tabout) <- varlist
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
                                varlist = varlist, at = original.at)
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
