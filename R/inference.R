# Joint objective and derivatives, shared by estimation and bootstrap refits.
# y is N x J; x is N x K, with the intercept first and beta_1 = 0.
modelFunctions <- function(y, x, weights) {
  J <- ncol(y)
  K <- ncol(x)
  d <- K*(J-1L)
  totals <- rowSums(y)
  nonbase <- seq.int(2L, J)
  blocks <- lapply(nonbase, function(j) seq_len(K) + (j-2L)*K)

  loglikObs <- function(theta) {
    model <- softmax(theta, x, J)
    weights * (rowSums(y*model$eta) - totals*model$log.denom)
  }
  scoreObs <- function(theta) {
    p <- softmax(theta, x, J)$p
    residual <- y - p*totals
    do.call(cbind, lapply(nonbase, function(j) x * (weights*residual[, j])))
  }
  hessian <- function(theta) {
    p <- softmax(theta, x, J)$p
    hess <- matrix(0, nrow = d, ncol = d)
    for (j in nonbase) {
      for (h in nonbase) {
        curvature <- weights*totals*p[, j] * (as.numeric(j == h) - p[, h])
        hess[blocks[[j-1L]], blocks[[h-1L]]] <- crossprod(x, x*curvature)
      }
    }
    -hess
  }
  list(loglikObs = loglikObs, scoreObs = scoreObs, hessian = hessian)
}

# HC0 = H^{-1} sum_i psi_i psi_i' H^{-1}, psi_i = w_i s_i.
# CR0 replaces observation scores by their sums within independent clusters.
modelCovariance <- function(object, se) {
  weights <- fitWeights(object)
  functions <- modelFunctions(object$y, object$x, weights/mean(weights))
  bread <- -functions$hessian(object$raw.estimates)
  if (any(!is.finite(bread))) {
    stop("The joint weighted Hessian is non-finite; robust covariance estimation is unavailable.")
  }
  if (rcond(bread) < 1e-12) {
    warning("The joint weighted Hessian is poorly conditioned; robust covariance ",
            "estimation is very unreliable. Try reducing the number of regressors, e.g., ",
            "through summation or category merging.")
  }
  bread.inv <- solve(bread)
  scores <- functions$scoreObs(object$raw.estimates)
  if (se == "CR") scores <- rowsum(scores, object$cluster, reorder = FALSE)
  bread.inv %*% crossprod(scores) %*% bread.inv
}

# Use the selected covariance throughout the coefficient tables and extractors.
setModelCovariance <- function(object, vcov.full, se) {
  J <- nrow(object$coefficient)
  K <- ncol(object$coefficient)
  ynames <- rownames(object$coefficient)
  xnames <- colnames(object$coefficient)
  param.names <- names(object$raw.estimates)
  vcov.full <- (vcov.full + t(vcov.full))/2
  dimnames(vcov.full) <- list(param.names, param.names)
  vcov <- stats::setNames(vector("list", J), ynames)
  vcov[[1L]] <- matrix(0, nrow = K, ncol = K, dimnames = list(xnames, xnames))
  tabout <- stats::setNames(vector("list", J-1L), ynames[-1L])
  for (j in seq.int(2L, J)) {
    block <- seq_len(K) + (j-2L)*K
    vcov[[j]] <- vcov.full[block, block, drop = FALSE]
    dimnames(vcov[[j]]) <- list(xnames, xnames)
    tabout[[j-1L]] <- waldTable(object$coefficient[j, ], sqrt(pmax(0, diag(vcov[[j]]))))
    rownames(tabout[[j-1L]]) <- xnames
  }
  object$vcov.full <- vcov.full
  object$vcov <- vcov
  object$estimates <- tabout
  object$se.method <- se
  object
}

# Each bootstrap statistic refits coefficients only. No nested covariance or
# bootstrap calculation is needed, and repeated sampled clusters are separate copies.
bootstrapStatistic <- function(data, indices, model, units) {
  theta.hat <- model$raw.estimates
  d <- length(theta.hat)
  if (identical(indices, seq_along(units))) return(c(theta.hat, model$conv.code))
  rows <- unlist(units[indices], use.names = FALSE)
  y <- model$y[rows, , drop = FALSE]
  x <- model$x[rows, , drop = FALSE]
  weights <- model$weights[rows]
  failed <- c(rep(NA_real_, d), NA_real_)
  if (!any(weights > 0) || qr(x[weights > 0, , drop = FALSE])$rank != ncol(x)) return(failed)
  functions <- modelFunctions(y, x, weights/mean(weights))
  control <- model$fit.control
  opt <- tryCatch(suppressWarnings(do.call(maxLik::maxLik, c(list(
    logLik = functions$loglikObs, grad = functions$scoreObs, hess = functions$hessian,
    start = theta.hat, method = control$method,
    control = list(iterlim = control$iterlim, reltol = control$reltol, printLevel = 0L)
  ), control$arguments))), error = function(e) NULL)
  if (is.null(opt)) return(failed)
  c(as.numeric(opt$estimate), as.integer(opt$code))
}

# Ordinary pairs bootstrap: sample rows, or whole independent clusters, uniformly.
# Original observation weights travel with rows; they are not sampling probabilities.
bootstrapModel <- function(object, R = 399, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL) {
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) ||
      R < 2 || R != floor(R) || R > .Machine$integer.max) {
    stop("'R' must be an integer of at least two for bootstrap inference.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                       seed != trunc(seed) || abs(seed) > .Machine$integer.max)) {
    stop("'seed' must be an integer or NULL.")
  }
  parallel <- match.arg(parallel)
  if (!is.numeric(ncpus) || length(ncpus) != 1L || !is.finite(ncpus) ||
      ncpus < 1 || ncpus != floor(ncpus)) stop("'ncpus' must be a positive integer.")
  if (!is.null(seed)) {
    has.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (has.seed) old.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (has.seed) assign(".Random.seed", old.seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }
  N <- nrow(object$x)
  units <- if (is.null(object$cluster)) as.list(seq_len(N)) else {
    split(seq_len(N), match(object$cluster, unique(object$cluster)))
  }
  if (is.null(object$fit.control)) {
    object$fit.control <- list(method = "BHHH", iterlim = 2000L, reltol = 1e-8, arguments = list())
  }
  # Keep the worker's model small and free of any previous bootstrap result.
  model <- object[c("x", "y", "weights", "raw.estimates", "conv.code", "fit.control")]
  model$weights <- fitWeights(object)
  result <- boot::boot(seq_along(units), bootstrapStatistic, R = R,
                       model = model, units = units,
                       parallel = parallel, ncpus = ncpus, cl = cl)
  d <- length(object$raw.estimates)
  colnames(result$t) <- c(names(object$raw.estimates), "convergence")
  names(result$t0) <- colnames(result$t)
  success <- apply(is.finite(result$t[, seq_len(d), drop = FALSE]), 1L, all) &
    !is.na(result$t[, d+1L]) & result$t[, d+1L] %in% c(0L, 1L, 2L, 8L)
  if (sum(success) < 2L) stop("Fewer than two bootstrap refits succeeded; covariance is unavailable.")
  if (any(!success)) {
    warning(sum(!success), " of ", R, " bootstrap refits failed or did not converge; ",
            "using the ", sum(success), " successful refits.")
  }
  list(estimates = result$t[success, seq_len(d), drop = FALSE], result = result,
       units = units, success = success, R = R, cluster = object$cluster,
       seed = seed, parallel = parallel, ncpus = ncpus)
}

# Select inference on a copy: summaries can compare methods without changing the fit.
modelInference <- function(object, se = NULL, cluster = NULL, R = 1000, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL) {
  current.method <- object$se.method
  if (is.null(current.method)) current.method <- if (is.null(object$cluster)) "HC" else "CR"
  changed <- FALSE
  if (!is.null(cluster)) {
    N <- nrow(object$x)
    if (!is.atomic(cluster) || !is.null(dim(cluster))) stop("'cluster' must be a vector.")
    if (length(cluster) != N) {
      if (!is.null(object$n.original) && length(cluster) == object$n.original) {
        cluster <- cluster[object$row.no]
      } else stop("'cluster' must match the original or retained observations.")
    }
    if (anyNA(cluster)) stop("'cluster' must not be missing for any retained observation.")
    changed <- !identical(cluster, object$cluster)
    object$cluster <- cluster
    if (is.null(se)) se <- "CR"
  }
  if (is.null(se)) se <- current.method
  se <- match.arg(se, c("HC", "CR", "boot"))
  if (!is.null(object$cluster)) {
    object$n.clusters <- length(unique(object$cluster[fitWeights(object) > 0]))
    if (object$n.clusters < 2L) stop("'cluster' must identify at least two clusters with positive weights.")
  }
  if (se == "CR" && is.null(object$cluster)) stop("'se = \"CR\"' requires cluster identifiers.")
  if (changed) object$bootstrap <- NULL
  if (!changed && identical(se, current.method) && !is.null(object$vcov.full)) {
    object$se.method <- se
    return(object)
  }
  if (se == "boot") {
    if (is.null(object$bootstrap)) {
      object$bootstrap <- bootstrapModel(object, R, seed, parallel, ncpus, cl)
    }
    vcov.full <- stats::cov(object$bootstrap$estimates)
  } else {
    vcov.full <- modelCovariance(object, se)
  }
  setModelCovariance(object, vcov.full, se)
}
