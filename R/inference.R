# Joint objective and derivatives, shared by estimation and bootstrap refits.
# y is N x J; x is N x K, with the intercept first and beta_1 = 0.
modelFunctions <- function(y, x, weights) {
  J <- ncol(y)
  K <- ncol(x)
  d <- K*(J-1L)
  totals <- rowSums(y)
  nonbase <- seq.int(2L, J)
  blocks <- lapply(nonbase, function(j) seq_len(K) + (j-2L)*K)

  # The optimiser often requests the objective and derivatives at the same theta.
  last.theta <- last.model <- NULL
  modelAt <- function(theta) {
    if (!identical(theta, last.theta)) {
      last.model <<- softmax(theta, x, J)
      last.theta <<- theta
    }
    last.model
  }

  loglikObs <- function(theta) {
    model <- modelAt(theta)
    weights * (rowSums(y*model$eta) - totals*model$log.denom)
  }
  scoreObs <- function(theta) {
    p <- modelAt(theta)$p
    residual <- y - p*totals
    do.call(cbind, lapply(nonbase, function(j) x * (weights*residual[, j])))
  }
  hessian <- function(theta) {
    p <- modelAt(theta)$p
    hess <- matrix(0, nrow = d, ncol = d)
    for (j in nonbase) {
      rows <- blocks[[j-1L]]
      weighted.p <- weights*totals*p[, j]
      for (h in seq.int(j, J)) {
        cols <- blocks[[h-1L]]
        curvature <- weighted.p * (as.numeric(j == h) - p[, h])
        block <- crossprod(x, x*curvature)
        hess[rows, cols] <- block
        if (h != j) hess[cols, rows] <- t(block)
      }
    }
    -hess
  }
  list(loglikObs = loglikObs, scoreObs = scoreObs, hessian = hessian, modelAt = modelAt)
}

# HC0 = H^{-1} sum_i psi_i psi_i' H^{-1}, psi_i = w_i s_i.
# CR0 replaces observation scores by their sums within independent clusters.
# HC1 multiplies HC0 by N/(N-d); CR1 multiplies CR0 by G/(G-1)*(N-1)/(N-d).
# d counts all free coefficients: it is K in Cameron and Miller (2015), eq. (12).
covarianceCorrection <- function(se, N, d, G) {
  if (se %in% c("HC0", "CR0")) return(1)
  if (N <= d) {
    stop("HC1 and CR1 require more positive-weight observations than free coefficients; ",
         "use HC0, CR0 or boot instead.")
  }
  if (se == "HC1") N/(N-d) else G/(G-1)*(N-1)/(N-d)
}

# Both the package covariance and sandwich bread use the analytical information.
inverseInformation <- function(information) {
  if (any(!is.finite(information))) {
    stop("The joint weighted Hessian is non-finite; robust covariance estimation is unavailable.")
  }
  if (rcond(information) < 1e-12) {
    warning("The joint weighted Hessian is poorly conditioned; robust covariance ",
            "estimation is very unreliable. Try reducing the number of regressors, e.g., ",
            "through summation or category merging.")
  }
  solve(information)
}

modelCovariance <- function(object, weights, cluster) {
  functions <- modelFunctions(object$y, object$x, weights/mean(weights))
  bread.inv <- inverseInformation(-functions$hessian(object$raw.estimates))
  scores <- functions$scoreObs(object$raw.estimates)
  if (!is.null(cluster)) scores <- rowsum(scores, cluster, reorder = FALSE)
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

# Prepare optimiser settings once for the resamples.
bootstrapArguments <- function(control) {
  settings <- list(iterlim = control$iterlim, reltol = control$reltol, printLevel = 0L)
  if (tolower(control$method) %in% c("nr", "newton-raphson", "bhhh", "bfgs")) {
    settings <- do.call(maxLik::maxControl, settings)
  }
  arguments <- c(list(method = control$method, control = settings), control$arguments)
  if (!length(control$arguments)) arguments$finalHessian <- FALSE
  arguments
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
  arguments <- model$bootstrap.arguments
  if (is.null(arguments)) arguments <- bootstrapArguments(model$fit.control)
  opt <- tryCatch(suppressWarnings(do.call(maxLik::maxLik, c(list(
    logLik = functions$loglikObs, grad = functions$scoreObs, hess = functions$hessian,
    start = theta.hat
  ), arguments))), error = function(e) NULL)
  if (is.null(opt)) return(failed)
  c(as.numeric(opt$estimate), as.integer(opt$code))
}

# Display progress on the main process; workers only return their estimates.
progressBar <- function(progress, R, label) {
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.")
  }
  if (progress) {
    cat(label, "\n")
    utils::txtProgressBar(min = 0, max = R, style = 3)
  }
}

# Passing only one resample to each worker avoids copying the full sampling plan.
bootstrapRefit <- function(indices, model, units) {
  bootstrapStatistic(NULL, indices, model, units)
}

# Ordinary pairs bootstrap: sample rows, or whole independent clusters, uniformly.
# Original observation weights travel with rows; they are not sampling probabilities.
bootstrapModel <- function(object, R = 399, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive()) {
  validateSimulation(R, seed, "bootstrap")
  parallel <- match.arg(parallel)
  if (!is.numeric(ncpus) || length(ncpus) != 1L || !is.finite(ncpus) ||
      ncpus < 1 || ncpus != floor(ncpus)) stop("'ncpus' must be a positive integer.")
  tic0 <- Sys.time()
  bar <- progressBar(progress, R, "Bootstrap refits")
  on.exit(if (!is.null(bar)) close(bar), add = TRUE)
  if (!is.null(seed)) {
    restore.seed <- preserveSeed()
    on.exit(restore.seed(), add = TRUE)
  }
  multicore <- parallel == "multicore" && ncpus > 1L && .Platform$OS.type != "windows"
  snow <- parallel == "snow" && ncpus > 1L
  if (multicore || snow) loadNamespace("parallel")
  if (!is.null(seed)) set.seed(seed)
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
  model$bootstrap.arguments <- bootstrapArguments(model$fit.control)

  # Generate one ordinary bootstrap plan. Separate boot() batches would not
  # preserve the seed-to-resample mapping used later by boot.array().
  result <- boot::boot(seq_along(units), function(data, indices) numeric(), R = R,
                       parallel = "no")
  indices <- boot::boot.array(result, indices = TRUE)
  result$statistic <- bootstrapStatistic
  result$t0 <- bootstrapStatistic(result$data, seq_along(units), model, units)
  result$t <- matrix(NA_real_, nrow = R, ncol = length(result$t0))
  result$call <- match.call()
  if (snow && is.null(cl)) {
    cl <- parallel::makePSOCKcluster(ncpus)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    if (RNGkind()[1L] == "L'Ecuyer-CMRG") parallel::clusterSetRNGStream(cl)
  }
  batch.size <- if (multicore || snow) max(ncpus, ceiling(R/50)) else 1L
  # Forked workers are restarted for each batch, so use fewer batches when possible.
  if (multicore && tolower(model$fit.control$method) != "sann") {
    batch.size <- if (is.null(bar)) R else max(ncpus, ceiling(R/10))
  }
  refit <- function(r) bootstrapRefit(indices[r, ], model, units)
  for (first in seq.int(1L, R, by = batch.size)) {
    rows <- seq.int(first, min(R, first + batch.size - 1L))
    values <- if (multicore) {
      parallel::mclapply(rows, refit, mc.cores = ncpus)
    } else if (snow) {
      samples <- lapply(rows, function(r) indices[r, ])
      parallel::parLapply(cl, samples, bootstrapRefit, model = model, units = units)
    } else lapply(rows, refit)
    result$t[rows, ] <- do.call(rbind, values)
    if (!is.null(bar)) utils::setTxtProgressBar(bar, max(rows))
  }
  if (!is.null(bar)) {
    close(bar)
    bar <- NULL
  }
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
       seed = seed, parallel = parallel, ncpus = ncpus,
       elapsed = as.numeric(difftime(Sys.time(), tic0, units = "secs")))
}

# Select inference on a copy: summaries can compare methods without changing the fit.
modelInference <- function(object, se = NULL, cluster = NULL, R = 1000, seed = 1,
                            parallel = c("no", "multicore", "snow"),
                            ncpus = getOption("boot.ncpus", 1L), cl = NULL,
                            progress = interactive()) {
  current.method <- object$se.method
  if (!is.null(current.method)) {
    current.method <- switch(current.method, HC = "HC0", CR = "CR0", current.method)
  }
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
    if (is.null(se)) se <- if (isTRUE(current.method %in% c("HC0", "CR0"))) "CR0" else "CR1"
  }
  if (is.null(se)) {
    se <- current.method
    if (is.null(se)) se <- if (is.null(object$cluster)) "HC1" else "CR1"
  }
  se <- match.arg(se, c("HC0", "HC1", "CR0", "CR1", "boot"))
  weights <- NULL
  if (!is.null(object$cluster)) {
    weights <- fitWeights(object)
    object$n.clusters <- length(unique(object$cluster[weights > 0]))
    if (object$n.clusters < 2L) stop("'cluster' must identify at least two clusters with positive weights.")
  }
  if (se %in% c("CR0", "CR1") && is.null(object$cluster)) {
    stop("CR0 and CR1 require cluster identifiers.")
  }
  if (changed) {
    object$bootstrap <- NULL
    object$timings <- object$timings[names(object$timings) != "bootstrap"]
  }
  if (!is.null(object$bootstrap$elapsed)) object$timings["bootstrap"] <- object$bootstrap$elapsed
  if (!changed && identical(se, current.method) && !is.null(object$vcov.full)) {
    object$se.method <- se
    return(object)
  }
  if (se == "boot") {
    if (is.null(object$bootstrap)) {
      object$bootstrap <- bootstrapModel(object, R, seed, parallel, ncpus, cl, progress)
    }
    if (!is.null(object$bootstrap$elapsed)) object$timings["bootstrap"] <- object$bootstrap$elapsed
    vcov.full <- stats::cov(object$bootstrap$estimates)
  } else {
    if (is.null(weights)) weights <- fitWeights(object)
    N <- sum(weights > 0)
    d <- length(object$raw.estimates)
    G <- object$n.clusters
    correction <- covarianceCorrection(se, N, d, G)
    # HC0 and HC1 (or CR0 and CR1) differ only in their scalar correction.
    same.family <- identical(substr(se, 1L, 2L), substr(current.method, 1L, 2L))
    if (same.family && !changed && !is.null(object$vcov.full)) {
      previous <- covarianceCorrection(current.method, N, d, G)
      vcov.full <- (correction/previous)*object$vcov.full
    } else {
      clustered <- if (se %in% c("CR0", "CR1")) object$cluster
      vcov.full <- correction*modelCovariance(object, weights, clustered)
    }
  }
  setModelCovariance(object, vcov.full, se)
}
