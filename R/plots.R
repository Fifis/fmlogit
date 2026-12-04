#' Plot partial effects and their aggregates
#'
#' @name plot.fmlogit
#' @aliases plot.fmlogit.margins
#' @description
#' Plot marginal or discrete effects for each observation, or their aggregates
#' from \code{wtp()}, using base R graphics.
#'
#' @param x An \code{"fmlogit.margins"} object computed with
#'   \code{marg.type = "aveacr"}, or an \code{"fmlogit"} fit for aggregate plots.
#' @param varlist Covariate names or displayed effect labels, in the desired
#'   order. Covariate names select all their groups. Defaults to all available
#'   effects, excluding the intercept for a fitted model.
#' @param x.data,y Optional covariates and observed shares, such as
#'   \code{fit$x} and \code{fit$y}, aligned with the retained observations.
#'   Used by the margins method for named axes or groups.
#' @param against For margins, a numeric vector of horizontal coordinates.
#'   For a fitted model, the name of a numeric covariate to vary from its
#'   minimum to maximum among positive-weight observations.
#'   The default in both methods is to plot the observed effects by row number.
#' @param against.x,against.y Column name in \code{x.data} or \code{y} to use as the
#'   horizontal axis. Supply only one of the three axis arguments.
#' @param group Optional grouping vector for the margins method.
#' @param group.x Column name in \code{x.data} supplying groups.
#' @param group.algebra Optional function applied to the grouping values,
#'   for example \code{function(z) z > 0}.
#' @param mfrow Optional two-element panel layout, as in \code{par(mfrow = ...)}.
#'   By default, use a layout close to square. Graphics settings are restored.
#' @param type Base graphics plot type; defaults to points for margins and
#'   lines for aggregates. Lines join points in increasing order of their horizontal
#'   coordinates within each group.
#' @param plot.show Logical; draw the plots? Plotting data are returned in either case.
#' @param xlab Optional horizontal-axis label.
#' @param wtp.vec Numeric outcome values, in the order of the fitted outcome columns.
#' @param t Number of evaluation points when varying \code{against}.
#' @param effect Either \code{"discrete"} (the default) or \code{"marginal"}.
#' @param se Show bars extending one standard error on either side of the
#'   aggregate estimate? Defaults to \code{FALSE}.
#' @param R Number of bootstrap refits for error bars if the fit uses bootstrap
#'   inference and has no saved refits.
#' @param design For a formula fit, set to \code{TRUE} to vary processed
#'   design columns directly. By default, vary the original covariates.
#' @param ... Base graphics options, including \code{col}, \code{pch},
#'   \code{lty}, \code{main}, \code{ylab}, and \code{ylim}.
#'
#' @details
#' The margins method plots the stored observation-level effects. Their
#' standard errors are unavailable: the stored SEs describe average effects,
#' not the uncertainty of each observation-level effect.
#'
#' The fitted-model method aggregates effects using \code{wtp.vec}. Optional
#' pointwise SEs use the joint outcome-effect covariance from
#' \code{effects.fmlogit()} through \code{wtp()}. They hold the evaluation design
#' and estimation weights fixed and inherit inference through
#' \code{effects.fmlogit()}. Save bootstrap refits with \code{boot = TRUE}
#' when fitting to use them across evaluation points. Each bar extends one SE on either side of the estimate.
#' For a profile curve, other covariates are held at their weighted means or,
#' for categories in a formula fit, their weighted modal levels. The formula
#' rebuilds the design at each grid point, including interactions. Plots of
#' individual effects retain every row, including zero-weight observations,
#' without rescaling the effects. See \code{effects.fmlogit()} for the
#' reference-profile and averaging definitions.
#'
#' @return Invisibly, a list with \code{x}, the horizontal coordinates;
#'   \code{effects}, a matrix with one row per coordinate and one column per
#'   panel; \code{se}, a matching matrix or \code{NULL}; and \code{group}, a
#'   factor or \code{NULL}. Margins columns are named \code{variable:outcome};
#'   aggregate columns use covariate names. Rows retain their input order even when
#'   lines are drawn in coordinate order.
#'
#' @examples
#' x <- data.frame(income = seq(-1, 1, length.out = 40), urban = rep(0:1, 20))
#' base <- 0.3 + 0.05*x$income - 0.02*x$urban
#' y <- cbind(base = base, other = 1 - base)
#' fit <- fmlogit(y, x, method = "NR")
#' margins <- effects.fmlogit(fit, marg.type = "aveacr")
#' plot(margins, x.data = fit$x, against.x = "income", group.x = "urban")
#' curves <- plot(fit, wtp.vec = c(100, 200), varlist = "income",
#'                against = "income", t = 20)
#' head(curves$effects)
#' observed <- plot(margins, plot.show = FALSE)
#' head(observed$effects)
#'
#' @rdname plot.fmlogit
#' @export plot.fmlogit.margins
#' @exportS3Method
#' @examples
#' sim <- simulatedShares(N = 40, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, method = "NR")
#' ame <- effects.fmlogit(fit, marg.type = "aveacr")
#'
#' # Individual marginal effects of x1
#' plot(ame, varlist = "x1", x.data = fit$x, against.x = "x1")
#'
#' # Group observations according to the sign of x2
#' plot(ame, varlist = "x1", x.data = fit$x, against.x = "x1",
#'      group.x = "x2", group.algebra = function(z) z > 0)
#'
#' # Aggregate marginal effects along a grid of x1 values
#' values <- c(0, 10, 20)
#' plot(fit, wtp.vec = values, varlist = "x1", against = "x1",
#'      effect = "marginal", t = 20)
#'
#' # The same curve with pointwise standard errors
#' plot(fit, wtp.vec = values, varlist = "x1", against = "x1",
#'      effect = "marginal", t = 10, se = TRUE)
#'
#' # Extract plotting data without drawing the plots
#' plot.data <- plot(ame, varlist = "x1", plot.show = FALSE)
#' head(plot.data$effects)
plot.fmlogit.margins <- function(x, varlist = NULL, x.data = NULL, y = NULL,
                                 against = NULL, against.x = NULL, against.y = NULL,
                                 group.x = NULL, group.algebra = NULL, mfrow = NULL,
                                 type = "p", plot.show = TRUE, group = NULL,
                                 xlab = NULL, ...) {
  object <- x
  if (!inherits(object, "fmlogit.margins") || is.null(object$marg.list)) {
    stop("'object' must contain margins computed with 'marg.type = \"aveacr\"'.")
  }
  N <- nrow(object$marg.list[[1L]])
  J <- nrow(object$effects)
  x <- x.data
  xnames <- colnames(object$effects)
  ynames <- rownames(object$effects)
  if (is.null(varlist)) varlist <- xnames
  varlist <- plotVariables(varlist, xnames, object$evaluation)

  if (sum(c(!is.null(against), !is.null(against.x), !is.null(against.y))) > 1L) {
    stop("Supply only one of 'against', 'against.x', and 'against.y'.")
  }
  axis.label <- "Observation"
  if (!is.null(against.x)) {
    against <- plotColumn(x, against.x, N)
    axis.label <- against.x
  } else if (!is.null(against.y)) {
    against <- plotColumn(y, against.y, N)
    axis.label <- against.y
  } else if (!is.null(against)) {
    axis.label <- "against"
  }
  if (is.null(against)) against <- seq_len(N)
  if (!is.numeric(against) || length(against) != N || any(!is.finite(against))) {
    stop("'against' must contain one finite numeric coordinate per observation.")
  }

  if (!is.null(group.x)) {
    if (!is.null(group)) stop("Supply only one of 'group' and 'group.x'.")
    group <- plotColumn(x, group.x, N)
  }
  if (!is.null(group.algebra)) {
    if (!is.function(group.algebra) || is.null(group)) {
      stop("'group.algebra' must be a function applied to 'group' or 'group.x'.")
    }
    group <- group.algebra(group)
  }
  if (!is.null(group)) {
    if (length(group) != N || anyNA(group)) stop("'group' must have one non-missing value per observation.")
    group <- factor(group)
  }

  effects.mat <- do.call(cbind, object$marg.list[varlist])
  colnames(effects.mat) <- paste(rep(varlist, each = J),
                                 rep(ynames, times = length(varlist)), sep = ":")
  plot.data <- list(x = against, effects = effects.mat, se = NULL, group = group)
  if (plot.show) {
    if (is.null(xlab)) xlab <- axis.label
    drawEffects(against, effects.mat, group = group, mfrow = mfrow, type = type,
                xlab = xlab, ...)
  }
  invisible(plot.data)
}

#' @rdname plot.fmlogit
#' @export plot.fmlogit
#' @exportS3Method
plot.fmlogit <- function(x, wtp.vec, varlist = NULL, against = NULL,
                         mfrow = NULL, t = 500L, effect = c("discrete", "marginal"),
                         type = "l", plot.show = TRUE, se = FALSE, R = 1000L,
                         xlab = NULL, ..., design = FALSE) {
  object <- x
  if (!inherits(object, "fmlogit")) stop("'object' must be an fmlogit fit.")
  if (!is.logical(design) || length(design) != 1L || is.na(design)) {
    stop("'design' must be TRUE or FALSE.")
  }
  effect <- match.arg(effect)
  raw <- !design && !is.null(object$formula.data)
  x <- if (raw) object$formula.data else object$x
  N <- nrow(object$y)
  J <- ncol(object$y)
  xnames <- colnames(x)
  if (raw && is.null(varlist)) varlist <- formulaEffectVariables(x, effect)
  varlist <- plotVariables(varlist, xnames)
  weights <- fitWeights(object)
  if (!is.numeric(wtp.vec) || !is.null(dim(wtp.vec)) ||
      length(wtp.vec) != J || any(!is.finite(wtp.vec))) {
    stop("'wtp.vec' must be a finite numeric vector with one value per outcome.")
  }
  if (!is.logical(se) || length(se) != 1L || is.na(se)) stop("'se' must be TRUE or FALSE.")
  se.method <- NULL
  # Point-only plots require no bootstrap draws.
  if (!se) {
    se.method <- object$se.method
    if (is.null(se.method)) se.method <- if (is.null(object$cluster)) "HC1" else "CR1"
    se.method <- switch(se.method, HC = "HC0", CR = "CR0", boot = "HC0", se.method)
  }

  x.eval <- x
  against.values <- seq_len(N)
  if (!is.null(against)) {
    k <- match(against, xnames)
    if (length(k) != 1L || is.na(k) || (!raw && k == 1L) ||
        !is.numeric(x[, k]) || !is.null(dim(x[, k]))) {
      stop("'against' must name a numeric covariate.")
    }
    if (!is.numeric(t) || length(t) != 1L || !is.finite(t) || t < 1 || t != floor(t)) {
      stop("'t' must be a positive integer.")
    }
    support <- x[weights > 0, k]
    against.values <- seq(min(support), max(support), length.out = t)
    if (raw) {
      x.eval <- stats::setNames(data.frame(against.values), against)
    } else {
      x.eval <- matrix(rep(weightedColMeans(x, weights), each = t), nrow = t, ncol = ncol(x),
                       dimnames = list(NULL, xnames))
      x.eval[, k] <- against.values
    }
  }

  se.mat <- NULL
  if (is.null(against) && !se) {
    # Compute observation-level effects in a single call.
    margins <- effects.fmlogit(object, effect = effect, marg.type = "aveacr",
                               varlist = varlist, se = se.method, design = design)
    effects.mat <- wtp(margins, wtp.vec, indv.obs = TRUE)$wtp.obs
  } else {
    effects.mat <- matrix(NA_real_, nrow = nrow(x.eval), ncol = length(varlist),
                          dimnames = list(rownames(x.eval), varlist))
    if (se) se.mat <- effects.mat
    for (i in seq_len(nrow(x.eval))) {
      at <- if (raw) x.eval[i, , drop = FALSE] else x.eval[i, -1L]
      margins <- effects.fmlogit(object, effect = effect, varlist = varlist,
                                 at = at, se = se.method, R = R, progress = TRUE, design = design)
      result <- wtp(margins, wtp.vec)
      effects.mat[i, ] <- result$wtp[, "Estimate"]
      if (se) se.mat[i, ] <- result$wtp[, "Std. Error"]
    }
  }
  plot.data <- list(x = against.values, effects = effects.mat, se = se.mat, group = NULL)
  if (plot.show) {
    if (is.null(xlab)) xlab <- if (is.null(against)) "Observation" else against
    drawEffects(against.values, effects.mat, se = se.mat, mfrow = mfrow, type = type,
                xlab = xlab, ...)
  }
  invisible(plot.data)
}

# Both methods use these helpers to select variables and draw plots.
plotVariables <- function(varlist, xnames, evaluation = NULL) {
  if (is.null(varlist)) varlist <- setdiff(xnames, "(Intercept)")
  columns <- marginTerms(varlist, xnames, evaluation)
  if (!is.character(varlist) || !length(varlist) || anyNA(columns) || anyDuplicated(columns)) {
    stop("'varlist' must contain distinct, recognised covariate names.")
  }
  xnames[columns]
}

plotColumn <- function(data, column, N) {
  if (is.null(data) || nrow(data) != N || length(column) != 1L ||
      !column %in% colnames(data)) stop("Supply aligned data containing column '", column, "'.")
  data[, column]
}

drawEffects <- function(against, effects.mat, se = NULL, group = NULL, mfrow = NULL,
                        type = "p", xlab = "Observation", ylab = "Effect",
                        main = colnames(effects.mat), ylim = NULL, col = NULL,
                        pch = 1, lty = 1, cex = 1, ...) {
  n.panels <- ncol(effects.mat)
  if (is.null(mfrow)) {
    side <- ceiling(sqrt(n.panels))
    mfrow <- c(ceiling(n.panels/side), side)
  }
  if (!is.numeric(mfrow) || length(mfrow) != 2L || any(!is.finite(mfrow)) ||
      any(mfrow < 1 | mfrow != floor(mfrow))) stop("'mfrow' must contain two positive integers.")
  if (is.null(type)) type <- "l"
  type <- match.arg(type, c("p", "l", "b", "o", "h", "s", "S", "n"))
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar), add = TRUE)
  graphics::par(mfrow = mfrow)

  show.legend <- !is.null(group)
  if (is.null(group)) group <- factor(rep("All", length(against)))
  n.groups <- nlevels(group)
  if (is.null(col)) col <- seq_len(n.groups)
  col <- rep(col, length.out = n.groups)
  pch <- rep(pch, length.out = n.groups)
  lty <- rep(lty, length.out = n.groups)
  main <- rep(main, length.out = n.panels)

  for (panel in seq_len(n.panels)) {
    limits <- if (is.null(ylim)) {
      range(0, effects.mat[, panel],
            if (!is.null(se)) c(effects.mat[, panel] - se[, panel],
                                effects.mat[, panel] + se[, panel]), finite = TRUE)
    } else ylim
    graphics::plot(against, effects.mat[, panel], type = "n", xlab = xlab, ylab = ylab,
                   main = main[panel], ylim = limits, ...)
    graphics::abline(h = 0, col = "grey70", lty = 3)
    for (level in seq_len(n.groups)) {
      i <- which(group == levels(group)[level] & is.finite(effects.mat[, panel]))
      i <- i[order(against[i])]
      if (!is.null(se)) {
        graphics::segments(against[i], effects.mat[i, panel] - se[i, panel],
                           against[i], effects.mat[i, panel] + se[i, panel], col = col[level])
      }
      graphics::points(against[i], effects.mat[i, panel], type = type,
                       col = col[level], pch = pch[level], lty = lty[level], cex = cex)
    }
    if (show.legend) {
      graphics::legend("topright", legend = levels(group), col = col,
                       pch = if (type %in% c("l", "s", "S")) NA else pch,
                       lty = if (type == "p") 0 else lty, bty = "n")
    }
  }
}
