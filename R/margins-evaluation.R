# Resolve the evaluation design once, keeping the estimation sample and its weights fixed.
marginEvaluations <- function(object, weights, varlist, at, by, endpoints, effect, marg.type) {
  x <- object$x
  profiles <- marginProfiles(at, colnames(x)[-1L], marg.type)
  groups <- marginGroups(object, by)
  n.profiles <- nrow(profiles)
  endpoints <- marginEndpoints(x, weights, varlist, endpoints, n.profiles, effect)

  design <- lapply(groups, function(rows) {
    x.group <- x[rows, , drop = FALSE]
    group.weights <- weights[rows]
    if (!any(group.weights > 0)) stop("Each 'by' group must have positive total weight.")
    if (marg.type == "atmean") {
      x.group <- rbind(weightedColMeans(x.group, group.weights))
      x.group[, 1L] <- 1
      group.weights <- 1
    } else {
      group.weights <- group.weights/max(group.weights)
      group.weights <- group.weights/sum(group.weights)
    }
    list(x = x.group, weights = group.weights, rows = rows)
  })
  cells <- expand.grid(profile = seq_len(n.profiles), group = seq_along(groups),
                       KEEP.OUT.ATTRS = FALSE)
  evaluations <- lapply(seq_len(nrow(cells)), function(i) {
    profile <- cells$profile[i]
    evaluation <- design[[cells$group[i]]]
    for (variable in colnames(profiles)) evaluation$x[, variable] <- profiles[profile, variable]
    if (length(endpoints)) {
      evaluation$endpoints <- t(vapply(endpoints, function(ends) ends[profile, ], numeric(2L)))
    }
    evaluation
  })

  profile.names <- if (is.null(dim(at))) rep(NA_character_, nrow(cells))
    else rownames(profiles)[cells$profile]
  group.names <- if (is.null(by)) rep(NA_character_, nrow(cells))
    else names(groups)[cells$group]
  evaluation <- data.frame(Term = rep(varlist, times = nrow(cells)),
    Profile = rep(profile.names, each = length(varlist)),
    Group = rep(group.names, each = length(varlist)), stringsAsFactors = FALSE)
  labels <- evaluation$Term
  if (!is.null(dim(at))) labels <- paste(labels, evaluation$Profile, sep = " @ ")
  if (!is.null(by)) labels <- paste(labels, evaluation$Group, sep = " / ")
  rownames(evaluation) <- make.unique(labels)

  resolved <- if (marg.type == "atmean") {
    do.call(rbind, lapply(evaluations, function(e) e$x[, -1L, drop = FALSE]))
  } else NULL
  contrasts <- if (length(endpoints)) {
    do.call(rbind, lapply(evaluations, function(e) e$endpoints))
  } else NULL
  if (!is.null(contrasts)) dimnames(contrasts) <- list(rownames(evaluation), c("From", "To"))
  list(design = evaluations, evaluation = evaluation, profiles = resolved, contrasts = contrasts)
}

marginProfiles <- function(at, xnames, marg.type) {
  if (is.null(at)) return(matrix(numeric(), 1L, 0L))
  if (is.null(dim(at))) {
    columns <- names(at)
    if (is.null(columns)) {
      if (marg.type != "atmean") {
        stop("An unnamed 'at' vector is only supported for 'marg.type = \"atmean\"'.")
      }
      if (!is.numeric(at) || length(at) != length(xnames) || any(!is.finite(at))) {
        stop("'at' must contain K - 1 finite numeric values, excluding the intercept.")
      }
      columns <- xnames
    }
    at <- matrix(at, nrow = 1L, dimnames = list(NULL, columns))
  } else at <- as.matrix(at)
  columns <- colnames(at)
  if (!is.numeric(at) || !nrow(at) || any(!is.finite(at)) ||
      length(columns) != ncol(at) || anyDuplicated(columns) || !all(columns %in% xnames)) {
    stop("'at' must supply finite numeric values named by non-intercept design columns.")
  }
  if (is.null(rownames(at))) rownames(at) <- as.character(seq_len(nrow(at)))
  at
}

marginGroups <- function(object, by) {
  rows <- seq_len(nrow(object$x))
  if (is.null(by)) return(list(rows))
  if (is.character(by) && length(by) == 1L && by %in% colnames(object$x)) {
    by <- object$x[, by]
  }
  if (!is.atomic(by) || !is.null(dim(by))) stop("'by' must be a grouping vector.")
  if (length(by) != length(rows) && isTRUE(length(by) == object$n.original)) {
    by <- by[object$row.no]
  }
  if (length(by) != length(rows) || anyNA(by)) {
    stop("'by' must name a design column or supply a group for each original or retained row.")
  }
  split(rows, factor(by, levels = unique(by)))
}

marginEndpoints <- function(x, weights, varlist, endpoints, n.profiles, effect) {
  if (effect == "marginal") {
    if (!is.null(endpoints)) stop("'endpoints' requires 'effect = \"discrete\"'.")
    return(NULL)
  }
  if (!is.null(endpoints) &&
      (!is.list(endpoints) || length(names(endpoints)) != length(endpoints) ||
       anyDuplicated(names(endpoints)) || !all(names(endpoints) %in% setdiff(varlist, "(Intercept)")))) {
    stop("'endpoints' must be a named list for the selected non-intercept covariates.")
  }
  lapply(varlist, function(variable) {
    ends <- endpoints[[variable]]
    if (is.null(ends)) ends <- range(x[weights > 0, variable])
    if (is.numeric(ends) && is.null(dim(ends)) && length(ends) == 2L) {
      ends <- cbind(rep(ends[1L], n.profiles), rep(ends[2L], n.profiles))
    } else ends <- as.matrix(ends)
    if (!is.numeric(ends) || !identical(dim(ends), c(n.profiles, 2L)) || any(!is.finite(ends))) {
      stop("Each entry in 'endpoints' must give two finite values or a from/to pair per profile.")
    }
    ends
  })
}
