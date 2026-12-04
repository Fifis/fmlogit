# Resolve the evaluation design once, keeping the estimation sample and its weights fixed.
marginEvaluations <- function(object, weights, varlist, at, by, endpoints, effect, marg.type,
                              raw = FALSE) {
  x <- if (raw) object$formula.data else object$x
  profiles <- if (raw) formulaProfiles(at, names(x), marg.type)
              else marginProfiles(at, colnames(x)[-1L], marg.type)
  groups <- marginGroups(object, by, x)
  n.profiles <- nrow(profiles)
  endpoints <- marginEndpoints(x, weights, varlist, endpoints, n.profiles, effect, raw = raw)

  design <- lapply(groups, function(rows) {
    x.group <- x[rows, , drop = FALSE]
    group.weights <- weights[rows]
    if (!any(group.weights > 0)) stop("Each 'by' group must have positive total weight.")
    if (marg.type == "atmean") {
      if (raw) {
        x.group <- formulaReference(x.group, group.weights)
      } else {
        x.group <- rbind(weightedColMeans(x.group, group.weights))
        x.group[, 1L] <- 1
      }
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
    ends <- lapply(endpoints, function(ends) ends[profile, ])
    if (length(ends)) evaluation$endpoints <- do.call(rbind, ends)
    if (raw) {
      return(formulaEvaluation(object, evaluation, profiles[profile, , drop = FALSE],
                               varlist, ends, marg.type))
    }
    for (variable in colnames(profiles)) evaluation$x[, variable] <- profiles[profile, variable]
    evaluation
  })

  grid <- !is.null(dim(at)) || n.profiles > 1L
  profile.names <- if (!grid) rep(NA_character_, nrow(cells))
    else rownames(profiles)[cells$profile]
  group.names <- if (is.null(by)) rep(NA_character_, nrow(cells))
    else names(groups)[cells$group]
  evaluation <- data.frame(Term = rep(varlist, times = nrow(cells)),
    Profile = rep(profile.names, each = length(varlist)),
    Group = rep(group.names, each = length(varlist)), stringsAsFactors = FALSE)
  labels <- evaluation$Term
  if (grid) labels <- paste(labels, evaluation$Profile, sep = " @ ")
  if (!is.null(by)) labels <- paste(labels, evaluation$Group, sep = " / ")
  rownames(evaluation) <- make.unique(labels)

  resolved <- if (marg.type == "atmean") {
    do.call(rbind, lapply(evaluations, function(e) {
      if (raw) e$profile else e$x[, -1L, drop = FALSE]
    }))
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

marginGroups <- function(object, by, x) {
  rows <- seq_len(nrow(object$x))
  if (is.null(by)) return(list(rows))
  if (is.character(by) && length(by) == 1L) {
    if (by %in% colnames(x)) by <- x[, by]
    else if (by %in% colnames(object$x)) by <- object$x[, by]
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

marginEndpoints <- function(x, weights, varlist, endpoints, n.profiles, effect, raw = FALSE) {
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
    if (is.null(ends)) {
      observed <- x[weights > 0, variable]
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

formulaEffectVariables <- function(data, effect) {
  eligible <- vapply(data, function(x) {
    is.null(dim(x)) && (is.numeric(x) ||
      (effect == "discrete" && (is.factor(x) || is.character(x) || is.logical(x))))
  }, logical(1L))
  names(data)[eligible]
}

formulaProfiles <- function(at, variables, marg.type) {
  if (is.null(at)) return(data.frame(row.names = 1L))
  if (is.null(dim(at))) {
    if (is.null(names(at))) {
      if (marg.type != "atmean" || length(at) != length(variables)) {
        stop("An unnamed 'at' vector must give all raw covariates when evaluating at the mean.")
      }
      names(at) <- variables
    }
    at <- as.list(at)
  }
  profiles <- as.data.frame(at, optional = TRUE, stringsAsFactors = FALSE)
  variables.supplied <- names(profiles)
  if (!nrow(profiles) || anyNA(profiles) || anyDuplicated(variables.supplied) ||
      !all(variables.supplied %in% variables)) {
    stop("'at' must give non-missing values named by raw covariates in the formula.")
  }
  profiles
}

formulaReference <- function(data, weights) {
  weights <- weights/max(weights)
  weights <- weights/sum(weights)
  values <- lapply(data, function(column) {
    if (is.numeric(column) && is.null(dim(column))) return(sum(column*weights))
    if (is.factor(column) || is.character(column) || is.logical(column)) {
      groups <- if (is.factor(column)) levels(column) else sort(unique(column))
      totals <- vapply(groups, function(group) sum(weights[column == group]), numeric(1L))
      return(column[match(groups[which.max(totals)], column)])
    }
    stop("The formula's reference profile requires numeric or categorical covariates.")
  })
  as.data.frame(values, optional = TRUE, stringsAsFactors = FALSE, row.names = 1L)
}

setFormulaValue <- function(data, variable, value) {
  column <- data[[variable]]
  if (is.numeric(column)) {
    if (!is.numeric(value) || any(!is.finite(value))) {
      stop("Supply finite numeric values for '", variable, "'.")
    }
  } else if (is.logical(column)) {
    if (!all(value %in% c(FALSE, TRUE))) stop("Supply logical values for '", variable, "'.")
    value <- as.logical(value)
  } else if (is.factor(column)) {
    value <- as.character(value)
    if (!all(value %in% levels(column))) stop("Unknown factor level for '", variable, "'.")
    value <- factor(value, levels = levels(column), ordered = is.ordered(column))
  } else if (is.character(column)) {
    value <- as.character(value)
  }
  data[[variable]] <- rep(value, length.out = nrow(data))
  data
}

formulaEvaluation <- function(object, evaluation, profile, varlist, endpoints, marg.type) {
  data <- evaluation$x
  for (variable in names(profile)) data <- setFormulaValue(data, variable, profile[[variable]])
  if (marg.type == "atmean") evaluation$profile <- data
  evaluation$x <- formulaDesign(object, data)

  designAt <- function(variable, value) formulaDesign(object, setFormulaValue(data, variable, value))
  if (length(endpoints)) {
    evaluation$from <- Map(function(variable, ends) designAt(variable, ends[1L]), varlist, endpoints)
    evaluation$to <- Map(function(variable, ends) designAt(variable, ends[2L]), varlist, endpoints)
  } else {
    # Approximate dx/dz once. All coefficient draws use the same local design slope.
    evaluation$slope <- lapply(varlist, function(variable) {
      centre <- data[[variable]]
      step <- .Machine$double.eps^(1/3)*pmax(abs(centre), 1)
      from <- centre - step
      to <- centre + step
      (designAt(variable, to) - designAt(variable, from))/(to - from)
    })
  }
  evaluation
}
