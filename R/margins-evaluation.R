formulaEffectVariables <- function(data, effect) {
  eligible <- vapply(data, function(x) {
    is.null(dim(x)) && (is.numeric(x) ||
      (effect == "discrete" && (is.factor(x) || is.character(x) || is.logical(x))))
  }, logical(1L))
  names(data)[eligible]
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
