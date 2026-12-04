# Save the row-level inputs, including variables inside transformed terms.
formulaData <- function(terms, data, n) {
  raw <- data.frame(row.names = seq_len(n))
  for (variable in all.vars(stats::delete.response(terms))) {
    value <- if (variable %in% names(data)) data[[variable]]
      else get0(variable, envir = environment(terms), inherits = TRUE)
    if (NROW(value) == n) raw[[variable]] <- value
  }
  raw
}

# A fitted model frame already contains its transformed terms. New data use
# the saved prediction calls, levels and contrasts to obtain those same terms.
formulaDesign <- function(object, newdata, fitting = FALSE) {
  terms <- object$terms
  if (fitting) {
    frame <- newdata
  } else {
    if (!is.data.frame(newdata) && !is.matrix(newdata)) {
      stop("Formula covariates must be supplied in a data frame or matrix.")
    }
    newdata <- as.data.frame(newdata, optional = TRUE, stringsAsFactors = FALSE)
    missing <- setdiff(names(object$formula.data), names(newdata))
    if (length(missing)) stop("Missing formula covariates: ", paste(missing, collapse = ", "), ".")
    # Use the fit's contrasts even when new data supply their own.
    for (variable in names(newdata)) {
      if (!is.null(attr(newdata[[variable]], "contrasts"))) attr(newdata[[variable]], "contrasts") <- NULL
    }
    terms <- stats::delete.response(terms)
    frame <- stats::model.frame(terms, data = newdata, na.action = stats::na.pass,
                                xlev = object$xlevels)
  }
  x <- stats::model.matrix(terms, data = frame, contrasts.arg = object$contrasts)
  if (!fitting) {
    if (!identical(colnames(x), colnames(object$x))) {
      stop("The formula design columns do not match those of the fitted model.")
    }
    if (!nrow(x) || nrow(x) != nrow(newdata) || any(!is.finite(x))) {
      stop("Formula covariates must produce a finite design row for each observation.")
    }
  }
  x
}
