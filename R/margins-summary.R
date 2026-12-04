# An exact column label selects one effect; a raw term selects it in each scenario.
marginTerms <- function(varlist, xnames, evaluation = NULL) {
  if (!length(varlist)) return(seq_along(xnames))
  columns <- match(varlist, xnames)
  if (is.null(evaluation) || !anyNA(columns)) return(columns)
  terms <- evaluation[xnames, "Term"]
  unlist(lapply(seq_along(columns), function(k) {
    if (!is.na(columns[k])) return(columns[k])
    selected <- which(terms == varlist[k])
    if (length(selected)) selected else NA_integer_
  }), use.names = FALSE)
}

# Describe the fixed evaluation data used by every effect-inference method.
marginSpecification <- function(object, varlist, aggregate = FALSE) {
  out <- list(description = if (aggregate) "The table reports effects on the valued aggregate."
               else "The table reports effects on expected outcome shares.",
               at = NULL, contrasts = NULL,
               nobs = if (is.null(object$weights)) NULL else length(object$weights))
  if (is.null(object$model) || is.null(object$specification)) return(out)

  x <- object$model$x
  specification <- object$specification
  grouped <- !is.null(specification$by)
  discrete <- identical(specification$effect, "discrete")
  raw <- !isTRUE(specification$design) && !is.null(object$model$formula.data)
  if (!is.null(object$evaluation)) out$evaluation <- object$evaluation[varlist, , drop = FALSE]
  description <- if (discrete) {
    endpoints <- if (!raw && is.null(specification$endpoints)) "from each covariate's minimum to its maximum"
                 else "between the displayed endpoints"
    paste("Changes in", if (aggregate) "the valued aggregate" else "expected shares", endpoints)
  } else if (aggregate) "Marginal effects on the valued aggregate"
  else "Marginal effects on expected shares"

  if (specification$marg.type == "aveacr") {
    evaluation <- if (grouped) "within each group" else paste("over", nrow(x), "observations")
    out$description <- paste(description, "are averaged", evaluation, "using the model weights.")
    if (!is.null(specification$at)) {
      out$description <- paste(out$description, "The supplied values are set for every row.")
    }
  } else {
    at.mean <- is.null(specification$at)
    profiles <- object$profiles
    if (is.null(profiles)) {
      # Older margins objects only retain the supplied profile.
      out$at <- if (at.mean) weightedColMeans(x[, -1L, drop = FALSE], fitWeights(object$model))
                else specification$at
      names(out$at) <- colnames(x)[-1L]
    } else {
      out$profiles <- profiles
      if (nrow(profiles) == 1L) {
        out$at <- if (raw) as.list(profiles[1L, , drop = FALSE])
                  else stats::setNames(as.numeric(profiles[1L, ]), colnames(profiles))
      }
    }
    evaluation <- if (at.mean) {
      covariates <- if (discrete) "other covariates" else "covariates"
      if (raw) paste0("a profile of weighted means and most common categories",
                      if (grouped) " within each group", ".")
      else if (grouped) paste("the weighted means of the", covariates, "within each group.")
      else paste0("the weighted mean of the ", covariates, ".")
    } else if (length(out$at) || is.null(profiles)) "the supplied covariate profile."
    else "the supplied covariate profiles."
    out$description <- paste(description, "are evaluated at", evaluation)
  }
  if (!is.null(object$contrasts)) {
    out$contrasts <- object$contrasts[varlist, , drop = FALSE]
  } else if (discrete) {
    positive <- fitWeights(object$model) > 0
    out$contrasts <- t(vapply(varlist, function(variable) range(x[positive, variable]), numeric(2L)))
    dimnames(out$contrasts) <- list(varlist, c("From", "To"))
  }
  out
}
