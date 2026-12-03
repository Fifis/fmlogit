# Describe the fixed evaluation data used by every effect-inference method.
marginSpecification <- function(object, varlist, aggregate = FALSE) {
  out <- list(description = if (aggregate) "The table reports effects on the valued aggregate."
               else "The table reports effects on expected outcome shares.",
               at = NULL, contrasts = NULL,
               nobs = if (is.null(object$weights)) NULL else length(object$weights))
  if (is.null(object$model) || is.null(object$specification)) return(out)

  x <- object$model$x
  weights <- fitWeights(object$model)
  specification <- object$specification
  discrete <- identical(specification$effect, "discrete")
  description <- if (discrete) {
    paste0("Changes in ", if (aggregate) "the valued aggregate" else "expected shares",
            " from each covariate's minimum to its maximum")
  } else if (aggregate) "Marginal effects on the valued aggregate"
  else "Marginal effects on expected shares"

  if (specification$marg.type == "aveacr") {
    out$description <- paste(description, "are averaged over", nrow(x),
                              "observations using the model weights.")
  } else {
    at.mean <- is.null(specification$at)
    out$at <- if (at.mean) weightedColMeans(x[, -1L, drop = FALSE], weights) else specification$at
    names(out$at) <- colnames(x)[-1L]
    evaluation <- if (at.mean) {
      paste0("the weighted mean of the ", if (discrete) "other covariates" else "covariates", ".")
    } else "the supplied covariate profile."
    out$description <- paste(description, "are evaluated at", evaluation)
  }
  if (discrete) {
    out$contrasts <- t(vapply(varlist, function(variable) {
      range(x[weights > 0, variable])
    }, numeric(2L)))
    dimnames(out$contrasts) <- list(varlist, c("From", "To"))
  }
  out
}
