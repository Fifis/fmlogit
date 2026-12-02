# Diagnostics use relative weights with mean one over positive-weight rows.
# This scale is distinct from the original-weight quasi-log-likelihood.
modelFitStatistics <- function(object) {
  weights <- fitWeights(object)
  positive <- weights > 0
  y <- object$y[positive, , drop = FALSE]
  x <- object$x[positive, , drop = FALSE]
  weights <- weights[positive]/max(weights)
  weights <- weights/mean(weights)
  N <- nrow(y)
  J <- ncol(y)
  K <- ncol(x)
  model <- softmax(object$raw.estimates, x, J)
  observed <- weightedColMeans(y, weights)
  response <- cbind(
    Observed = observed,
    Fitted = weightedColMeans(model$p, weights),
    RMSE = sqrt(weightedColMeans((y - model$p)^2, weights)),
    `Pr(y=0)` = weightedColMeans(y == 0, weights),
    `Pr(y=1)` = weightedColMeans(y == 1, weights)
  )

  positive.y <- y > 0
  deviance <- function(log.p) {
    terms <- matrix(0, N, J)
    terms[positive.y] <- y[positive.y]*
      (log(y[positive.y]) - log.p[positive.y])
    2*sum(weights*rowSums(terms))
  }
  null.log.p <- matrix(log(observed), N, J, byrow = TRUE)
  fitted.log.p <- model$eta - model$log.denom

  slopes <- which(rep(seq_len(K) != 1L, J-1L))
  q <- length(slopes)
  wald <- list(statistic = NA_real_, parameter = q, p.value = NA_real_)
  if (q > 0L) {
    covariance <- object$vcov.full[slopes, slopes, drop = FALSE]
    factor <- if (all(is.finite(covariance)) && qr(covariance)$rank == q) {
      tryCatch(chol(covariance), error = function(e) NULL)
    } else NULL
    if (!is.null(factor)) {
      wald$statistic <- sum(backsolve(factor, object$raw.estimates[slopes],
                                    transpose = TRUE)^2)
      wald$p.value <- stats::pchisq(wald$statistic, q, lower.tail = FALSE)
    }
  }

  list(nobs = nrow(object$y), n.positive = N, rank = K*(J-1L),
       response = response,
       null.deviance = deviance(null.log.p),
       deviance = deviance(fitted.log.p),
       df.null = (N-1L)*(J-1L),
       df.residual = (N-K)*(J-1L),
       aic = stats::AIC(object), wald = wald)
}
