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
  averaging.weights <- weights/sum(weights)
  observed <- colSums(y*averaging.weights)
  response <- cbind(
    Observed = observed,
    Fitted = colSums(model$p*averaging.weights),
    RMSE = sqrt(colSums((y - model$p)^2*averaging.weights)),
    `Pr(y=0)` = colSums((y == 0)*averaging.weights),
    `Pr(y=1)` = colSums((y == 1)*averaging.weights)
  )

  positive.y <- y > 0
  share <- y[positive.y]
  log.share <- log(share)
  deviance <- function(log.p) {
    terms <- matrix(0, N, J)
    terms[positive.y] <- share*(log.share - log.p[positive.y])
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
