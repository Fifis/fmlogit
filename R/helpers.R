#' @importFrom Rdpack reprompt

# Register methods without importing their generics, also on R < 3.6.
.onLoad <- function(libname, pkgname) {
  stats.methods <- list(effects = effects.fmlogit, coef = coef.fmlogit,
                        nobs = nobs.fmlogit, weights = weights.fmlogit,
                        logLik = logLik.fmlogit, confint = confint.fmlogit)
  stats.ns <- asNamespace("stats")
  for (generic in names(stats.methods)) {
    registerS3method(generic, "fmlogit", stats.methods[[generic]], envir = stats.ns)
  }
  registerS3method("coef", "fmlogit.margins", coef.fmlogit.margins, envir = stats.ns)
  registerS3method("vcov", "fmlogit.margins", vcov.fmlogit.margins, envir = stats.ns)
  registerSandwichMethods()
}

asterisk <- function(p.value, sigcode = c(0.10, 0.05, 0.01, 0.001)) {
  stopifnot(length(sigcode) > 0, all(diff(sigcode) < 0), !anyNA(sigcode))

  n.codes <- length(sigcode)
  code.index <- 0:n.codes

  symbols <- if (n.codes <= 3) {
    strrep("*", code.index)
  } else if (n.codes == 4) {
    c("", ".", strrep("*", seq_len(n.codes - 1)))
  } else {
    paste0(strrep("*", code.index %/% 2), ifelse(code.index %% 2 == 1, ".", ""))
  }

  level <- n.codes - findInterval(p.value, rev(sigcode), left.open = TRUE)
  symbols[level + 1]
}

# Validate the draw settings shared by bootstrap and Krinsky-Robb inference.
validateSimulation <- function(R, seed, method) {
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) ||
      R < 2 || R != floor(R) || R > .Machine$integer.max) {
    stop("'R' must be an integer of at least two for ", method, " inference.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                       seed != trunc(seed) || abs(seed) > .Machine$integer.max)) {
    stop("'seed' must be an integer or NULL.")
  }
}

# Return a cleanup function for local seeding, including an initially absent seed.
preserveSeed <- function() {
  has.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has.seed) seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  function() {
    if (has.seed) assign(".Random.seed", seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
}

# Shared notation: y is N x J, x is N x K with the intercept first, and beta
# is J x K with beta_1 = 0. theta stacks K coefficients for each outcome 2, ..., J.
# eta_ij = x_i' beta_j is the linear index; p_ij is the conditional mean share,
# called xi_k(x; beta) in Mullahy (2015), with his outcome index k renamed j.
# xi does not denote the linear index.
softmax <- function(theta, x, J) {
  K <- ncol(x)
  beta <- rbind(rep(0, K), matrix(theta, nrow = J-1L, ncol = K, byrow = TRUE))

  eta <- tcrossprod(x, beta)  # N x J
  normalised <- softmaxEta(eta)
  list(p = normalised$p, beta = beta, eta = eta, log.denom = normalised$log.denom)
}

# Subtract each row maximum before exponentiating; both vectors recycle by column.
softmaxEta <- function(eta) {
  shift <- eta[, 1L]
  for (j in seq_len(ncol(eta))[-1L]) shift <- pmax(shift, eta[, j])
  numerator <- exp(eta - shift)
  denominator <- rowSums(numerator)
  list(p = numerator/denominator, log.denom = shift + log(denominator))
}

# The same two-sided normal approximation is used for coefficients and effects.
waldTable <- function(est, se) {
  z <- est/se
  cbind(Estimate = est, `Std. Error` = se, `z value` = z,
        `Pr(>|z|)` = 2*stats::pnorm(abs(z), lower.tail = FALSE))
}

# Post-estimation inherits the retained observation weights from the fit.
fitWeights <- function(object) {
  N <- nrow(object$x)
  weights <- object$weights
  if (is.null(weights)) weights <- rep(1, N)
  if (!is.numeric(weights) || length(weights) != N ||
      any(!is.finite(weights)) || any(weights < 0) || !any(weights > 0)) {
    stop("'object$weights' must be finite, non-negative and aligned with 'object$x', ",
         "with at least one weight > 0.")
  }
  weights
}

# Average each column over the distribution represented by the weights.
weightedColMeans <- function(x, weights) {
  weights <- weights/max(weights)  # Keep the normalising sum finite.
  colSums(x * (weights/sum(weights)))
}

# Correct storage rounding, warn if the shares do not add up to one within tolerance
normaliseShares <- function(y) {
  if (any(!is.finite(y)))
    stop("'y' must contain finite shares.")
  if (any(y < 0))
    stop("'y' must contain non-negative shares in [0, 1].")
  if (any(y > 1))
    stop("'y' must contain shares in [0, 1], but 'y' contains shares greater than one. ",
         "Check the data -- did you supply raw levels instead of probabilities?")
  totals <- rowSums(y)
  if (any(totals == 0) || any(!is.finite(totals)))
    stop("There are rows of 'y' with all zero probabilities or invalid (non-finite) entries; ",
         "cannot re-normalise.")
  if (any(abs(totals - 1) > 1e-6))
    warning("Row totals of 'y' deviate from 1 by more than 1e-6. Check the data. ",
            "Re-normalising and proceeding...")
  y / totals
}
