# The displayed call describes the outcome shares and the fitted design columns.
modelFormula <- function(y, x) {
  ynames <- colnames(y)
  ynames[1L] <- paste0(ynames[1L], "*")
  paste0("(", paste(ynames, collapse = ", "), ") ~ ",
          paste(colnames(x), collapse = " + "))
}

#' Print a fitted fractional multinomial logit model
#'
#' Display the model specification and coefficients for every outcome,
#' including the baseline, whose coefficients are fixed at zero. An asterisk
#' marks the baseline outcome in the pseudo formula.
#'
#' @param x An object of class \code{"fmlogit"}.
#' @param digits Number of significant digits to display.
#' @param ... Further arguments passed to \code{print.default}.
#' @return The input object, invisibly.
#' @seealso \code{\link{summary.fmlogit}}
#' @export
#' @examples
#' sim <- simulatedShares(N = 100, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, print.level = 0)
#' fit
print.fmlogit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", modelFormula(x$y, x$x), "\n\nCoefficients:\n", sep = "")
  print.default(t(x$coefficient), digits = digits, ...)
  cat("\n")
  invisible(x)
}
