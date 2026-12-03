# The displayed call describes the outcome shares and the fitted design columns.
modelFormula <- function(y, x) {
  ynames <- colnames(y)
  ynames[1L] <- paste0(ynames[1L], "*")
  paste0("(", paste(ynames, collapse = ", "), ") ~ ",
          paste(colnames(x), collapse = " + "))
}

#' Print fractional multinomial logit models and effects
#'
#' Display the model specification and coefficients for every outcome,
#' including the baseline, whose coefficients are fixed at zero. An asterisk
#' marks the baseline outcome in the pseudo formula.
#' Marginal effects and their valued aggregates are displayed in a compact
#' table, preceded by a sentence describing their evaluation and a statement
#' of the SE method. Aggregate displays also show the supplied outcome values.
#'
#' @param x An object of class \code{"fmlogit"},
#'   \code{"fmlogit.margins"}, or \code{"fmlogit.wtp"}.
#' @param digits Number of significant digits to display.
#' @param ... Further arguments passed to the corresponding table-printing
#'   function.
#' @return The input object, invisibly.
#' @seealso \code{\link{summary.fmlogit}}
#' @export
#' @examples
#' sim <- simulatedShares(N = 100, J = 3, K = 3)
#' fit <- fmlogit(sim$y.dirichlet, sim$x, print.level = 0)
#' fit
#' margins <- effects.fmlogit(fit, marg.type = "aveacr", se = "HC1")
#' margins
#' values <- c(100, 200, 300)
#' wtp(margins, wtp.vec = values)
print.fmlogit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", modelFormula(x$y, x$x), "\n\nCoefficients:\n", sep = "")
  print.default(t(x$coefficient), digits = digits, ...)
  cat("\n")
  invisible(x)
}

#' @rdname print.fmlogit
#' @export
print.fmlogit.margins <- function(x, digits = 3L, ...) {
  print(summary(x, digits = digits), ...)
  invisible(x)
}

# Coefficients and effects share the same inference metadata.
printInference <- function(info, margins = FALSE) {
  method <- switch(info$method, boot = "bootstrap", none = "not computed", info$method)
  if (info$method %in% c("KR0", "KR1")) method <- paste("Krinsky-Robb", info$method)
  if (identical(info$method, "KR")) method <- "Krinsky-Robb"
  details <- character()
  if (margins && info$method %in% c("HC0", "HC1", "CR0", "CR1")) {
    details <- method
    method <- "delta method"
  }
  if (info$method %in% c("CR0", "CR1")) details <- c(details, paste(info$clusters, "clusters"))
  if (info$method %in% c("KR0", "KR1", "KR")) {
    if (!is.null(info$R)) details <- paste(info$R, "draws")
    covariance <- info$coefficient.method
    if (length(covariance)) details <- c(details, paste(covariance, "coefficient covariance"))
    if (isTRUE(info$coefficient.method %in% c("CR0", "CR1"))) {
      details <- c(details, paste(info$clusters, "clusters"))
    }
  }
  if (info$method == "boot") {
    replications <- info$replications
    if (is.null(replications)) replications <- info$R
    details <- paste(replications, "successful refits")
    if (!is.null(info$clusters)) details <- c(details, paste(info$clusters, "clusters"))
    if (isTRUE(info$failed > 0L)) details <- c(details, paste(info$failed, "failed"))
  }
  cat("Standard errors: ", method,
      if (length(details)) paste0(" (", paste(details, collapse = "; "), ")"), "\n", sep = "")
}

#' @rdname print.fmlogit
#' @export
print.fmlogit.wtp <- function(x, digits = 3L, ...) {
  print(summary(x, digits = digits), ...)
  invisible(x)
}

# Format a display copy, keeping the stored effect estimates and p-values numeric.
printEffects <- function(x, digits, signif.stars = FALSE, ...) {
  if (x$add.info) {
    cat("\n", paste(strwrap(x$description), collapse = "\n"), "\n", sep = "")
    if (length(x$at)) {
      profile <- paste(names(x$at),
                        vapply(x$at, format, character(1), digits = digits, trim = TRUE), sep = " = ")
      cat(paste(strwrap(paste("Reference profile:", paste(profile, collapse = ", "))),
                 collapse = "\n"), "\n", sep = "")
    }
    if (length(x$values)) {
      values <- paste(names(x$values),
                       vapply(x$values, format, character(1), digits = digits, trim = TRUE), sep = " = ")
      cat(paste(strwrap(paste("Outcome values:", paste(values, collapse = ", "))),
                 collapse = "\n"), "\n", sep = "")
    }
    printInference(x$inference, margins = TRUE)
    cat("\n")
  }
  tab <- x$table
  if (!is.null(x$contrasts)) {
    endpoints <- x$contrasts[tab$Term, , drop = FALSE]
    contrast <- paste(format(endpoints[, 1L], digits = digits, trim = TRUE), "->",
                       format(endpoints[, 2L], digits = digits, trim = TRUE))
    labels <- intersect(c("Term", "Outcome"), names(tab))
    tab <- data.frame(tab[labels], Contrast = contrast, tab[setdiff(names(tab), labels)],
                       check.names = FALSE, stringsAsFactors = FALSE)
  }
  for (column in names(tab)[vapply(tab, is.numeric, logical(1))]) {
    tab[[column]] <- format(signif(tab[[column]], digits), trim = TRUE)
  }
  if ("Pr(>|z|)" %in% names(tab)) {
    p.values <- x$table[["Pr(>|z|)"]]
    tab[["Pr(>|z|)"]] <- format.pval(p.values, digits = digits)
    if (signif.stars) tab$Signif. <- asterisk(p.values)
  }
  print(tab, row.names = FALSE, right = TRUE, quote = FALSE, ...)
  cat("\n")
}
