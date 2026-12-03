#' Dutch municipal budget shares in 2005
#'
#' Budget shares and municipal covariates from the example distributed with
#' Maarten L. Buis's Stata \pkg{fmlogit} module. The original file credits
#' Statistics Netherlands (CBS) as its source and identifies 2005 as the
#' year of the expenditure data.
#'
#' @format A data frame with 429 rows and 12 variables:
#' \describe{
#'   \item{muni}{Municipality name. One row contains the original source credit.}
#'   \item{houseval}{Average house value, in units of 100,000 euros.}
#'   \item{popdens}{Population density, in thousands of persons per square kilometre.}
#'   \item{noleft}{Indicator equal to one when no left party is in the city government.}
#'   \item{minorityleft}{Indicator equal to one when left parties are a minority
#'     in the city government.}
#'   \item{governing}{Proportion of the budget spent on governing.}
#'   \item{safety}{Proportion of the budget spent on safety.}
#'   \item{education}{Proportion of the budget spent on education.}
#'   \item{recreation}{Proportion of the budget spent on recreation.}
#'   \item{social}{Proportion of the budget spent on social work.}
#'   \item{urbanplanning}{Proportion of the budget spent on urban planning.}
#'   \item{tot}{Total budget, in units of 10 million euros.}
#' }
#'
#' @details
#' The supplied data are preserved, including missing values, zeros, and Stata
#' metadata attributes containing variable labels and the source note. There
#' are 428 municipality records and one source-credit row, whose model variables
#' are incomplete. The credit names CBS in Voorburg/Heerlen and bears the date
#' 28 July 2006. Neither the note nor the SSC example identifies the original
#' CBS table.
#'
#' The six expenditure shares add up to one apart from storage rounding.
#' The example below leaves \code{governing} first, making it the baseline
#' with zero coefficients, and retains 392 complete observations.
#' Both political indicators are zero for the majority-left reference category
#' in the Stata example.
#'
#' Buis's published Stata output reports a quasi-log-likelihood of
#' -673.12025. The example uses the same outcome and covariate order, with an
#' intercept added as the first design column. Its comments give the published
#' Stata values. The R results are close, but numerical tolerances, share
#' renormalisation and robust-covariance conventions can produce small
#' differences. These are historical published results, not a fresh Stata run.
#'
#' @source
#' Statistics Netherlands (CBS), credited in the original dataset:
#' \url{https://www.cbs.nl/en-gb}.
#'
#' The Stata example data are distributed through SSC/RePEc with Buis's
#' \pkg{fmlogit} module:
#' \url{http://fmwww.bc.edu/repec/bocode/c/citybudget.dta}.
#'
#' @references
#' Buis, M. L. (2008). \emph{FMLOGIT: Stata module fitting a fractional
#' multinomial logit model by quasi maximum likelihood}. Statistical Software
#' Components S456976, Boston College Department of Economics. Revised
#' 16 February 2017. \url{https://ideas.repec.org/c/boc/bocode/s456976.html}.
#'
#' Buis, M. L. \emph{fmlogit: description and worked example}.
#' \url{https://www.maartenbuis.nl/software/fmlogit.html}.
#'
#' @examples
#' data(citybudget)
#' ynames <- c("governing", "safety", "education", "recreation",
#'             "social", "urbanplanning")
#' xnames <- c("minorityleft", "noleft", "houseval", "popdens")
#' y <- as.matrix(citybudget[, ynames])
#' x <- citybudget[, xnames]
#'
#' fit <- fmlogit(y, x, method = "BFGS", reltol = 1e-10, se = "HC1", print.level = 0)
#' fit$count["Obs"]  # Published Stata value: 392.
#' fit$likelihood    # Published Stata value: -673.12025.
#'
#' # Safety-equation coefficients from the published Stata example,
#' # reordered here to put the intercept first:
#' # (Intercept)   0.7489800
#' # minorityleft  0.1893638
#' # noleft        0.0825420
#' # houseval     -0.1400078
#' # popdens       0.0115814
#' fit$estimates$safety[, "Estimate"]
#'
#' # Published Stata robust SE for minorityleft: 0.0596067.
#' # The R standard error uses the default HC1 finite-sample adjustment.
#' fit$estimates$safety["minorityleft", "Std. Error"]
#'
#' @keywords datasets
"citybudget"
