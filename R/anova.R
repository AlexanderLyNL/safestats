#' Safe Anytime-Valid One-Way Anova
#'
#' To compute equality of all means in K groups. Still in beta stage.
#'
#' @param outcome,group character strings, the names of the columns of data
#' with the outcome and the group. An alternative to the formula:
#' \code{saviAnovaOne(data=dat, outcome="y", group="g")}.
#' @param formula a formula of the form lhs ~ rhs where lhs is a
#' numeric variable giving the data values and rhs a factor with at
#' least two levels/groups.
#' @param data a data frame (or similar: see model.frame()) containing
#' the variables in the formula. By default the variables are taken
#' from environment(formula).
#' @param designObj an object obtained from \code{\link{designSaviAnova}()},
#' which specifies the parameter g of the multivariate Gaussian prior.
#' If no designObj is given, then a pilot test is computed based on a default
#' designObj, see \code{\link{designSaviAnova}()}, and a warning is given.
#' @param subset an optional vector specifying a subset of observations
#' to be used.
#' @param na.action a function which indicates what should happen when
#' the data contain NAs. Defaults to getOption("na.action").
#' @param sigma numeric > 0 if a population standard deviation is assumed
#' to be known. Default \code{NULL} to convey that the it is unknown.
#' @param sequential a logical indicating whether a sequential analysis
#' should be performed, that is, whether the e-value should be computed after
#' each observation, in the order of the rows of the data. Default \code{NULL}
#' implies \code{TRUE} if there are at most 200 observations.
#' @param reference character string or integer, the name or index of the
#' reference group of the confidence sequences of the mean differences that
#' are printed, see \code{\link{saviContrasts}()}. Default \code{NULL} for
#' the first group. This has no effect on the e-value.
#' @param ciValue numeric in (0, 1), the coverage of these confidence
#' sequences. Default \code{NULL} for 1-alpha of the design.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns an object of class 'saviTest', see
#' \code{\link{saviAncovaOne}()}, with the group means as estimates.
#' @export
#'
#' @examples
#' # Data
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   height = c(
#'     c(12, 14, 11, 13, 12, 15, 13, 11, 14, 12), # Control group
#'     c(18, 20, 19, 22, 21, 20, 17, 19, 21, 23), # Fertiliser A group
#'     c(15, 17, 16, 15, 18, 14, 16, 17, 15, 16)  # Fertiliser B group
#'   )
#' )
#'
#' designObj <- designSaviAnova(deltaMin=0.5, K=3)
#'
#' res <- saviAnovaOne(height ~ treatment, data = plantData,
#'                      designObj=designObj)
#' res
#'
#' # Without a designObj a pilot test is computed
#' saviAnovaOne(height ~ treatment, data = plantData)
saviAnovaOne <- function(formula, data, designObj=NULL,
                          subset, na.action, sigma=NULL,
                          sequential=NULL, outcome=NULL, group=NULL,
                          reference=NULL, ciValue=NULL, ...) {

  # Note: Without a formula the columns are given by name, which a front
  # end such as JASP does
  if (missing(formula) && !is.null(outcome)) {
    if (!missing(subset) || !missing(na.action))
      saviStop("subset and na.action are only available with a formula.")

    return(saviAnovaOne(
      buildSaviOneWayFormula("outcome"=outcome, "group"=group), "data"=data,
      "designObj"=designObj, "sigma"=sigma, "sequential"=sequential,
      "reference"=reference, "ciValue"=ciValue, ...))
  }

  checkSaviOneWayFormula(if (missing(formula)) NULL else formula)

  # Note: Prepare calling stats::model.frame instead of saviAnovaOne
  #
  matchedCall <- match.call(expand.dots = FALSE)

  if (!missing(data) && is.matrix(data))
    matchedCall[["data"]] <- as.data.frame(data)

  argIndex <- match(c("formula", "data", "subset", "na.action"),
                    names(matchedCall), 0L)
  matchedCall <- matchedCall[c(1L, argIndex)]
  matchedCall[[1L]] <- quote(stats::model.frame)

  modelFrame <- eval(matchedCall, parent.frame())

  # Naming
  dataName <- paste(names(modelFrame), collapse=" by ")

  # Note: Checking the model frame is separate from the computations, and
  # shared with saviAncovaOne()
  checkedFrame <- checkSaviOneWayModelFrame(modelFrame)
  response <- checkedFrame[["response"]]
  groupingFactor <- checkedFrame[["groupingFactor"]]

  # Note: The anova is the ancova without covariates, see saviAnovaStat()
  # for the version based on the sums and sums of squares per group
  #
  result <- saviOneWayHelper(
    "response"=response, "groupingFactor"=groupingFactor,
    "nuisanceMatrix"=matrix(1, nrow=length(response), ncol=1L),
    "designObj"=designObj, "sigma"=sigma,
    "sequential"=sequential, "testName"="Anova", "dataName"=dataName)

  # Note: For update(): the new rows are built with the same formula
  result[["analysisSettings"]] <- c(result[["analysisSettings"]], list(
    "formula"=stats::formula(attr(modelFrame, "terms")),
    "group"=names(modelFrame)[2L], "covariateLabels"=character(0),
    "xlevels"=NULL))

  # Note: Checked here, used by print() and saviContrasts()
  checkSaviReference(reference, levels(groupingFactor))
  result[["analysisSettings"]][["reference"]] <- reference
  result[["analysisSettings"]][["ciValue"]] <- ciValue

  result[["call"]] <- sys.call()
  return(result)
}

#' Safe Anytime-Valid One-Way Anova based on summary statistics
#'
#' To compute equality of all means in K groups. Still in beta stage.
#'
#' @inheritParams saviAnovaOne
#' @param sumX vector of numerics representing the sum of the observations
#' of the K groups
#' @param n vector of integers representing the sample sizes of the K groups
#' @param sumSquares vector of numerics representing the sum of the
#' square of the observations of the K groups
#' @param parameter numeric > 0 representing the scaling g in the
#' multivariate Gaussian prior
#'
#' @returns a list with the e-value
#' @export
#'
#' @examples
#' saviAnovaStat(1:6, 1:6, (1:6)^2, parameter=1)
saviAnovaStat <- function(sumX, n, sumSquares=NULL,
                          parameter, sigma=NULL) {
  if (is.list(sumX)) sumX <- unlist(sumX)
  if (is.list(n)) n <- unlist(n)

  K <- length(sumX)

  if (length(n)!=K)
    saviStop("There are K=", K, " cumulative sums, but only ",
         length(n), " number of sample sizes.")

  nPlus <- sum(n)
  qVec <- n/nPlus

  QBig <- diag(qVec) - qVec %*% t(qVec)
  Q <- QBig[(2:K), (2:K)]

  J <- matrix(1/2, nrow=K-1, ncol=K-1)
  diag(J) <- 1
  Id <- diag(K-1)
  N <- nPlus * Q

  xBar <- sumX/n

  xBarDiff <- xBar-xBar[1]
  xBarDiff <- xBarDiff[2:K]

  g <- parameter

  rescaleMatrix <- Id+g*(J %*% N)

  logDet <- -1/2*log(det(rescaleMatrix))

  if (is.null(sigma)) {
    if (is.list(sumSquares)) sumSquares <- unlist(sumSquares)

    ssWithin <- sum(sumSquares - n*xBar^2)

    altScaleMatrix <- N %*% solve(rescaleMatrix)

    logEValue <- logDet+(nPlus-1)/2*(
      log(ssWithin+t(xBarDiff) %*% N %*% xBarDiff)-
        log(ssWithin+t(xBarDiff) %*% altScaleMatrix %*% xBarDiff)
    )
  } else if (!is.null(sigma)) {
    if (sigma <= 0)
      saviStop("Given sigma non-positive.")

    xBarDiff <- xBarDiff/sigma

    altScaleMatrix <- t(N) %*% solve(rescaleMatrix) %*% J %*% N

    g/2*xBarDiff+t(xBarDiff)

    logEValue <- logDet+g/2*t(xBarDiff) %*% altScaleMatrix %*% xBarDiff
  }

  return(list("eValue"=exp(logEValue)))
}
