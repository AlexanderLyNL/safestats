#' Safe Anytime-Valid One-Way Anova
#'
#' To compute equality of all means in K groups. Still in beta stage.
#'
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
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns an object of class 'saviTest', see
#' \code{\link{saviAncovaOneB}()}, with the group means as estimates.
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
#' res <- saviAnovaOneB(height ~ treatment, data = plantData,
#'                      designObj=designObj)
#' res
#'
#' # Without a designObj a pilot test is computed
#' saviAnovaOneB(height ~ treatment, data = plantData)
saviAnovaOneB <- function(formula, data, designObj=NULL,
                          subset, na.action, sigma=NULL,
                          sequential=NULL, ...) {

  if (missing(formula) || (length(formula) != 3L))
    stop("'formula' missing or incorrect")

  if (length(attr(stats::terms(formula[-2L]), "term.labels")) != 1L)
    stop("'formula' missing or incorrect: one grouping factor is needed ",
         "on the right-hand side. For covariates see saviAncovaOneB()")

  # Note: Prepare calling stats::model.frame instead of saviAnovaOneB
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

  response <- stats::model.response(modelFrame, "numeric")

  # Note: Unused levels of the grouping factor are kept, so K is the number
  # of declared groups, also when some of them are not yet observed
  #
  groupingFactor <- modelFrame[[2L]]

  if (!is.factor(groupingFactor))
    groupingFactor <- factor(groupingFactor)

  if (nlevels(groupingFactor) < 2L)
    stop("grouping factor must have at least 2 levels")

  # Note: The anova is the ancova without covariates, see saviAnovaStat()
  # for the version based on the sums and sums of squares per group
  #
  result <- saviOneWayHelper(
    "response"=response, "groupingFactor"=groupingFactor,
    "nuisanceMatrix"=matrix(1, nrow=length(response), ncol=1L),
    "designObj"=designObj, "sigma"=sigma,
    "sequential"=sequential, "testName"="Anova", "dataName"=dataName)

  result[["call"]] <- sys.call()
  return(result)
}

#' Safe Anytime-Valid One-Way Anova based on summary statistics
#'
#' To compute equality of all means in K groups. Still in beta stage.
#'
#' @inheritParams saviAnovaOneB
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
    stop("There are K=", K, " cumulative sums, but only ",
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
      stop("Given sigma non-positive.")

    xBarDiff <- xBarDiff/sigma

    altScaleMatrix <- t(N) %*% solve(rescaleMatrix) %*% J %*% N

    g/2*xBarDiff+t(xBarDiff)

    logEValue <- logDet+g/2*t(xBarDiff) %*% altScaleMatrix %*% xBarDiff
  }

  return(list("eValue"=exp(logEValue)))
}
