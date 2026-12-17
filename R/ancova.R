#' Helper functions: Check the input of the savi anova and ancova tests
#'
#' The checks of \code{\link{saviAnovaOneB}} and \code{\link{saviAncovaOneB}},
#' apart from their computations. \code{checkSaviOneWayFormula} checks the
#' formula before the data are read, and \code{checkSaviOneWayModelFrame}
#' checks the model frame that results: which term is the grouping factor,
#' that it does not interact with the covariates, and that it has at least
#' two levels. Problems are signalled as errors of class "saviInputError".
#'
#' @param formula a formula of the form \code{response ~ group} (anova) or
#' \code{response ~ group + covariates} (ancova), or \code{NULL} if missing.
#' @param modelFrame the model frame of the formula, as made by
#' \code{\link[stats]{model.frame}}.
#' @param group character, the name of the grouping factor. By default the
#' first term on the right-hand side of the formula.
#' @param wantCovariates logical, \code{TRUE} for the ancova, in which terms
#' other than the grouping factor are covariates, and \code{FALSE} for the
#' anova, which allows a single term.
#'
#' @return \code{checkSaviOneWayFormula} returns \code{invisible(TRUE)}, and
#' \code{checkSaviOneWayModelFrame} a list with response, groupingFactor (a
#' factor), group, termLabels and covariateLabels.
#' @export
#'
#' @examples
#' dat <- data.frame(y=rnorm(30), arm=gl(3, 10), age=rnorm(30))
#' checkSaviOneWayFormula(y ~ arm + age, wantCovariates=TRUE)
#' checked <- checkSaviOneWayModelFrame(
#'   stats::model.frame(y ~ arm + age, data=dat), wantCovariates=TRUE)
#' checked$covariateLabels
checkSaviOneWayModelFrame <- function(modelFrame, group=NULL,
                                      wantCovariates=FALSE) {
  modelTerms <- attr(modelFrame, "terms")
  termLabels <- attr(modelTerms, "term.labels")

  if (isTRUE(wantCovariates)) {
    if (length(termLabels) < 1L)
      saviStop("'formula' needs a grouping factor on the right-hand side")

    if (is.null(group))
      group <- termLabels[1L]

    if (!(group %in% termLabels))
      saviStop("The grouping factor '", group, "' is not a term on the ",
               "right-hand side of 'formula'")

    termFactors <- attr(modelTerms, "factors")

    if (any(termFactors[group, colnames(termFactors) != group] > 0))
      saviStop("Interactions between the grouping factor and the covariates ",
               "are not supported")

    groupingFactor <- modelFrame[[group]]
  } else {
    # The anova has one term: the second column of the model frame
    group <- names(modelFrame)[2L]
    groupingFactor <- modelFrame[[2L]]
  }

  response <- stats::model.response(modelFrame, "numeric")

  if (!is.factor(groupingFactor))
    groupingFactor <- factor(groupingFactor)

  if (nlevels(groupingFactor) < 2L)
    saviStop("grouping factor must have at least 2 levels")

  result <- list("response"=response, "groupingFactor"=groupingFactor,
                 "group"=group, "termLabels"=termLabels,
                 "covariateLabels"=setdiff(termLabels, group))
  return(result)
}

#' @rdname checkSaviOneWayModelFrame
#' @export
checkSaviOneWayFormula <- function(formula, wantCovariates=FALSE) {
  if (is.null(formula) || (length(formula) != 3L))
    saviStop("'formula' missing or incorrect")

  if (!isTRUE(wantCovariates) &&
      length(attr(stats::terms(formula[-2L]), "term.labels")) != 1L)
    saviStop("'formula' missing or incorrect: one grouping factor is needed ",
             "on the right-hand side. For covariates see saviAncovaOneB()")

  return(invisible(TRUE))
}

#' Safe Anytime-Valid One-Way Ancova
#'
#' To test equality of all means in K groups in the presence of nuisance
#' covariates, based on the labelling-invariant Gaussian mixed test martingale
#' of Theorem 4.2 of Ly, Boehm and Koolen (preprint). Still in beta stage.
#'
#' The model is \eqn{Y_t = \mu_{k_t} + \beta' z_t + \epsilon_t} with normal
#' errors, and the null hypothesis is that all \eqn{\mu_k} are equal. The
#' e-value is a test martingale with respect to the filtration of (scaled)
#' recursive residuals. Hence, it can be monitored after every observation, and
#' both the group and the covariates of the next observation may depend on the
#' past. Without covariates the result equals that of \code{\link{saviAnovaOneB}()}.
#'
#' @inheritParams saviAnovaOneB
#' @param formula a formula of the form lhs ~ group + covariates, where lhs is a
#' numeric variable giving the data values, group a factor with at least
#' two levels/groups, and covariates one or more nuisance covariates. For
#' instance, \code{height ~ treatment + age + sex}. Interactions between the
#' grouping factor and the covariates are not allowed.
#' @param group character string, the name of the grouping factor in
#' \code{formula}. Default \code{NULL}, which takes the first term on the
#' right-hand side of \code{formula} as the grouping factor.
#' @param designObj an object obtained from \code{\link{designSaviAncova}()},
#' which specifies the parameter g of the multivariate Gaussian prior
#' \eqn{N(0, g J)} on the standardised mean differences. If no designObj is
#' given, then a pilot test is computed based on a default designObj, and a
#' warning is given.
#' @param sigma numeric > 0 if a population standard deviation is assumed
#' to be known. Default \code{NULL} to convey that it is unknown.
#' @param sequential a logical indicating whether a sequential analysis
#' should be performed, that is, whether the e-value should be computed after
#' each observation, in the order of the rows of the data. Default \code{NULL}
#' implies \code{TRUE} if there are at most 200 observations.
#'
#' @return Returns an object of class 'saviTest'. An object of class 'saviTest'
#' is a list containing at least the following components:
#'
#' \describe{
#'   \item{n}{The realised sample sizes per group.}
#'   \item{eValue}{the realised e-value from the savi test.}
#'   \item{estimate}{the least-squares estimates of the mean differences
#'   with the first group, adjusted for the covariates.}
#'   \item{eValueVec}{if sequential, the e-values after each observation.}
#'   \item{n1Vec}{if sequential, the total sample sizes 1, ..., n.}
#'   \item{dataName}{a character string giving the name(s) of the data.}
#'   \item{designObj}{an object of class "saviDesign" obtained from
#'   \code{\link{designSaviAncova}()}.}
#'   \item{call}{the expression with which this function is called.}
#' }
#' @export
#'
#' @examples
#' # Data
#' set.seed(1)
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   sunHours = round(runif(30, 4, 10), 1)
#' )
#' plantData[["height"]] <- 10 + c(0, 6, 3)[plantData[["treatment"]]] +
#'   0.8*plantData[["sunHours"]] + rnorm(30)
#'
#' designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1)
#'
#' res <- saviAncovaOneB(height ~ treatment + sunHours, data = plantData,
#'                       designObj=designObj)
#' res
#'
#' # The e-value after each observation
#' plot(res)
#'
#' # Without a designObj a pilot test is computed
#' saviAncovaOneB(height ~ treatment + sunHours, data = plantData)
saviAncovaOneB <- function(formula, data, subset, na.action,
                           designObj=NULL, sigma=NULL,
                           group=NULL, sequential=NULL, ...) {

  checkSaviOneWayFormula(if (missing(formula)) NULL else formula,
                         "wantCovariates"=TRUE)

  # Note: Prepare calling stats::model.frame, as in stats::lm
  #
  matchedCall <- match.call(expand.dots = FALSE)

  if (!missing(data) && is.matrix(data))
    matchedCall[["data"]] <- as.data.frame(data)

  argIndex <- match(c("formula", "data", "subset", "na.action"),
                    names(matchedCall), 0L)
  matchedCall <- matchedCall[c(1L, argIndex)]
  matchedCall[[1L]] <- quote(stats::model.frame)

  modelFrame <- eval(matchedCall, parent.frame())
  # Note: Checking the model frame is separate from the computations, and
  # shared with saviAnovaOneB()
  checkedFrame <- checkSaviOneWayModelFrame(modelFrame, "group"=group,
                                            "wantCovariates"=TRUE)
  response <- checkedFrame[["response"]]
  groupingFactor <- checkedFrame[["groupingFactor"]]
  group <- checkedFrame[["group"]]
  termLabels <- checkedFrame[["termLabels"]]

  # Naming
  #
  covariateLabels <- setdiff(termLabels, group)
  dataName <- paste(names(modelFrame)[1L], "by", group)

  if (length(covariateLabels) > 0L)
    dataName <- paste(dataName, "adjusted for",
                      paste(covariateLabels, collapse=", "))

  # Nuisance design matrix Z_n: a constant and the covariates ----
  #
  nuisanceMatrix <- if (length(covariateLabels) > 0L) {
    stats::model.matrix(
      stats::reformulate(covariateLabels, intercept=TRUE),
      data=droplevels(modelFrame))
  } else {
    matrix(1, nrow=length(response), ncol=1L)
  }

  result <- saviOneWayHelper(
    "response"=response, "groupingFactor"=groupingFactor,
    "nuisanceMatrix"=nuisanceMatrix, "designObj"=designObj,
    "sigma"=sigma, "sequential"=sequential,
    "testName"="Ancova", "dataName"=dataName)

  result[["call"]] <- sys.call()
  return(result)
}

#' Helper function that computes the savi one-way anova or ancova test object
#'
#' Matches the data with the design object, computes the e-value, and if
#' requested the sequence of e-values in the order of the observations.
#'
#' @inheritParams saviAncovaOneB
#' @inheritParams computeAncovaProjections
#' @param response numeric vector of observations in the order of arrival.
#' @param testName character string, either "Anova" or "Ancova".
#' @param dataName character string, the name of the data.
#'
#' @returns an object of class 'saviTest'
saviOneWayHelper <- function(response, groupingFactor, nuisanceMatrix,
                             designObj=NULL, sigma=NULL,
                             sequential=NULL, testName=c("Anova", "Ancova"),
                             dataName=NULL) {
  testName <- match.arg(testName)

  n <- length(response)
  K <- nlevels(groupingFactor)
  p <- ncol(nuisanceMatrix) - 1L

  ## Check: designObj ----
  #
  if (is.null(designObj)) {
    designObj <- if (testName=="Anova")
      designSaviAnova("deltaMin"=0.5, "K"=K)
    else
      designSaviAncova("deltaMin"=0.5, "K"=K, "p"=p)

    designObj[["pilot"]] <- TRUE

    warning("No designObj given. Default test computed based on a root ",
            "mean square pairwise standardised mean difference of 1/2.")
  } else {
    if (!inherits(designObj, "saviDesign"))
      saviStop("designObj should be of class 'saviDesign', see designSavi",
           testName, "()")

    if (!(designObj[["testName"]] %in% c("Anova", "Ancova")))
      warning("The provided design is not constructed for the one-way ",
              "anova or ancova, please use designSavi", testName, "() ",
              "instead. The test results might be invalid.")

    if (!is.null(designObj[["K"]]) && designObj[["K"]] != K)
      warning("The designObj is made for K=", designObj[["K"]],
              " groups, whereas the grouping factor has K=", K, " levels.")
  }

  # Note: The e-values, and thus the design, of the anova and ancova are of
  # the same form. The name of the test follows the data.
  #
  designObj[["testName"]] <- testName
  designObj[["testType"]] <- "oneWay"

  if (isTRUE(designObj[["sigmaKnown"]]) && is.null(sigma))
    warning("The designObj is made for a known sigma, but no sigma is ",
            "given. The test for unknown sigma is computed.")

  g <- designObj[["parameter"]]

  ## Compute: eValue ----
  #
  projStats <- computeAncovaProjections(
    "y"=response, "groupingFactor"=groupingFactor,
    "nuisanceMatrix"=nuisanceMatrix)

  testResult <- saviAncovaStat(
    "rss0"=projStats[["rss0"]], "nQZ"=projStats[["nQZ"]],
    "nQRZ"=projStats[["nQRZ"]], "n"=n, "p"=p,
    "parameter"=g, "sigma"=sigma)

  ## Compute: estimates ----
  #
  groupLevels <- levels(groupingFactor)

  if (testName=="Anova") {
    estimate <- as.vector(tapply(response, groupingFactor, mean))
    names(estimate) <- paste("mean in group", groupLevels)
  } else {
    # Least-squares estimates of mu_k - mu_1 adjusted for the covariates
    #
    estimate <- tryOrFailWithNA(
      as.vector(solve(projStats[["nQZ"]], projStats[["nQRZ"]])),
      value=rep(NA_real_, K-1L))
    names(estimate) <- paste("adjusted mean difference", groupLevels[-1L],
                             "minus", groupLevels[1L])
  }

  ## Compute: Sequential ----
  #
  eValueVec <- NULL
  n1Vec <- NULL
  fpt <- NULL

  if (is.null(sequential))
    sequential <- if (n <= 200) TRUE else FALSE

  if (sequential) {
    n1Vec <- seq_len(n)
    eValueVec <- rep(1, n)

    # Note: Each observation adds one row to the running sums of squares
    # and cross-products of (1, covariates, group indicators, response),
    # from which the e-value follows, as in saviIpdMa(). The covariates and
    # the response are shifted by their first value, which leaves the
    # e-value as is, and keeps the cross-products small.
    #
    labelMatrix <- outer(as.integer(groupingFactor), 2:K, "==") + 0

    rowMatrix <- cbind(
      1,
      sweep(nuisanceMatrix[, -1L, drop=FALSE], 2L,
            nuisanceMatrix[1L, -1L, drop=TRUE]),
      labelMatrix, response-response[1L])

    crossMat <- matrix(0, nrow=ncol(rowMatrix), ncol=ncol(rowMatrix))

    for (i in n1Vec) {
      crossMat <- crossMat+tcrossprod(rowMatrix[i, ])

      # Note: The filtration is trivial for i <= p + 1, and the e-value is
      # one as long as the covariates (with a constant) are not of full rank
      #
      eValueVec[i] <- suppressWarnings(
        computeIpdMaAncovaEValue(
          "crossMat"=crossMat, "nCovariates"=p, "parameter"=g,
          "sigma"=sigma)[["eValue"]]
      )
    }

    fpt <- suppressWarnings(
      min(which(eValueVec >= 1/designObj[["alpha"]]))
    )
  }

  ### Fill: Result -----
  #
  result <- constructSaviTestObj(testName)

  nVec <- as.vector(table(groupingFactor))
  names(nVec) <- paste0("n", seq_len(K))

  result[["n"]] <- nVec
  result[["eValue"]] <- testResult[["eValue"]]
  result[["logEValue"]] <- testResult[["logEValue"]]
  result[["estimate"]] <- estimate
  result[["dataName"]] <- dataName
  result[["designObj"]] <- designObj
  result[["testType"]] <- "oneWay"
  result[["testName"]] <- testName
  result[["sigma"]] <- sigma
  result[["p"]] <- p

  result[["eValueVec"]] <- eValueVec
  result[["n1Vec"]] <- n1Vec
  result[["fpt"]] <- fpt

  result <- completeSaviObj(result)
  return(result)
}

#' Projected summary statistics for the savi one-way ancova
#'
#' Computes the quantities of Eq. (38) of Ly, Boehm and Koolen (preprint), that
#' is, the residual sum of squares under the null \eqn{Y' M Y}, the adjusted
#' information matrix \eqn{L' M L}, and \eqn{L' M Y}, where \eqn{M} projects on
#' the residuals of the least-squares regression on a constant and the
#' covariates, and \eqn{L} is the matrix of group indicators without the first
#' (reference) group.
#'
#' The projection is computed with a QR-decomposition, so the n by n matrix
#' \eqn{M} is never formed.
#'
#' @param y numeric vector of observations.
#' @param groupingFactor factor of the same length as y with at least 2 levels.
#' The first level acts as the reference group, which does not matter for the
#' e-value due to labelling invariance. Unused levels are kept, so in a
#' sequential analysis the levels should list all K groups from the start.
#' @param nuisanceMatrix numeric matrix with n rows: a column of ones and the
#' nuisance covariates. Default \code{NULL} for no covariates.
#'
#' @returns a list with rss0, nQZ, nQRZ, n and p, the number of covariates.
#' @export
#'
#' @examples
#' y <- rnorm(12)
#' groupingFactor <- factor(rep(1:3, 4))
#' z <- cbind(1, rnorm(12))
#' computeAncovaProjections(y, groupingFactor, z)
computeAncovaProjections <- function(y, groupingFactor, nuisanceMatrix=NULL) {
  if (!is.factor(groupingFactor))
    groupingFactor <- factor(groupingFactor)

  n <- length(y)
  K <- nlevels(groupingFactor)

  if (K < 2L)
    saviStop("grouping factor must have at least 2 levels")

  if (length(groupingFactor) != n)
    saviStop("There are n=", n, " observations, but ",
         length(groupingFactor), " group labels.")

  if (is.null(nuisanceMatrix))
    nuisanceMatrix <- matrix(1, nrow=n, ncol=1L)

  nuisanceMatrix <- as.matrix(nuisanceMatrix)

  if (nrow(nuisanceMatrix) != n)
    saviStop("There are n=", n, " observations, but ",
         nrow(nuisanceMatrix), " rows of covariates.")

  # L_n: rows e_{k_t}, the first group is the reference
  #
  labelMatrix <- outer(as.integer(groupingFactor), 2:K, "==") + 0

  qrObj <- qr(nuisanceMatrix)

  if (qrObj[["rank"]] < ncol(nuisanceMatrix))
    saviStop("The covariates (with a constant) are collinear. ",
         "Please remove the redundant covariates.")

  p <- ncol(nuisanceMatrix) - 1L

  # M_n Y^n and M_n L_n
  #
  yResid <- qr.resid(qrObj, y)
  labelResid <- qr.resid(qrObj, labelMatrix)

  result <- list("rss0"=sum(yResid^2),
                 "nQZ"=crossprod(labelResid),
                 "nQRZ"=as.vector(crossprod(labelResid, yResid)),
                 "n"=n, "p"=p)
  return(result)
}

#' Safe Anytime-Valid One-Way Ancova based on (projected) summary statistics
#'
#' Computes the Gaussian mixed e-value of Theorem 4.2 of Ly, Boehm and Koolen
#' (preprint), that is,
#' \deqn{E = |G|^{-1/2} \left( \frac{rss_0}{rss_0 - g b' G^{-1} J b} \right)^{(n-p-1)/2},}
#' with \eqn{G = I + g J nQ^Z}, \eqn{b = nQ^Z R^Z = L' M Y}, and J the K-1 by
#' K-1 matrix with ones on the diagonal and 1/2 elsewhere. The e-value equals
#' one for n < p + 2. Still in beta stage.
#'
#' @param rss0 numeric > 0, the residual sum of squares of the regression of
#' the observations on a constant and the covariates, thus, without the groups.
#' @param nQZ K-1 by K-1 matrix \eqn{L' M L}, the adjusted counterpart of n
#' times the Q matrix of the anova.
#' @param nQRZ numeric vector of length K-1 representing \eqn{L' M Y}.
#' @param n integer, the total sample size.
#' @param p integer >= 0, the number of nuisance covariates (without the
#' constant).
#' @param parameter numeric > 0 representing the scaling g in the multivariate
#' Gaussian prior \eqn{N(0, g J)} on the standardised mean differences.
#' @param sigma numeric > 0 if a population standard deviation is assumed
#' to be known. Default \code{NULL} to convey that it is unknown. The known
#' sigma version is the direct analogue of Theorem 3.2 with projected
#' quantities, which is not stated explicitly in the preprint.
#'
#' @returns a list with the e-value, its logarithm, and the parameter g.
#' @export
#'
#' @examples
#' y <- c(rnorm(8), rnorm(8, mean=1))
#' groupingFactor <- factor(rep(1:2, each=8))
#' z <- cbind(1, rnorm(16))
#' projStats <- computeAncovaProjections(y, groupingFactor, z)
#'
#' saviAncovaStat(projStats$rss0, projStats$nQZ, projStats$nQRZ,
#'                n=projStats$n, p=projStats$p, parameter=1)
saviAncovaStat <- function(rss0, nQZ, nQRZ, n, p=0L,
                           parameter, sigma=NULL) {
  nQZ <- as.matrix(nQZ)
  nQRZ <- as.vector(nQRZ)

  kMinOne <- length(nQRZ)

  if (nrow(nQZ) != kMinOne || ncol(nQZ) != kMinOne)
    saviStop("nQRZ has length K-1=", kMinOne, ", but nQZ is a ",
         nrow(nQZ), " by ", ncol(nQZ), " matrix.")

  if (parameter <= 0)
    saviStop("Given parameter non-positive.")

  g <- parameter
  names(g) <- "g"

  result <- list("eValue"=1, "logEValue"=0, "parameter"=g)

  # Note: The filtration is trivial for n <= p + 1
  #
  if (n < p + 2L)
    return(result)

  J <- matrix(1/2, nrow=kMinOne, ncol=kMinOne)
  diag(J) <- 1
  Id <- diag(kMinOne)

  # G^Z_n = I + g J nQ^Z_n
  #
  rescaleMatrix <- Id + g*(J %*% nQZ)

  logDet <- -1/2*as.numeric(determinant(rescaleMatrix, logarithm=TRUE)[["modulus"]])

  # g b' G^{-1} J b
  #
  quadForm <- g*as.numeric(t(nQRZ) %*% solve(rescaleMatrix, J %*% nQRZ))

  if (is.null(sigma)) {
    if (rss0 <= 0) {
      warning("rss0 is zero: the observations are fitted perfectly ",
              "by the covariates. E-value set to 1.")
      return(result)
    }

    # Note(Alexander): rss0 - quadForm >= rss of the full model > 0
    #
    logEValue <- logDet + (n-p-1)/2*(log(rss0) - log(rss0 - quadForm))
  } else {
    if (sigma <= 0)
      saviStop("Given sigma non-positive.")

    logEValue <- logDet + quadForm/(2*sigma^2)
  }

  result[["logEValue"]] <- as.numeric(logEValue)
  result[["eValue"]] <- exp(as.numeric(logEValue))
  return(result)
}
