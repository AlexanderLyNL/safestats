# Helper functions of the savi IPD meta-analysis, see saviIpdMa.R -------

#' Checks whether a two-sample test can be computed
#'
#' Helper function of \code{\link{saviIpdMa}()} that checks whether both samples
#' have at least nMin non-missing observations.
#'
#' @param x numeric vector of observations of the first group, or \code{NULL}.
#' @param y numeric vector of observations of the second group, or \code{NULL}.
#' @param nMin integer, the minimum number of non-missing observations needed
#' in each group. Default 1.
#'
#' @returns \code{TRUE} if both x and y have at least nMin non-missing
#' observations, \code{FALSE} otherwise.
#'
#' @keywords internal
#'
#' @examples
#' # Internal function, hence the three colons
#' safestats:::checkTwoSample(c(1, 2), 3)
#' safestats:::checkTwoSample(c(1, 2), NULL)
#' safestats:::checkTwoSample(c(1, 2), c(NA, 3), nMin=2)
checkTwoSample <- function(x, y, nMin=1) {
  return(checkOneSample(x, "nMin"=nMin) && checkOneSample(y, "nMin"=nMin))
}

#' Checks whether a one-sample test can be computed
#'
#' Helper function of \code{\link{saviIpdMa}()} that checks whether the sample
#' has at least nMin non-missing observations.
#'
#' @inheritParams checkTwoSample
#'
#' @returns \code{TRUE} if x has at least nMin non-missing observations,
#' \code{FALSE} otherwise.
#'
#' @keywords internal
#'
#' @examples
#' # Internal function, hence the three colons
#' safestats:::checkOneSample(c(1, 2))
#' safestats:::checkOneSample(NULL)
#' safestats:::checkOneSample(c(NA, 2), nMin=2)
checkOneSample <- function(x, nMin=1) {
  # Note: NULL and vectors of only NAs have zero non-missing observations
  #
  return(sum(!is.na(x)) >= nMin)
}

#' Computes the e-values of one site from its running sums
#'
#' Helper function of \code{\link{saviIpdMa}()} that turns the running sums of
#' a site into the test statistic and the e-values of the savi t-test, z-test
#' or z-test for correlations.
#'
#' @inheritParams saviIpdMa
#' @param siteStats numeric vector of length 12 with the number of
#' participants n, the sum and sum of squares of the (centred) outcome, the
#' sum and sum of squares of the (centred) second outcome, and the sum of
#' their products. First for group 1, then for group 2.
#' @param centreX numeric, the value at which the outcome was centred.
#' @param testType either "oneSample", "paired", or "twoSample".
#' @param relevanceTest logical, if \code{TRUE} then also the e-relevance
#' value is computed.
#' @param strataAverage logical, if \code{TRUE} the two groups of siteStats
#' are the two strata of a one-sample z-test, of which the unweighted
#' average of the means is tested. Default \code{FALSE}.
#'
#' @returns a list with eValue and eRelevance, or \code{NULL} if there are
#' not yet enough participants to compute the test statistic.
#'
#' @keywords internal
#'
#' @examples
#' # Internal function, hence the three colons
#' designObj <- designSaviT(0.7, testType="oneSample")
#'
#' # Observations 1, 2, 4 centred at 0: n = 3, sum = 7, sum of squares = 21
#' siteStats <- c(3, 7, 21, 0, 0, 0, rep(0, 6))
#' safestats:::computeIpdMaSiteEValues(siteStats, centreX=0, designObj=designObj,
#'                         analysisType="t", testType="oneSample", nuMin=1)
#' saviTTest(c(1, 2, 4), designObj=designObj, nuMin=1,
#'           sequential=FALSE)$eValue
computeIpdMaSiteEValues <- function(
    siteStats, centreX=0, designObj,
    analysisType=c("t", "z", "correlation"),
    testType=c("oneSample", "paired", "twoSample"),
    relevanceTest=FALSE, nuMin=3, nEffMin=2,
    strataAverage=FALSE, nStratumMin=3) {

  analysisType <- match.arg(analysisType)
  testType <- match.arg(testType)

  siteStats <- unname(siteStats)

  n1 <- siteStats[1]
  n2 <- siteStats[7]

  isTwoSample <- testType=="twoSample"

  alternative <- designObj[["alternative"]]
  eRelevance <- NULL

  if (analysisType=="correlation") {
    ## Correlation: z-test on the Fisher z-transform ----
    #
    if (n1 < 4 || (isTwoSample && n2 < 4))
      return(NULL)

    r1 <- computeCorFromSums(siteStats[1:6])
    r2 <- if (isTwoSample) computeCorFromSums(siteStats[7:12]) else 0

    n1Now <- n1-3
    n2Now <- if (isTwoSample) n2-3 else NULL

    nEff <- if (isTwoSample) n1Now*n2Now/(n1Now+n2Now) else n1Now

    zStat <- sqrt(nEff)*(atanh(r1)-atanh(r2))

    # Note: A correlation that is not defined, or exactly plus or minus one,
    # is not informative yet
    #
    if (nEff < nEffMin || !is.finite(zStat))
      return(list("eValue"=1, "eRelevance"=if (relevanceTest) 1 else NULL))

    eValue <- saviZTestStat(
      "z"=zStat, "n1"=n1Now, "n2"=n2Now,
      "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "eType"=designObj[["eType"]])[["eValue"]]

    if (relevanceTest)
      eRelevance <- saviRelevanceZStat(
        "z"=zStat, "n1"=n1Now, "n2"=n2Now,
        "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
        "alternative"=alternative)[["eValue"]]

    return(list("eValue"=unname(eValue), "eRelevance"=unname(eRelevance)))
  }

  ## Means ----
  #
  h0 <- designObj[["h0"]]

  if (is.null(h0))
    h0 <- 0

  if (isTwoSample) {
    if (n1 < 1 || n2 < 1)
      return(NULL)

    nEff <- n1*n2/(n1+n2)

    # Note: The centring cancels in the difference of the means
    #
    meanObs <- siteStats[2]/n1-siteStats[8]/n2
  } else if (strataAverage) {
    # Note: A one-sample z-test on the unweighted average of the two stratum
    # means, which has variance sigma^2 (1/n1+1/n2)/4 = sigma^2/nEff
    #
    if (n1 < nStratumMin || n2 < nStratumMin)
      return(list("eValue"=1, "eRelevance"=if (relevanceTest) 1 else NULL))

    meanObs <- centreX+(siteStats[2]/n1+siteStats[8]/n2)/2
    n1 <- nEff <- 4*n1*n2/(n1+n2)
  } else {
    if (n1 < 1 || (analysisType=="t" && n1 < 2))
      return(NULL)

    nEff <- n1
    meanObs <- centreX+siteStats[2]/n1
  }

  if (analysisType=="z") {
    ## Z-test ----
    #
    sigma <- designObj[["sigma"]]

    if (is.null(sigma))
      sigma <- 1

    zStat <- sqrt(nEff)*(meanObs-h0)/sigma

    n2Now <- if (isTwoSample) n2 else NULL

    eValue <- saviZTestStat(
      "z"=zStat, "n1"=n1, "n2"=n2Now,
      "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "sigma"=sigma,
      "eType"=designObj[["eType"]])[["eValue"]]

    if (relevanceTest)
      eRelevance <- saviRelevanceZStat(
        "z"=zStat, "n1"=n1, "n2"=n2Now,
        "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
        "alternative"=alternative, "sigma"=sigma)[["eValue"]]

    return(list("eValue"=unname(eValue), "eRelevance"=unname(eRelevance)))
  }

  ## T-test ----
  #
  # Sums of squares around the group means
  #
  ss1 <- max(siteStats[3]-siteStats[2]^2/n1, 0)

  if (isTwoSample) {
    ss2 <- max(siteStats[9]-siteStats[8]^2/n2, 0)

    varEqual <- designObj[["varEqual"]]

    if (is.null(varEqual) || isTRUE(varEqual)) {
      nu <- n1+n2-2
      sdObs <- sqrt((ss1+ss2)/nu)
    } else {
      # Welch: a group with one observation has variance zero
      #
      varX <- if (n1 > 1) ss1/(n1-1) else 0
      varY <- if (n2 > 1) ss2/(n2-1) else 0

      nu <- (varX/n1+varY/n2)^2/
        ((varX/n1)^2/(n1-1)+(varY/n2)^2/(n2-1))

      if (is.na(nu))
        nu <- 0

      sdObs <- sqrt((varX/n1+varY/n2)*nEff)
    }
  } else {
    nu <- n1-1
    sdObs <- sqrt(ss1/nu)
  }

  if (nu <= nuMin || is.na(sdObs)) {
    tStat <- 0
  } else {
    tStat <- sqrt(nEff)*(meanObs-h0)/sdObs
  }

  # Note: sdObs = 0 and meanObs = h0
  #
  if (is.na(tStat))
    tStat <- 0

  eValue <- suppressWarnings(
    saviTTestStatNEffNu(
      "t"=tStat, "nEff"=nEff, "nu"=nu,
      "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "paired"=FALSE,
      "tDensity"=FALSE, "nuMin"=nuMin,
      "eType"=designObj[["eType"]])[["eValue"]]
  )

  if (relevanceTest)
    eRelevance <- suppressWarnings(
      saviRelevanceTStatNEffNu(
        "t"=tStat, "nEff"=nEff, "nu"=nu,
        "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
        "alternative"=alternative, "paired"=FALSE,
        "nuMin"=nuMin)[["eValue"]]
    )

  return(list("eValue"=unname(eValue), "eRelevance"=unname(eRelevance)))
}

#' Computes a sample correlation from running sums
#'
#' Helper function of \code{\link{computeIpdMaSiteEValues}()}.
#'
#' @param sums numeric vector of length 6 with the number of pairs n, the
#' sum and the sum of squares of x, the sum and the sum of squares of y, and
#' the sum of the products \code{x*y}.
#'
#' @returns the sample correlation, or \code{NA} if x or y is constant.
#'
#' @keywords internal
#'
#' @examples
#' # Internal function, hence the three colons
#' x <- c(1, 2, 4, 3)
#' y <- c(2, 1, 5, 3)
#' safestats:::computeCorFromSums(c(4, sum(x), sum(x^2), sum(y), sum(y^2), sum(x*y)))
#' cor(x, y)
computeCorFromSums <- function(sums) {
  n <- sums[1]

  ssX <- sums[3]-sums[2]^2/n
  ssY <- sums[5]-sums[4]^2/n
  ssXY <- sums[6]-sums[2]*sums[4]/n

  if (ssX <= 0 || ssY <= 0)
    return(NA_real_)

  # Note: Rounding can push the ratio just outside [-1, 1]
  #
  return(max(min(ssXY/sqrt(ssX*ssY), 1), -1))
}

#' E-Value of a Site in an IPD Meta-Analysis of (Co)variance
#'
#' Helper function of \code{\link{saviIpdMa}()} for the analysisType
#' "ancova". Computes the one-way anova or ancova e-value of a site from its
#' running cross-product matrix, so that an update does not depend on the
#' number of participants seen so far.
#'
#' The cross-product matrix is that of the rows
#' (1, covariates, indicators of the groups 2 to K, outcome). The constant
#' and the covariates are projected out with a Schur complement, which gives
#' the residual sum of squares of the model without groups, and the adjusted
#' counterparts of nQ and nQR that \code{saviAncovaStat()} needs.
#'
#' @param crossMat symmetric matrix of dimension 1 + nCovariates + (K-1) + 1,
#' the sum over the participants of the outer products of the rows described
#' above. Its upper left entry is the number of participants.
#' @param nCovariates integer >= 0, the number of covariates.
#' @param parameter numeric > 0, the parameter g of the design.
#' @param sigma positive numeric, the known standard deviation, or
#' \code{NULL} if it is unknown.
#'
#' @returns a list with eValue. The e-value is one as long as there are
#' fewer than nCovariates + 2 participants, or the covariates are collinear.
#' @keywords internal
#'
#' @examples
#' # Internal function, hence the three colons
#' y <- c(1, 3, 4, 7)
#' z <- c(-1, 1, -1, 1)
#' secondGroup <- c(0, 0, 1, 1)
#' crossMat <- crossprod(cbind(1, z, secondGroup, y))
#'
#' # (100/51)/sqrt(2) = 1.386
#' safestats:::computeIpdMaAncovaEValue(crossMat, nCovariates=1, parameter=1)
computeIpdMaAncovaEValue <- function(crossMat, nCovariates, parameter,
                                     sigma=NULL) {
  result <- list("eValue"=1, "logEValue"=0)

  n <- crossMat[1L, 1L]
  d <- nrow(crossMat)

  if (n < nCovariates+2L)
    return(result)

  nuisanceIndex <- seq_len(1L+nCovariates)
  groupIndex <- (2L+nCovariates):(d-1L)

  nuisanceCross <- crossMat[nuisanceIndex, nuisanceIndex, drop=FALSE]

  # Note: The covariates can be collinear at the start of a site, for
  # instance, if the first participants share the value of a covariate
  #
  if (rcond(nuisanceCross) < 1e-12)
    return(result)

  # Projecting out the constant and the covariates
  #
  rest <- crossMat[nuisanceIndex, c(groupIndex, d), drop=FALSE]
  adjusted <- crossMat[c(groupIndex, d), c(groupIndex, d), drop=FALSE] -
    crossprod(rest, solve(nuisanceCross, rest))

  kMinOne <- length(groupIndex)
  rss0 <- adjusted[kMinOne+1L, kMinOne+1L]

  if (rss0 <= 0)
    return(result)

  tempRes <- saviAncovaStat(
    "rss0"=rss0, "nQZ"=adjusted[seq_len(kMinOne), seq_len(kMinOne), drop=FALSE],
    "nQRZ"=adjusted[seq_len(kMinOne), kMinOne+1L], "n"=n, "p"=nCovariates,
    "parameter"=unname(parameter), "sigma"=sigma)

  # Note: Rounding can make the e-value of an uninformative site differ
  # from one by a negligible amount
  #
  if (is.finite(tempRes[["eValue"]]))
    result[["eValue"]] <- as.numeric(tempRes[["eValue"]])

  # Note: The log e-value also exists when the e-value itself overflows
  logEValue <- tempRes[["logEValue"]]

  if (!is.null(logEValue) && length(logEValue)==1 && !is.na(logEValue)) {
    result[["logEValue"]] <- as.numeric(logEValue)

    if (!is.finite(tempRes[["eValue"]]) && logEValue > 0)
      result[["eValue"]] <- Inf
  } else {
    result[["logEValue"]] <- log(result[["eValue"]])
  }

  # Least-squares estimates of mu_k - mu_1 adjusted for the covariates
  result[["adjustedDifference"]] <- tryOrFailWithNA(
    as.vector(solve(adjusted[seq_len(kMinOne), seq_len(kMinOne), drop=FALSE],
                    adjusted[seq_len(kMinOne), kMinOne+1L])),
    value=rep(NA_real_, kMinOne))

  return(result)
}
