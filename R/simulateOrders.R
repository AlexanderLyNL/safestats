# Simulations over the order of arrival
#
# A meta-analysis that is monitored as the data come in depends on the order
# in which the participants (saviIpdMa) or the studies (saviMa) arrive. The
# functions in this file redo the analysis for many random orders.

#' Helper function: e-values of a site for a sequence of running sums
#'
#' The vectorised counterpart of \code{computeIpdMaSiteEValues}: each entry
#' of the vectors is the state of a site after one of its participants, and
#' the e-value and the e-relevance value of all states are computed at once.
#'
#' @param n1,sum1,sumSq1 numeric vectors: the number of observations of the
#' first group (the only group for a one-sample or paired analysis), and the
#' sum and the sum of squares of its outcomes minus centreX.
#' @param n2,sum2,sumSq2 the same for the second group, ignored unless the
#' testType is "twoSample".
#' @param centreX numeric vector, the value at which the outcomes of the
#' site were centred.
#' @param designObj a 'saviDesign' object of the t- or z-test.
#' @param analysisType either "t" or "z".
#' @param testType either "oneSample", "paired" or "twoSample".
#' @param relevanceTest logical, whether e-relevance values are computed.
#' @param nuMin numeric, as in \code{\link{saviIpdMa}}.
#' @param strataAverage,nStratumMin as in \code{\link{saviIpdMa}} with
#' strataCol: if strataAverage is \code{TRUE} the two groups are the two
#' strata of a one-sample z-test, and the e-values are 1 (zero on the log
#' scale) as long as a stratum has fewer than nStratumMin observations.
#'
#' @return \code{NULL} if the e-variable of the design is not available in
#' vectorised form. Otherwise a list with the numeric vectors logE and
#' logERelevance, which are \code{NA} for the states in which the e-value of
#' the site is not updated: as long as a group is empty, or, for a
#' one-sample t-test, there is one observation.
#' @export
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.5, testType="oneSample")
#' x <- c(0.3, 1.2, -0.4, 0.9, 1.1)
#' computeIpdMaSitePaths(n1=1:5, sum1=cumsum(x), sumSq1=cumsum(x^2),
#'                       designObj=designObj, analysisType="t",
#'                       testType="oneSample")
computeIpdMaSitePaths <- function(
    n1, sum1, sumSq1, n2=NULL, sum2=NULL, sumSq2=NULL, centreX=0,
    designObj, analysisType=c("t", "z"),
    testType=c("oneSample", "paired", "twoSample"),
    relevanceTest=FALSE, nuMin=3, strataAverage=FALSE, nStratumMin=3) {

  analysisType <- match.arg(analysisType)
  testType <- match.arg(testType)

  isTwoSample <- testType=="twoSample"
  alternative <- designObj[["alternative"]]
  nTotal <- length(n1)

  h0 <- designObj[["h0"]]

  if (is.null(h0))
    h0 <- 0

  if (isTwoSample) {
    isComputed <- n1 >= 1 & n2 >= 1
    nEff <- n1*n2/(n1+n2)
    meanObs <- sum1/n1-sum2/n2
  } else if (strataAverage) {
    isComputed <- n1 >= nStratumMin & n2 >= nStratumMin
    nEff <- 4*n1*n2/(n1+n2)
    meanObs <- centreX+(sum1/n1+sum2/n2)/2
  } else {
    isComputed <- n1 >= 1 & !(analysisType=="t" & n1 < 2)
    nEff <- n1
    meanObs <- centreX+sum1/n1
  }

  logE <- logERelevance <- rep(NA_real_, nTotal)
  index <- which(isComputed)

  # Note: With strata the e-values are 1 until both strata are large enough
  #
  if (strataAverage) {
    logE[!isComputed] <- 0

    if (relevanceTest)
      logERelevance[!isComputed] <- 0
  }

  if (length(index)==0)
    return(list("logE"=logE, "logERelevance"=logERelevance))

  relevanceParameter <- designObj[["relevanceTestSim"]][["parameter"]]

  if (analysisType=="z") {
    sigma <- designObj[["sigma"]]

    if (is.null(sigma))
      sigma <- 1

    zStat <- sqrt(nEff[index])*(meanObs[index]-h0)/sigma

    eValues <- computeZEValuePath(
      "z"=zStat, "nEff"=nEff[index], "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "sigma"=sigma, "eType"=designObj[["eType"]])

    if (is.null(eValues))
      return(NULL)

    logE[index] <- log(eValues)

    if (relevanceTest)
      logERelevance[index] <- log(computeZRelevancePath(
        "z"=zStat, "nEff"=nEff[index], "parameter"=relevanceParameter,
        "alternative"=alternative, "sigma"=sigma))

    return(list("logE"=logE, "logERelevance"=logERelevance))
  }

  ## T-test ----
  #
  # Sums of squares around the group means
  #
  n1Now <- n1[index]
  nEffNow <- nEff[index]
  ss1 <- pmax(sumSq1[index]-sum1[index]^2/n1Now, 0)

  if (isTwoSample) {
    n2Now <- n2[index]
    ss2 <- pmax(sumSq2[index]-sum2[index]^2/n2Now, 0)
    varEqual <- designObj[["varEqual"]]

    if (is.null(varEqual) || isTRUE(varEqual)) {
      nu <- n1Now+n2Now-2
      sdObs <- sqrt((ss1+ss2)/nu)
    } else {
      # Welch: a group with one observation has variance zero
      #
      varX <- ifelse(n1Now > 1, ss1/(n1Now-1), 0)
      varY <- ifelse(n2Now > 1, ss2/(n2Now-1), 0)
      nu <- (varX/n1Now+varY/n2Now)^2/
        ((varX/n1Now)^2/(n1Now-1)+(varY/n2Now)^2/(n2Now-1))
      nu[is.na(nu)] <- 0
      sdObs <- sqrt((varX/n1Now+varY/n2Now)*nEffNow)
    }
  } else {
    nu <- n1Now-1
    sdObs <- sqrt(ss1/nu)
  }

  tStat <- sqrt(nEffNow)*(meanObs[index]-h0)/sdObs
  tStat[nu <= nuMin | is.na(sdObs)] <- 0

  # Note: sdObs = 0 and meanObs = h0
  #
  tStat[is.na(tStat)] <- 0

  eValues <- suppressWarnings(computeTEValuePath(
    "t"=tStat, "nEff"=nEffNow, "nu"=nu, "parameter"=designObj[["parameter"]],
    "alternative"=alternative, "nuMin"=nuMin, "eType"=designObj[["eType"]]))

  if (is.null(eValues))
    return(NULL)

  logE[index] <- log(eValues)

  if (relevanceTest)
    logERelevance[index] <- log(suppressWarnings(computeTRelevancePath(
      "t"=tStat, "nEff"=nEffNow, "nu"=nu, "parameter"=relevanceParameter,
      "alternative"=alternative, "nuMin"=nuMin)))

  return(list("logE"=logE, "logERelevance"=logERelevance))
}

#' Helper function: e-values of a site for correlations, at many moments
#'
#' The vectorised counterpart of the correlation part of
#' \code{computeIpdMaSiteEValues}: the savi z-test on the Fisher
#' z-transformed sample correlation (one group), or on the difference of two
#' of these (two groups), computed from running sums at each of a number of
#' moments in the life of a site.
#'
#' @inheritParams computeIpdMaSitePaths
#' @param corSums list with the running sums of the second (centred) outcome,
#' of its squares and of the cross-products with the first outcome: sumY1,
#' sumSqY1 and sumXY1, and for two groups also sumY2, sumSqY2 and sumXY2.
#' @param nEffMin numeric > 0, the e-values are 1 as long as the effective
#' sample size is below nEffMin.
#'
#' @return a list with logE and logERelevance, \code{NA} where there are too
#' few observations for a correlation (fewer than four per group), or
#' \code{NULL} if the e-variable has no vectorised form.
computeIpdMaCorrelationPaths <- function(
    n1, sum1, sumSq1, n2=NULL, sum2=NULL, sumSq2=NULL, corSums,
    designObj, testType=c("oneSample", "twoSample"),
    relevanceTest=FALSE, nEffMin=2) {
  testType <- match.arg(testType)
  isTwoSample <- testType=="twoSample"
  alternative <- designObj[["alternative"]]
  nTotal <- length(n1)

  computeCor <- function(n, sumX, sumSqX, sumY, sumSqY, sumXY) {
    ssX <- sumSqX-sumX^2/n
    ssY <- sumSqY-sumY^2/n
    ssXY <- sumXY-sumX*sumY/n

    someCor <- suppressWarnings(pmax(pmin(ssXY/sqrt(ssX*ssY), 1), -1))
    someCor[!(ssX > 0 & ssY > 0)] <- NA_real_
    someCor
  }

  isComputed <- n1 >= 4

  if (isTwoSample)
    isComputed <- isComputed & n2 >= 4

  logE <- logERelevance <- rep(NA_real_, nTotal)
  index <- which(isComputed)

  if (length(index)==0)
    return(list("logE"=logE, "logERelevance"=logERelevance))

  r1 <- computeCor(n1[index], sum1[index], sumSq1[index],
                   corSums[["sumY1"]][index], corSums[["sumSqY1"]][index],
                   corSums[["sumXY1"]][index])
  n1Now <- n1[index]-3

  if (isTwoSample) {
    r2 <- computeCor(n2[index], sum2[index], sumSq2[index],
                     corSums[["sumY2"]][index], corSums[["sumSqY2"]][index],
                     corSums[["sumXY2"]][index])
    n2Now <- n2[index]-3
    nEff <- n1Now*n2Now/(n1Now+n2Now)
  } else {
    r2 <- 0
    nEff <- n1Now
  }

  zStat <- sqrt(nEff)*(atanh(r1)-atanh(r2))

  # No evidence yet: too small a sample, or a correlation of exactly +/- 1
  isNeutral <- nEff < nEffMin | !is.finite(zStat)
  zStat[isNeutral] <- 0

  eValues <- computeZEValuePath(
    "z"=zStat, "nEff"=nEff, "parameter"=designObj[["parameter"]],
    "alternative"=alternative, "sigma"=1, "eType"=designObj[["eType"]])

  if (is.null(eValues))
    return(NULL)

  eValues[isNeutral] <- 1
  logE[index] <- log(eValues)

  if (relevanceTest) {
    eRelevance <- computeZRelevancePath(
      "z"=zStat, "nEff"=nEff,
      "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
      "alternative"=alternative, "sigma"=1)
    eRelevance[isNeutral] <- 1
    logERelevance[index] <- log(eRelevance)
  }

  return(list("logE"=logE, "logERelevance"=logERelevance))
}

#' Helper function: One order of arrival of a savi IPD meta-analysis
#'
#' Runs the analysis of \code{\link{saviIpdMa}} for one order of the
#' participants, with vector operations per stretch of participants instead
#' of one update per participant.
#'
#' The e-value of a site only depends on the order of its own participants.
#' Hence, the running sums of all sites are computed at once, the e-values
#' follow from \code{\link{computeIpdMaSitePaths}}, and the meta e-value is
#' the running sum, in the order of arrival, of the changes of the log
#' e-values of the sites. As most analyses stop early, this is done in
#' stretches of participants that double in length.
#'
#' @param prepared list, the checked data as returned by
#' \code{saviIpdMa(..., wantPrepared=TRUE)}.
#' @param someOrder integer vector, a permutation of the rows of the data.
#' @param firstStretch integer > 0, the number of participants in the first
#' stretch.
#'
#' @return \code{NULL} if the e-variable of the design is not available in
#' vectorised form. Otherwise a list with logMetaE, logMetaERelevance,
#' logEValues, logERelevance, nSamples, stopDecision, metaStopDecision and
#' nUsed, as returned by \code{\link{saviIpdMa}}.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(40, 0.5, nSites=3)
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' prepared <- saviIpdMa(dat, designObj, wantPrepared=TRUE)
#' simulateOneIpdMaOrder(prepared, sample(nrow(dat)))$logMetaE
simulateOneIpdMaOrder <- function(prepared, someOrder, firstStretch=256L) {
  nSites <- prepared[["nSites"]]
  nTotal <- prepared[["nTotal"]]
  relevanceTest <- prepared[["relevanceTest"]]
  siteStop <- prepared[["siteStop"]]
  strataAverage <- isTRUE(prepared[["strataAverage"]])

  # Note: The two strata use the running sums of the two groups
  isTwoSample <- prepared[["testType"]]=="twoSample" || strataAverage

  logThreshold <- log(1/prepared[["alpha"]])
  logThresholdRelevance <- if (relevanceTest)
    log(prepared[["alphaRelevance"]]) else -Inf
  # Note: Without stopping at the level of the meta-analysis the thresholds
  # can't be reached. A prepared list without metaStop stops as before.
  metaStop <- !isFALSE(prepared[["metaStop"]])

  logThresholdMeta <- if (metaStop) log(1/prepared[["alphaMeta"]]) else Inf
  logThresholdRelevanceMeta <- if (metaStop)
    log(prepared[["alphaRelevanceMeta"]]) else -Inf

  ## The participants per site, in the order of arrival ----
  #
  arrival <- which(!prepared[["isMissing"]][someOrder])
  dataRow <- someOrder[arrival]

  site <- prepared[["siteIndex"]][dataRow]
  bySite <- order(site, arrival)

  arrival <- arrival[bySite]
  site <- site[bySite]
  x <- prepared[["xVector"]][dataRow][bySite]
  isCorrelation <- prepared[["analysisType"]]=="correlation"
  y <- if (isCorrelation) prepared[["yVector"]][dataRow][bySite]
  isFirst <- prepared[["isFirstGroup"]][dataRow][bySite]

  # Note: A running sum per site is the overall running sum minus its
  # value just before the first participant of the site
  siteStart <- function(siteVector)
    cummax(ifelse(!duplicated(siteVector), seq_along(siteVector), 0L))

  sumBySite <- function(values, start) {
    total <- cumsum(values)
    total-(total-values)[start]
  }

  ## Participants beyond the planned sample size of their group ----
  #
  if (prepared[["nPlanLimit"]]) {
    start <- siteStart(site)

    isSecond <- !isFirst
    groupRank <- ifelse(isFirst, sumBySite(isFirst+0, start),
                        sumBySite(isSecond+0, start))
    isKept <- groupRank <= ifelse(isFirst, prepared[["nPlan1"]],
                                  prepared[["nPlan2"]])

    arrival <- arrival[isKept]
    site <- site[isKept]
    x <- x[isKept]
    y <- if (isCorrelation) y[isKept]
    isFirst <- isFirst[isKept]
  }

  nRows <- length(arrival)

  emptyResult <- function() {
    zeros <- stats::setNames(numeric(nSites), prepared[["allSites"]])
    counts <- stats::setNames(integer(nSites), prepared[["allSites"]])

    list("logMetaE"=0, "logMetaERelevance"=0, "logERelevance"=zeros,
         "logEValues"=zeros, "nSamples"=counts, "stopDecision"=counts,
         "metaStopDecision"=0L, "nUsed"=nTotal)
  }

  if (nRows==0)
    return(emptyResult())

  ## Running sums ----
  #
  start <- siteStart(site)
  centreX <- x[start]
  xCentred <- x-centreX

  n1 <- sumBySite(isFirst+0, start)
  sum1 <- sumBySite(isFirst*xCentred, start)
  sumSq1 <- sumBySite(isFirst*xCentred^2, start)

  n2 <- sum2 <- sumSq2 <- NULL

  if (isTwoSample) {
    # Note: !isFirst*xCentred would negate the product
    isSecond <- !isFirst

    n2 <- sumBySite(isSecond+0, start)
    sum2 <- sumBySite(isSecond*xCentred, start)
    sumSq2 <- sumBySite(isSecond*xCentred^2, start)
  }

  # For correlations also the running sums of the second outcome and of the
  # cross-products
  corSums <- NULL

  if (isCorrelation) {
    yCentred <- y-y[start]
    isSecond <- !isFirst

    corSums <- list(
      "sumY1"=sumBySite(isFirst*yCentred, start),
      "sumSqY1"=sumBySite(isFirst*yCentred^2, start),
      "sumXY1"=sumBySite(isFirst*xCentred*yCentred, start))

    if (isTwoSample)
      corSums <- c(corSums, list(
        "sumY2"=sumBySite(isSecond*yCentred, start),
        "sumSqY2"=sumBySite(isSecond*yCentred^2, start),
        "sumXY2"=sumBySite(isSecond*xCentred*yCentred, start)))
  }

  ## The analysis, in stretches of the order of arrival ----
  #
  logE <- logERelevance <- rep(NA_real_, nRows)
  isEvaluated <- isDropped <- logical(nRows)

  arrivalSorted <- sort(arrival)
  stretchLength <- min(as.integer(firstStretch), nRows)

  repeat {
    stretchEnd <- arrivalSorted[stretchLength]

    index <- which(arrival <= stretchEnd & !isEvaluated & !isDropped)

    if (length(index) > 0) {
      somePaths <- if (isCorrelation) {
        computeIpdMaCorrelationPaths(
          "n1"=n1[index], "sum1"=sum1[index], "sumSq1"=sumSq1[index],
          "n2"=n2[index], "sum2"=sum2[index], "sumSq2"=sumSq2[index],
          "corSums"=lapply(corSums, "[", index),
          "designObj"=prepared[["designObj"]],
          "testType"=prepared[["testType"]],
          "relevanceTest"=relevanceTest, "nEffMin"=prepared[["nEffMin"]])
      } else {
        computeIpdMaSitePaths(
          "n1"=n1[index], "sum1"=sum1[index], "sumSq1"=sumSq1[index],
          "n2"=n2[index], "sum2"=sum2[index], "sumSq2"=sumSq2[index],
          "centreX"=centreX[index], "designObj"=prepared[["designObj"]],
          "analysisType"=prepared[["analysisType"]],
          "testType"=prepared[["testType"]],
          "relevanceTest"=relevanceTest, "nuMin"=prepared[["nuMin"]],
          "strataAverage"=strataAverage,
          "nStratumMin"=if (strataAverage) prepared[["nStratumMin"]] else 3)
      }

      if (is.null(somePaths))
        return(NULL)

      logE[index] <- somePaths[["logE"]]
      logERelevance[index] <- somePaths[["logERelevance"]]
      isEvaluated[index] <- TRUE
    }

    isComputed <- !is.na(logE)

    # Note: A site that stops by itself, stops at its first decision. The
    # participants that arrive after that are not used.
    isRejection <- isComputed & logE >= logThreshold
    isIrrelevance <- isComputed & !isRejection & relevanceTest &
      !is.na(logERelevance) & logERelevance <= logThresholdRelevance
    isDecision <- isRejection | isIrrelevance

    if (siteStop) {
      decisionsSoFar <- sumBySite(isDecision+0, start)
      isDropped <- (decisionsSoFar-isDecision) >= 1
    }

    isUpdate <- isComputed & !isDropped & arrival <= stretchEnd
    updateIndex <- which(isUpdate)

    metaStopDecision <- 0L
    arrivalAtStop <- Inf

    if (length(updateIndex) > 0) {
      # The change of the log e-value of the site at each update
      isSameSite <- c(FALSE, diff(site[updateIndex])==0)

      previous <- c(0, logE[updateIndex][-length(updateIndex)])
      previous[!isSameSite] <- 0
      change <- logE[updateIndex]-previous

      inArrivalOrder <- order(arrival[updateIndex])
      logMetaEPath <- cumsum(change[inArrivalOrder])

      if (relevanceTest) {
        previous <- c(0, logERelevance[updateIndex][-length(updateIndex)])
        previous[!isSameSite] <- 0
        change <- logERelevance[updateIndex]-previous
        logMetaERelevancePath <- cumsum(change[inArrivalOrder])
      } else {
        logMetaERelevancePath <- numeric(length(updateIndex))
      }

      isMetaRejection <- logMetaEPath >= logThresholdMeta
      isMetaIrrelevance <- relevanceTest &
        logMetaERelevancePath <= logThresholdRelevanceMeta

      stopPosition <- which(isMetaRejection | isMetaIrrelevance)[1]

      if (!is.na(stopPosition)) {
        metaStopDecision <- if (isMetaRejection[stopPosition]) 1L else -1L
        arrivalAtStop <- arrival[updateIndex][inArrivalOrder][stopPosition]
      }
    }

    if (metaStopDecision != 0L || stretchLength >= nRows)
      break()

    stretchLength <- min(2L*stretchLength, nRows)
  }

  ## The state at the end ----
  #
  isUsed <- !isDropped & arrival <= min(arrivalAtStop, stretchEnd)
  isUpdate <- isUsed & isComputed

  result <- emptyResult()

  result[["nSamples"]][] <- tabulate(site[isUsed], nbins=nSites)
  result[["metaStopDecision"]] <- metaStopDecision

  if (is.finite(arrivalAtStop))
    result[["nUsed"]] <- arrivalAtStop

  updateIndex <- which(isUpdate)

  if (length(updateIndex) > 0) {
    # The last update of each site
    isLast <- !duplicated(site[updateIndex], fromLast=TRUE)
    lastIndex <- updateIndex[isLast]
    lastSite <- site[lastIndex]

    result[["logEValues"]][lastSite] <- logE[lastIndex]

    if (relevanceTest)
      result[["logERelevance"]][lastSite] <- logERelevance[lastIndex]

    if (siteStop) {
      decisionIndex <- which(isUsed & isDecision)
      result[["stopDecision"]][site[decisionIndex]] <-
        ifelse(isRejection[decisionIndex], 1L, -1L)
    } else {
      # Without site stopping the decision is the current status
      result[["stopDecision"]][lastSite] <-
        ifelse(isRejection[lastIndex], 1L,
               ifelse(isIrrelevance[lastIndex], -1L, 0L))
    }

    result[["logMetaE"]] <- sum(result[["logEValues"]])
    result[["logMetaERelevance"]] <- sum(result[["logERelevance"]])
  }

  return(result)
}

#' Simulates the order of arrival of a savi IPD meta-analysis
#'
#' A meta-analysis of individual participant data that is monitored as the
#' data come in, see \code{\link{saviIpdMa}}, depends on the order in which
#' the participants arrive: the order decides when a threshold is reached,
#' and thus how many participants are needed. This function redoes the
#' analysis for nSim random orders of the participants.
#'
#' For the t- and z-tests with the e-variables "mom", "eGauss" and "grow" the
#' analysis of an order is computed with vector operations, see
#' \code{\link{simulateOneIpdMaOrder}}, which gives the same results as
#' \code{saviIpdMa} on the reordered data, and is much faster. For the other
#' analyses (correlations, ancova, other e-variables) \code{saviIpdMa} is
#' called for each order.
#'
#' @param ... the arguments of \code{\link{saviIpdMa}}: the data and the
#' designObj, or a formula, the data and the designObj, and optionally
#' alphaMeta, siteStop, and so on. The argument timeCol is not allowed, as it
#' fixes the order.
#' @param nSim integer > 0, the number of random orders.
#' @param seed integer, the seed of the random orders, or \code{NULL}. With a
#' seed the state of the random number generator of the session is left as
#' it was.
#' @param method either "auto" (default), "vectorised" or "sequential".
#' "sequential" calls \code{saviIpdMa} for each order, "vectorised" uses
#' vector operations and fails if these are not available for the analysis,
#' and "auto" uses vector operations if they are available.
#' @param pb logical, whether a progress bar is shown. Default \code{TRUE}:
#' the bar appears once the simulations take longer than two seconds, see
#' \code{\link{createSaviProgressBar}}.
#'
#' @return An object of class "saviIpdMaSim", a list with
#' \describe{
#'   \item{logMetaE, logMetaERelevance}{numeric vectors of length nSim, the
#'   log of the meta e-value and of the meta e-relevance value at the end of
#'   each analysis.}
#'   \item{metaStopDecision}{integer vector: 1 if the meta e-value reached
#'   1/alphaMeta, -1 if the meta e-relevance value fell to
#'   alphaRelevanceMeta, 0 if neither happened.}
#'   \item{nUsed}{integer vector, the number of rows of the data that were
#'   processed when the analysis stopped.}
#'   \item{totalStoppingTimes}{integer vector, the number of participants
#'   that were used.}
#'   \item{logEValues, logERelevance, nSamples, stopDecision}{matrices with
#'   nSim rows and one column per site, as the vectors of the same name
#'   returned by \code{saviIpdMa}.}
#'   \item{method}{the method that was used.}
#'   \item{settings}{list with the thresholds, the sites and nSim.}
#' }
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(60, 0.5, nSites=4)
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
#'                          relevanceTest=TRUE)
#'
#' simResult <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.05^2,
#'                                  nSim=50, seed=1)
#' simResult
#'
#' # The same call with a formula
#' simResult <- simulateIpdMaOrders(outcome ~ group | site, data=dat,
#'                                  designObj=designObj, nSim=20, seed=1)
simulateIpdMaOrders <- function(..., nSim=1000L, seed=NULL,
                                method=c("auto", "vectorised", "sequential"),
                                pb=TRUE) {
  preserveSeedOnExit(seed)

  method <- match.arg(method)
  callArgs <- list(...)

  if (!is.null(callArgs[["timeCol"]]))
    saviStop("timeCol fixes the order of the participants, and can't be used ",
         "in a simulation of the order.")

  checkSaviInput(length(nSim)==1, nSim >= 1)
  nSim <- as.integer(nSim)

  prepared <- do.call(saviIpdMa, c(callArgs, list("wantPrepared"=TRUE)))

  dataIndex <- which(vapply(callArgs, is.data.frame, logical(1)))[1]

  if (is.na(dataIndex) || nrow(callArgs[[dataIndex]]) != prepared[["nTotal"]])
    saviStop("Can't find the data among the arguments.")

  if (!is.null(seed))
    set.seed(seed)

  ## Method ----
  #
  canVectorise <- prepared[["analysisType"]] %in% c("t", "z", "correlation")

  if (canVectorise) {
    probe <- simulateOneIpdMaOrder(prepared, seq_len(prepared[["nTotal"]]),
                                   firstStretch=4L)
    canVectorise <- !is.null(probe)
  }

  if (method=="vectorised" && !canVectorise)
    saviStop('The method "vectorised" is only available for the t- and z-tests ',
         'with the e-variables "mom", "eGauss" and "grow".')

  if (method=="auto")
    method <- if (canVectorise) "vectorised" else "sequential"

  ## Simulate ----
  #
  nSites <- prepared[["nSites"]]
  allSites <- prepared[["allSites"]]
  nTotal <- prepared[["nTotal"]]

  logMetaE <- logMetaERelevance <- numeric(nSim)
  metaStopDecision <- nUsed <- integer(nSim)

  logEValues <- logERelevance <-
    matrix(0, nrow=nSim, ncol=nSites, dimnames=list(NULL, allSites))
  nSamples <- stopDecision <-
    matrix(0L, nrow=nSim, ncol=nSites, dimnames=list(NULL, allSites))

  pbOrders <- createSaviProgressBar(pb, title="Orders of arrival")

  for (sim in seq_len(nSim)) {
    someOrder <- sample.int(nTotal)

    if (method=="vectorised") {
      tempRes <- simulateOneIpdMaOrder(prepared, someOrder)
    } else {
      someArgs <- callArgs
      someArgs[[dataIndex]] <- someArgs[[dataIndex]][someOrder, , drop=FALSE]
      someArgs[["wantPaths"]] <- FALSE
      tempRes <- do.call(saviIpdMa, someArgs)
    }

    logMetaE[sim] <- tempRes[["logMetaE"]]
    logMetaERelevance[sim] <- tempRes[["logMetaERelevance"]]
    metaStopDecision[sim] <- tempRes[["metaStopDecision"]]
    nUsed[sim] <- tempRes[["nUsed"]]
    logEValues[sim, ] <- tempRes[["logEValues"]][allSites]
    logERelevance[sim, ] <- tempRes[["logERelevance"]][allSites]
    nSamples[sim, ] <- tempRes[["nSamples"]][allSites]
    stopDecision[sim, ] <- tempRes[["stopDecision"]][allSites]

    pbOrders[["update"]](sim/nSim)
  }

  pbOrders[["close"]]()

  result <- list(
    "logMetaE"=logMetaE, "logMetaERelevance"=logMetaERelevance,
    "metaStopDecision"=metaStopDecision, "nUsed"=nUsed,
    "totalStoppingTimes"=as.integer(rowSums(nSamples)),
    "logEValues"=logEValues, "logERelevance"=logERelevance,
    "nSamples"=nSamples, "stopDecision"=stopDecision,
    "method"=method,
    "settings"=list(
      "sites"=allSites, "nTotal"=nTotal,
      "nAvailable"=sum(!prepared[["isMissing"]]),
      "alpha"=prepared[["alpha"]],
      "alphaRelevance"=prepared[["alphaRelevance"]],
      "alphaMeta"=prepared[["alphaMeta"]],
      "alphaRelevanceMeta"=prepared[["alphaRelevanceMeta"]],
      "relevanceTest"=prepared[["relevanceTest"]],
      "siteStop"=prepared[["siteStop"]], "nSim"=nSim, "seed"=seed))

  class(result) <- "saviIpdMaSim"
  return(result)
}

#' Prints a simulation of the order of arrival
#'
#' @param x an object of class "saviIpdMaSim" or "saviMaSim".
#' @param digits integer, the number of significant digits.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(40, 0.5, nSites=3)
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' print(simulateIpdMaOrders(dat, designObj, nSim=20, seed=1))
print.saviIpdMaSim <- function(x, digits=3, ...) {
  settings <- x[["settings"]]
  isIpd <- inherits(x, "saviIpdMaSim")
  unitWord <- if (isIpd) "participants" else "studies"

  cat("\n")
  cat(strwrap(paste0(
    "        Savi ", if (isIpd) "IPD meta-analysis" else "meta-analysis",
    ": ", settings[["nSim"]], " random orders of the ", unitWord),
    prefix=" "), sep="\n")
  cat("\n")

  showPercent <- function(label, values)
    cat(format(label, width=44), ": ",
        formatC(100*mean(values), format="f", digits=1), " %\n", sep="")

  showMeanSd <- function(label, values)
    cat(format(label, width=44), ": ",
        format(mean(values), digits=digits), " (sd ",
        format(stats::sd(values), digits=digits), ")\n", sep="")

  showPercent(paste0("meta e-value >= ", format(1/settings[["alphaMeta"]],
                                                digits=digits)),
              x[["metaStopDecision"]]==1)

  if (isTRUE(settings[["relevanceTest"]]))
    showPercent(paste0("meta e-relevance <= ",
                       format(settings[["alphaRelevanceMeta"]], digits=digits)),
                x[["metaStopDecision"]]==-1)

  showPercent("no decision", x[["metaStopDecision"]]==0)

  cat("\n")
  showMeanSd("log meta e-value at the end", x[["logMetaE"]])

  if (isTRUE(settings[["relevanceTest"]]))
    showMeanSd("log meta e-relevance at the end", x[["logMetaERelevance"]])

  showMeanSd("participants used", x[["totalStoppingTimes"]])

  if (!isIpd)
    showMeanSd("studies used", x[["nStudies"]])

  available <- settings[["nAvailable"]]

  if (!is.null(available))
    cat(format("of the participants available", width=44), ": ",
        formatC(100*mean(x[["totalStoppingTimes"]])/available, format="f",
                digits=1), " % of ", available, "\n", sep="")

  cat("\n")
  invisible(x)
}

#' @rdname print.saviIpdMaSim
#' @export
print.saviMaSim <- function(x, digits=3, ...) {
  print.saviIpdMaSim(x, digits=digits, ...)
}

#' Simulates the order of the studies of a savi meta-analysis
#'
#' A meta-analysis of summary statistics that is updated as each study
#' finishes, see \code{\link{saviMa}}, depends on the order of the studies:
#' the order decides after how many studies a threshold is reached. This
#' function redoes the accumulation for nSim random orders of the studies.
#'
#' The e-value and the e-relevance value of a study do not depend on the
#' order. With the method "product" the meta values after each study are the
#' running products, thus, a random order only needs the running sums of the
#' logs, and all orders are computed at once.
#'
#' @param x an object of class "saviMa" made with the method "product".
#' @param nSim integer > 0, the number of random orders.
#' @param seed integer, the seed of the random orders, or \code{NULL}. With a
#' seed the state of the random number generator of the session is left as
#' it was.
#'
#' @return An object of class "saviMaSim", a list with
#' \describe{
#'   \item{logMetaE, logMetaERelevance}{numeric vectors of length nSim, the
#'   log of the meta values at the study at which the accumulation stops.}
#'   \item{metaStopDecision}{integer vector: 1 if the meta e-value reached
#'   1/alphaMeta, -1 if the meta e-relevance value fell to
#'   alphaRelevanceMeta, 0 if neither happened with all studies.}
#'   \item{nStudies}{integer vector, the number of studies used.}
#'   \item{totalStoppingTimes}{integer vector, the number of participants of
#'   the studies used.}
#'   \item{orders}{integer matrix with nSim rows, the orders of the studies.}
#'   \item{settings}{list with the thresholds and nSim.}
#' }
#' @export
#'
#' @examples
#' dat <- generateMaData(nStudies=8, n=40, esTrue=0.3, measure="MD", seed=1)
#' designObj <- designSaviT(deltaMin=0.3, testType="twoSample",
#'                          relevanceTest=TRUE)
#' res <- saviMa(data=dat, designObj=designObj, alphaMeta=0.01)
#'
#' simulateMaOrders(res, nSim=200, seed=1)
simulateMaOrders <- function(x, nSim=1000L, seed=NULL) {
  preserveSeedOnExit(seed)

  if (!inherits(x, "saviMa"))
    saviStop("x should be an object of class 'saviMa', see saviMa().")

  settings <- x[["settings"]]

  if (!identical(settings[["method"]], "product"))
    saviStop('The order of the studies can only be simulated for the method ',
         '"product".')

  checkSaviInput(length(nSim)==1, nSim >= 1)
  nSim <- as.integer(nSim)

  studies <- x[["studies"]]
  nStudiesTotal <- nrow(studies)
  relevanceTest <- isTRUE(settings[["relevanceTest"]])

  logE <- log(studies[["eValue"]])
  logERelevance <- if (relevanceTest) log(studies[["eRelevance"]]) else
    numeric(nStudiesTotal)

  if (!is.null(seed))
    set.seed(seed)

  # One row per order
  orders <- t(vapply(seq_len(nSim), function(i) sample.int(nStudiesTotal),
                     integer(nStudiesTotal)))

  if (nStudiesTotal==1)
    orders <- matrix(orders, ncol=1)

  runningSums <- function(values)
    t(apply(matrix(values[orders], nrow=nSim), 1, cumsum))

  logMetaEPaths <- matrix(runningSums(logE), nrow=nSim)
  logMetaERelevancePaths <- matrix(runningSums(logERelevance), nrow=nSim)
  nPaths <- matrix(runningSums(studies[["nSamples"]]), nrow=nSim)

  isRejection <- logMetaEPaths >= log(1/settings[["alphaMeta"]])
  isIrrelevance <- relevanceTest & !isRejection &
    logMetaERelevancePaths <= log(settings[["alphaRelevanceMeta"]])
  isStop <- isRejection | isIrrelevance

  # The first study at which a threshold is reached, otherwise the last one
  firstStop <- apply(isStop, 1, function(someRow) which(someRow)[1])
  nStudies <- ifelse(is.na(firstStop), nStudiesTotal, firstStop)
  atStop <- cbind(seq_len(nSim), nStudies)

  metaStopDecision <- ifelse(isRejection[atStop], 1L,
                             ifelse(isIrrelevance[atStop], -1L, 0L))

  result <- list(
    "logMetaE"=logMetaEPaths[atStop],
    "logMetaERelevance"=logMetaERelevancePaths[atStop],
    "metaStopDecision"=metaStopDecision,
    "nStudies"=as.integer(nStudies),
    "totalStoppingTimes"=as.integer(nPaths[atStop]),
    "orders"=orders,
    "settings"=list(
      "nStudiesTotal"=nStudiesTotal,
      "nAvailable"=sum(studies[["nSamples"]]),
      "alphaMeta"=settings[["alphaMeta"]],
      "alphaRelevanceMeta"=settings[["alphaRelevanceMeta"]],
      "relevanceTest"=relevanceTest, "nSim"=nSim, "seed"=seed))

  class(result) <- "saviMaSim"
  return(result)
}


#' Checks the input of an IPD meta-analysis without running it
#'
#' Runs the part of \code{\link{saviIpdMa}} that checks the data and the
#' arguments, and returns the checked input instead of analysing it. Problems
#' are signalled as errors of class "saviInputError". Useful to validate what
#' a user entered before a long analysis or simulation is started.
#'
#' @param dat a data frame with the individual participant data, see
#' \code{\link{saviIpdMa}}.
#' @param ... further arguments of \code{\link{saviIpdMa}}, such as
#' designObj and the names of the columns.
#'
#' @return a list with the checked data and settings: among others nTotal,
#' allSites, nSites, siteIndex, analysisType, testType, alpha and alphaMeta.
#' @export
#'
#' @examples
#' dat <- generateIpdData(40, 0.5, nSites=3)
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' checked <- checkSaviIpdMaInput(dat, designObj=designObj)
#' checked$nSites
checkSaviIpdMaInput <- function(dat, ...) {
  if (!is.data.frame(dat))
    saviStop("checkSaviIpdMaInput() needs the data as a data frame.")

  result <- saviIpdMa.data.frame(dat, ..., "wantPrepared"=TRUE)
  return(result)
}
