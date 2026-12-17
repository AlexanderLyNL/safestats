# Shared engine of the z- and t-test -----

#' Helper function: Running z- or t-statistics of one simulated experiment
#'
#' Computes the test statistic after each analysis from running sums (z) and
#' running sums of squares (t) of the observations.
#'
#' @param analysisType either "t" or "z".
#' @param testType either "oneSample", "paired" or "twoSample".
#' @param x1 numeric vector, the observations (differences for a paired test)
#' of the first group in order of arrival within the group.
#' @param x2 numeric vector, the observations of the second group, only used
#' if testType is "twoSample".
#' @param n1Vector,n2Vector integer vectors, the number of observations of the
#' two groups at each analysis.
#' @param nEffVector numeric vector, the effective sample size at each
#' analysis.
#' @param emptyGroupVector logical vector, \code{TRUE} for the analyses of a
#' two-sample test at which one of the groups is still empty. There the
#' statistic is set to zero.
#' @param sigma numeric > 0, the standard deviation used in the z-test.
#'
#' @return numeric vector with the statistic at each analysis.
computeZOrTStatPath <- function(analysisType, testType, x1, x2=NULL,
                                n1Vector, n2Vector=NULL, nEffVector,
                                emptyGroupVector=NULL, sigma=1) {
  isT <- analysisType=="t"

  if (testType %in% c("oneSample", "paired")) {
    x1BarVector <- 1/n1Vector*cumsum(x1)

    if (!isT)
      return(sqrt(n1Vector)*x1BarVector/sigma)

    x1SquareVector <- cumsum(x1^2)
    sX1Vector <- sqrt(1/(n1Vector-1)*(x1SquareVector - n1Vector*x1BarVector^2))

    badIndeces <- which(n1Vector-1 <= 0)
    sX1Vector[badIndeces] <- 1

    return(sqrt(nEffVector)*x1BarVector/sX1Vector)
  }

  x1BarVector <- c(0, cumsum(x1))[n1Vector+1]/n1Vector
  x2BarVector <- c(0, cumsum(x2))[n2Vector+1]/n2Vector

  if (isT) {
    x1SquareVector <- c(0, cumsum(x1^2))[n1Vector+1]
    x2SquareVector <- c(0, cumsum(x2^2))[n2Vector+1]

    x1BarVector[n1Vector==0] <- 0
    x2BarVector[n2Vector==0] <- 0

    sPVector <- sqrt(1/(n1Vector+n2Vector-2)*
                       (x1SquareVector-n1Vector*x1BarVector^2 + x2SquareVector - n2Vector*x2BarVector^2))

    badIndeces <- which(n1Vector+n2Vector-2 <= 0)
    sPVector[badIndeces] <- 1

    statVector <- sqrt(nEffVector)*(x1BarVector-x2BarVector)/sPVector
  } else {
    statVector <- sqrt(nEffVector)*(x1BarVector - x2BarVector)/sigma
  }

  statVector[emptyGroupVector] <- 0
  return(statVector)
}

#' Helper function: Checks and completes the input of a z- or t-test design
#'
#' The part of \code{\link{designSaviT}} and \code{\link{designSaviZ}} that
#' only looks at the arguments: the sign of the effect sizes is matched to
#' the alternative, the parameter of the e-variable is derived from the
#' minimal clinically relevant effect size, and power, beta and the settings
#' of the relevance test are made consistent. Nothing is simulated, so that a
#' front end can use it to validate what a user entered. Problems are
#' signalled as errors of class "saviInputError".
#'
#' @inheritParams designSaviT
#' @param analysisType either "t" or "z".
#' @param esMin numeric, the minimal clinically relevant effect size:
#' deltaMin for "t" and meanDiffMin for "z".
#' @param esTrue numeric, the true effect size: deltaTrue for "t" and
#' meanDiffTrue for "z".
#' @param sigma numeric > 0, the standard deviation, only used for "z".
#'
#' @param esMinFollows logical, \code{TRUE} if the design computes the
#' minimal effect size from the planned sample size, so that a relevance
#' test does not need one as input. Default \code{FALSE}.
#' @return a list with the checked esMin, esTrue, parameter, power, beta,
#' relevanceSize and alphaRelevance.
#' @export
#'
#' @examples
#' checkDesignSaviZOrTInput("t", esMin=0.5, power=0.8,
#'                          alternative="less", eType="mom")
checkDesignSaviZOrTInput <- function(
    analysisType=c("t", "z"), esMin=NULL, esTrue=NULL, parameter=NULL,
    power=NULL, beta=NULL, alpha=0.05,
    alternative=c("twoSided", "greater", "less"),
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow", "lai"), sigma=1,
    relevanceTest=FALSE, relevanceSize=NULL, alphaRelevance=NULL,
    betaDefault=0.2, esMinFollows=FALSE) {
  analysisType <- match.arg(analysisType)
  alternative <- match.arg(alternative)
  eType <- match.arg(eType)
  isT <- analysisType=="t"

  checkSaviInput(alpha > 0, alpha < 1)

  esMinName <- if (isT) "deltaMin" else "meanDiffMin"

  if (!is.null(parameter)) {
    parameterName <- switch(eType, "grow"=if (isT) "deltaS" else "phiS",
                            "eGauss"="g", "eCauchy"="kappaG")

    if (!is.null(parameterName))
      parameter <- checkAndReturnEsMinParameterSide(
        "paramToCheck"=parameter, "esMinName"=parameterName,
        "alternative"=alternative)
  }

  if (!is.null(esMin)) {
    esMin <- checkAndReturnEsMinParameterSide(
      "paramToCheck"=esMin, "esMinName"=esMinName,
      "alternative"=alternative)

    if (is.null(esTrue))
      esTrue <- esMin

    parameter <- if (isT) {
      matchEParameterWith(
        "parameter"=parameter, "analysisType"="t",
        "esMin"=esMin, "alternative"=alternative,
        "eType"=eType)
    } else {
      matchEParameterWith(
        "parameter"=parameter, "analysisType"="z",
        "esMin"=esMin, "sigma"=sigma,
        "alternative"=alternative, "eType"=eType)
    }
  }

  power <- matchPowerWith("power"=power, "beta"=beta)

  if (is.null(beta) && !is.null(power))
    beta <- 1-power

  if (relevanceTest) {
    relevanceSize <- matchRelevanceParameterWith(
      "relevanceSize"=relevanceSize, "esMin"=esMin,
      "esTrue"=esTrue)

    # Note: If the design itself finds the minimal effect size (given the
    # planned sample size), then the relevance test refers to that one
    if (is.null(relevanceSize) && !esMinFollows)
      saviStop("Can't run a minimal efficacy analysis without relevanceSize or ",
               esMinName)

    # Note: The t-test also passes on beta, the z-test does not
    alphaRelevance <- matchAlphaRelevanceWith(
      "alphaRelevance"=alphaRelevance, "alpha"=alpha,
      "power"=power, "beta"=if (isT) beta, "betaDefault"=betaDefault)
  }

  result <- list("esMin"=esMin, "esTrue"=esTrue, "parameter"=parameter,
                 "power"=power, "beta"=beta, "relevanceSize"=relevanceSize,
                 "alphaRelevance"=alphaRelevance)
  return(result)
}

#' Helper function: Checks and completes the input of a z- or t-test
#'
#' The part of \code{\link{saviTTest}} and \code{\link{saviZTest}} that only
#' looks at the arguments, not at the data: the type of test that follows
#' from the samples given, the design object (a default one is made, with a
#' warning, if none is given), and the level of the confidence sequence.
#' Problems are signalled as errors of class "saviInputError".
#'
#' @inheritParams saviTTest
#' @param analysisType either "t" or "z".
#' @param hasSecondSample logical, \code{TRUE} if a second sample y is given.
#' @param wantCi logical, \code{TRUE} if a confidence sequence is wanted.
#'
#' @return a list with testType, the (possibly default) designObj, ciValue,
#' alpha, alternative, h0 and runningIntersection.
#' @export
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' checked <- checkSaviZOrTTestInput("t", hasSecondSample=TRUE,
#'                                   designObj=designObj)
#' checked$testType
checkSaviZOrTTestInput <- function(analysisType=c("t", "z"),
                                   hasSecondSample=FALSE, paired=FALSE,
                                   designObj=NULL, ciValue=NULL, wantCi=TRUE) {
  analysisType <- match.arg(analysisType)
  isT <- analysisType=="t"

  if (!hasSecondSample) {
    testType <- "oneSample"

    if (paired)
      saviStop("Data error: Paired analysis requested without specifying the second variable")
  } else {
    testType <- if (paired) "paired" else "twoSample"
  }

  if (is.null(designObj)) {
    designObj <- if (isT)
      designSaviT(0.5, "eType"="mom", "testType"=testType)
    else
      designSaviZ(0.5, "eType"="mom", "testType"=testType)

    designObj[["pilot"]] <- TRUE

    warningMessage <- paste(
      "No designObj given. Default test computed based",
      if (isT) "on a non-local prior at +1/2 and -1/2." else
        "on a non-local moment prior at +1/2 and - 1/2.")
    warning(warningMessage)
  }

  if (isT && designObj[["testName"]] != "T-Test")
    warning("The provided design is not constructed for the t-test,",
            "please use designSaviT() instead. The test results might be invalid.")

  if (!isT && designObj[["testName"]] != "Z-Test")
    warning("The provided design is not constructed for the Z-test,",
            "please use designSaviZ() instead. The test results might be invalid.")

  if (designObj[["testType"]] != testType)
    warning('The test type of designObj is "', designObj[["testType"]],
            '", whereas the data correspond to a testType "', testType, '"')

  alpha <- designObj[["alpha"]]

  if (is.null(ciValue))
    ciValue <- 1-alpha

  if (wantCi && ciValue < 0 || ciValue > 1)
    saviStop("Can't make a confidence sequence with ciValue < 0 or ciValue > 1, or alpha < 0 or alpha > 1")

  runningIntersection <- designObj[["runningIntersection"]]

  if (is.null(runningIntersection))
    runningIntersection <- FALSE

  result <- list("testType"=testType, "designObj"=designObj,
                 "ciValue"=ciValue, "alpha"=alpha,
                 "alternative"=designObj[["alternative"]],
                 "h0"=designObj[["h0"]],
                 "runningIntersection"=runningIntersection)
  return(result)
}

#' Helper function: Simulates stopping times for the z- and the t-test
#'
#' The one sampler behind \code{\link{sampleStoppingTimesSaviT}} and
#' \code{\link{sampleStoppingTimesSaviZ}}. The two tests share the allocation
#' of the observations, the stretch-wise search for the stopping time, the
#' relevance test and the bookkeeping, and differ only in their kernels: the
#' test statistic (\code{\link{computeZOrTStatPath}}) and the e-value as a
#' function of that statistic.
#'
#' @inheritParams sampleStoppingTimesSaviT
#' @param analysisType either "t" or "z".
#' @param esTrue numeric, the true effect the data are sampled with: a
#' standardised effect size (deltaTrue) for "t", a mean difference
#' (meanDiffTrue) for "z".
#' @param esMin numeric, the minimal clinically relevant effect size, on the
#' same scale as esTrue.
#' @param sigma numeric > 0. For "t" the standard deviation of the data, for
#' "z" the standard deviation assumed in the analysis.
#' @param kappa numeric > 0, the true standard deviation of the data, only
#' used for "z".
#'
#' @return a list as returned by \code{\link{sampleStoppingTimesSaviT}}.
sampleStoppingTimesSaviZOrT <- function(
    analysisType=c("t", "z"), esTrue, alpha=0.05,
    alternative = c("twoSided", "less", "greater"),
    testType=c("oneSample", "paired", "twoSample"),
    ratio=1, esMin=NULL, parameter=NULL, nMax=1e3L,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow", "lai"),
    wantEValuesAtNMax=FALSE, nuMin=2, power=NULL,
    wantSamplePaths=TRUE, wantSimData=TRUE,
    sigma=1, kappa=sigma,
    pb=TRUE, seed=NULL, nSim=1e3L, relevanceTest=FALSE,
    relevanceSize=NULL, beta=NULL, alphaRelevance=NULL, ...) {
  preserveSeedOnExit(seed)

  analysisType <- match.arg(analysisType)
  isT <- analysisType=="t"

  checkSaviInput(alpha > 0, alpha <= 1,
            is.finite(nMax),
            is.finite(esTrue))

  power <- matchPowerWith("power"=power, "beta"=beta)

  if (relevanceTest) {
    relevanceSize <- matchRelevanceParameterWith(
      "relevanceSize"=relevanceSize, "esMin"=esMin,
      "esTrue"=esTrue
    )

    # Note: The t-test also passes on the power, the z-test only beta
    alphaRelevance <- matchAlphaRelevanceWith(
      "alphaRelevance"=alphaRelevance, "alpha"=alpha,
      "power"=if (isT) power, "beta"=1-power
    )

    checkSaviInput(alphaRelevance > 0, alphaRelevance < 1)
  }

  # TODO(Alexander): Remove in v0.9.3
  #
  if (length(alternative)==1 && alternative=="two.sided") {
    warning('The option alternative="two.sided" is deprecated;',
            'Please use alternative="twoSided" instead')
    alternative <- "twoSided"
  }

  alternative <- match.arg(alternative)
  testType <- match.arg(testType)
  eType <- match.arg(eType)

  result <- constructSampleStoppingTimesList(
    "nSim"=nSim, "nMax"=nMax,
    "wantEValuesAtNMax"=wantEValuesAtNMax,
    "wantSamplePaths"=wantSamplePaths)

  # Note: The data are sampled on the side of the alternative, thus, with a
  # negative effect for alternative "less". The null (an effect of zero) is
  # not affected.
  #
  esTrue <- abs(esTrue)

  if (alternative=="less")
    esTrue <- -esTrue

  esMin <- if (is.null(esMin)) abs(esTrue) else abs(esMin)

  parameter <- if (isT) {
    matchEParameterWith(
      "parameter"=parameter, "analysisType"="t",
      "esMin"=esMin, "alternative"=alternative,
      "eType"=eType)
  } else {
    matchEParameterWith(
      "parameter"=parameter, "analysisType"="z",
      "esMin"=esMin, "sigma"=sigma,
      "alternative"=alternative, "eType"=eType)
  }

  relevanceTestSim <- NULL

  if (relevanceTest) {
    relevanceParameter <- matchRelevanceParameterWith(
      "relevanceSize"=relevanceSize,
      "esMin"=esMin, "esTrue"=esTrue)

    relevanceTestSim <-
      list("eValuesStopped"=Matrix::sparseVector(x=0, i=1, length=nSim),
           "samplePaths"=result[["samplePaths"]],
           "stoppingTimes"=Matrix::sparseVector(x=0, i=1, length=nSim),
           "parameter"=relevanceParameter, "alpha"=alphaRelevance)
  }

  if (testType=="twoSample" && length(nMax)==1) {
    nMax <- c(nMax, ceil(ratio*nMax))
    n1Max <- nMax[1]
    n2Max <- nMax[2]
    ratio <- nMax[2]/nMax[1]
  } else if (testType %in% c("paired", "oneSample")){
    n1Max <- nMax[1]
    n2Max <- NULL
    nMax <- n1Max
    ratio <- 1
  }

  pbSavi <- createSaviProgressBar(pb, title="Savi test threshold crossing")

  # Note: A two-sample analysis is run after each observation. The two
  # groups come in proportionally interleaved, see computeGroupOrder(), thus,
  # the entries of the vectors below refer to the total number of
  # observations 1, ..., n1Max+n2Max. For a one-sample or paired analysis
  # they refer to n1 = 1, ..., n1Max as before.
  #
  groupOrder <- if (testType=="twoSample") computeGroupOrder(nMax[1], nMax[2])

  tempN <- defineTTestN("lowN"=1, "highN"=nMax[1], "ratio"=ratio,
                        "testType"=testType, "groupOrder"=groupOrder)

  n1Vector <- tempN[["n1"]]
  n2Vector <- tempN[["n2"]]
  mIter <- length(n1Vector)

  emptyGroupVector <- if (testType=="twoSample")
    (n1Vector==0 | n2Vector==0) else rep(FALSE, mIter)

  stoppingTimesTotal <- relevanceStoppingTimesTotal <- NULL

  if (testType=="twoSample") {
    stoppingTimesTotal <- relevanceStoppingTimesTotal <- integer(nSim)

    if (wantSamplePaths) {
      result[["samplePaths"]] <- matrix(nrow=nSim, ncol=mIter)

      if (relevanceTest)
        relevanceTestSim[["samplePaths"]] <- result[["samplePaths"]]
    }
  }
  nEffVector <- tempN[["nEff"]]
  nuVector <- tempN[["nu"]]

  # Note: For the t-test esTrue is a standardised effect and the data have
  # standard deviation sigma. For the z-test esTrue is a mean difference, the
  # data have the true standard deviation kappa, and are analysed with sigma
  #
  # TODO(Alexander): Here check Welch
  #
  simData <- if (isT) {
    generateNormalData("nPlan"=nMax, "nSim"=nSim, "deltaTrue"=esTrue,
                       "sigma"=sigma, "sigma2"=sigma,
                       "paired"=FALSE, "seed"=seed)
  } else {
    generateNormalData("nPlan"=nMax, "nSim"=nSim, "deltaTrue"=esTrue/kappa,
                       "sigma"=kappa, "paired"=FALSE, "seed"=seed)
  }

  # The e-value of one analysis, for e-variables without a vectorised form
  computeOneEValue <- function(j, n1, n2, wantQuiet=TRUE) {
    if (!isT)
      return(saviZTestStat("z"=statVector[j], "parameter"=parameter,
                           "n1"=n1, "n2"=n2, "alternative"=alternative,
                           "sigma"=sigma, "eType"=eType))

    someCall <- quote(
      saviTTestStat("t"=statVector[j], "parameter"=parameter,
                    "n1"=n1, "n2"=n2, "alternative"=alternative,
                    "eType"=eType, "nuMin"=nuMin))

    if (wantQuiet) suppressWarnings(eval(someCall)) else eval(someCall)
  }

  for (sim in seq_along(result[["stoppingTimes"]])) {
    # Note: The only step in which the two tests differ in what they need
    # from the data: running sums for z, and also sums of squares for t
    statVector <- computeZOrTStatPath(
      "analysisType"=analysisType, "testType"=testType,
      "x1"=simData[["dataGroup1"]][sim, ],
      "x2"=if (testType=="twoSample") simData[["dataGroup2"]][sim, ],
      "n1Vector"=n1Vector, "n2Vector"=n2Vector, "nEffVector"=nEffVector,
      "emptyGroupVector"=emptyGroupVector, "sigma"=sigma)

    if (wantEValuesAtNMax) {
      tempResult <- computeOneEValue(length(statVector), nMax[1], nMax[2],
                                     wantQuiet=FALSE)
      result[["eValuesAtNMax"]][sim] <- tempResult[["eValue"]]
    }

    # Note: If the e-variable is available in vectorised form, then the
    # e-values of the sample path are computed at once from the sequence of
    # test statistics, and the stopping time is read off. This is done in
    # stretches that double in length, as most experiments stop early.
    # Otherwise (eVec is NULL) the analyses are run one by one below.
    #
    computeEValueStretch <- function(index) {
      someEValues <- if (isT) {
        computeTEValuePath(
          "t"=statVector[index], "nEff"=nEffVector[index],
          "nu"=nuVector[index], "parameter"=parameter,
          "alternative"=alternative, "nuMin"=nuMin, "eType"=eType)
      } else {
        computeZEValuePath(
          "z"=statVector[index], "nEff"=nEffVector[index],
          "parameter"=parameter, "alternative"=alternative, "sigma"=sigma,
          "eType"=eType)
      }

      if (!is.null(someEValues))
        someEValues[emptyGroupVector[index]] <- 1

      return(someEValues)
    }

    computeRelevanceStretch <- function(index) {
      if (!relevanceTest)
        return(NULL)

      someEValues <- if (isT) {
        computeTRelevancePath(
          "t"=statVector[index], "nEff"=nEffVector[index],
          "nu"=nuVector[index], "parameter"=relevanceParameter,
          "alternative"=alternative, "nuMin"=nuMin)
      } else {
        computeZRelevancePath(
          "z"=statVector[index], "nEff"=nEffVector[index],
          "parameter"=relevanceParameter, "alternative"=alternative,
          "sigma"=sigma)
      }
      someEValues[emptyGroupVector[index]] <- 1

      return(someEValues)
    }

    stretchEnd <- min(50L, mIter)
    eVec <- computeEValueStretch(1:stretchEnd)

    wantLoop <- is.null(eVec)

    if (!wantLoop) {
      relevanceVec <- computeRelevanceStretch(1:stretchEnd)

      repeat {
        stopResult <- findStoppingIndex(
          "eValueVec"=eVec, "eRelevanceVec"=relevanceVec,
          "alpha"=alpha, "alphaRelevance"=alphaRelevance)

        if (stopResult[["decision"]] != 1 || stretchEnd >= mIter)
          break()

        index <- (stretchEnd+1L):min(2L*stretchEnd, mIter)
        eVec <- c(eVec, computeEValueStretch(index))
        relevanceVec <- c(relevanceVec, computeRelevanceStretch(index))
        stretchEnd <- index[length(index)]
      }

      jStop <- stopResult[["index"]]
      stopDecision <- stopResult[["decision"]]

      if (wantSamplePaths) {
        result[["samplePaths"]][sim, 1:jStop] <- eVec[1:jStop]

        # Note: At a rejection of the null the relevance test is not run
        jRelevance <- if (stopDecision==0) jStop-1 else jStop

        if (relevanceTest && jRelevance > 0)
          relevanceTestSim[["samplePaths"]][sim, 1:jRelevance] <-
            relevanceVec[1:jRelevance]
      }

      if (stopDecision==0) {
        result[["stoppingTimes"]][sim] <- n1Vector[jStop]
        result[["eValuesStopped"]][sim] <- eVec[jStop]
        stoppingTimesTotal[sim] <- jStop

        # Note: Only the t-test carries the last e-value forward in the
        # stored path (kept as it was; the plots stop at the stopping time)
        if (wantSamplePaths && isT)
          result[["samplePaths"]][sim, jStop:mIter] <- eVec[jStop]
      } else if (stopDecision==-1) {
        result[["breakVector"]][sim] <- -1
        result[["stoppingTimes"]][sim] <- nMax[1]
        stoppingTimesTotal[sim] <- mIter

        relevanceTestSim[["stoppingTimes"]][sim] <- n1Vector[jStop]
        relevanceStoppingTimesTotal[sim] <- jStop
        relevanceTestSim[["eValuesStopped"]][sim] <- relevanceVec[jStop]
      } else {
        result[["stoppingTimes"]][sim] <- n1Vector[jStop]
        result[["breakVector"]][sim] <- 1
        result[["eValuesStopped"]][sim] <- eVec[jStop]
        stoppingTimesTotal[sim] <- jStop
      }
    }

    for (j in if (wantLoop) seq_along(n1Vector) else integer(0)) {
      # Note: No evidence as long as one of the two groups is empty
      if (emptyGroupVector[j]) {
        if (wantSamplePaths) {
          result[["samplePaths"]][sim, j] <- 1

          if (relevanceTest)
            relevanceTestSim[["samplePaths"]][sim, j] <- 1
        }
        next()
      }

      tempResult <- computeOneEValue(j, n1Vector[j], n2Vector[j])

      evidenceNow <- tempResult[["eValue"]]

      if (wantSamplePaths)
        result[["samplePaths"]][sim, j] <- evidenceNow

      if (evidenceNow >= 1/alpha) {
        result[["stoppingTimes"]][sim] <- n1Vector[j]
        result[["eValuesStopped"]][sim] <- evidenceNow
        stoppingTimesTotal[sim] <- j

        if (wantSamplePaths && isT) {
          result[["samplePaths"]][sim, j:mIter] <- evidenceNow
        }
        break()
      }

      if (relevanceTest) {
        relevanceRes <- if (isT) {
          saviRelevanceTStatNEffNu(
            "t"=statVector[j], "nEff"=nEffVector[j], "nu"=nuVector[j],
            "parameter"=relevanceParameter,
            "alternative"=alternative,
            "tDensity"=FALSE,
            "paired"=ifelse(testType=="paired", TRUE, FALSE),
            "nuMin"=nuMin)
        } else {
          saviRelevanceZStat(
            "z"=statVector[j], "parameter"=relevanceParameter,
            "n1"=n1Vector[j], "n2"=n2Vector[j],
            "alternative"=alternative,
            "sigma"=sigma, "eType"="grow")
        }

        relevanceEValue <- relevanceRes[["eValue"]]

        if (wantSamplePaths)
          relevanceTestSim[["samplePaths"]][sim, j] <- relevanceEValue

        if (relevanceEValue < alphaRelevance) {
          result[["breakVector"]][sim] <- -1
          result[["stoppingTimes"]][sim] <- nMax[1]
          stoppingTimesTotal[sim] <- mIter

          relevanceTestSim[["stoppingTimes"]][sim] <- n1Vector[j]
          relevanceStoppingTimesTotal[sim] <- j
          relevanceTestSim[["eValuesStopped"]][sim] <- relevanceEValue

          break()
        }
      }

      # Note(Alexander): If passed maximum nPlan[1] stop.
      #   For power calculations if beyond nPlan[1], then set to Inf, doesn't matter for the quantile
      #
      if (j >= mIter) {
        result[["stoppingTimes"]][sim] <- n1Vector[j]
        result[["breakVector"]][sim] <- 1
        stoppingTimesTotal[sim] <- j
        result[["eValuesStopped"]][sim] <- evidenceNow
        break()
      }
    }

    pbSavi[["update"]](sim/nSim)
  }

  pbSavi[["close"]]()


  result[["parameter"]] <- parameter
  result[["n1Vector"]] <- n1Vector
  result[["ratio"]] <- ratio

  # Note: For two-sample designs the sample paths and the stopping times
  # below are in terms of the total number of observations. stoppingTimes
  # remains the number of observations of group 1 at the time of stopping.
  #
  if (testType=="twoSample") {
    result[["allocation"]] <- list(
      "groupOrder"=groupOrder, "n1Vector"=n1Vector, "n2Vector"=n2Vector,
      "stoppingTimes"=stoppingTimesTotal,
      "relevanceStoppingTimes"=if (relevanceTest) relevanceStoppingTimesTotal)
  }

  if (isTRUE(wantSimData))
    result[["simData"]] <- simData


  if (wantSamplePaths) {
    samplePaths <- result[["samplePaths"]]
    samplePaths[is.na(samplePaths)] <- 0
    result[["samplePaths"]] <- Matrix::Matrix(samplePaths, sparse=TRUE)

    if (relevanceTest) {
      relevanceSamplePaths <- relevanceTestSim[["samplePaths"]]
      relevanceSamplePaths[is.na(relevanceSamplePaths)] <- 0
      relevanceTestSim[["samplePaths"]] <- Matrix::Matrix(relevanceSamplePaths, sparse=TRUE)
    }
  }

  result[["relevanceTestSim"]] <- relevanceTestSim

  return(result)
}

