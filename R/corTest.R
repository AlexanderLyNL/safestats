# Correlation test: z-approximation with Fisher's transform -----

#' Designs a savi test for correlations
#'
#' The design of \code{\link{saviCorTest}}. Currently only the
#' z-approximation is available (\code{exact=FALSE}): the test is a savi
#' z-test on Fisher's z-transform atanh(r) of the sample correlation, which
#' is approximately normal with mean atanh(rho) and variance 1/(n-3). The
#' exact test is not yet implemented.
#'
#' The design is that of \code{\link{designSaviZ}} with sigma = 1 and minimal
#' effect size atanh(rhoMin), in which a sample of n pairs counts as n - 3
#' observations. The planned sample sizes are given in numbers of pairs.
#'
#' @param rhoMin numeric in (-1, 1), the minimal correlation of interest. For
#' two samples the minimal difference of interest between the two
#' correlations on Fisher's z-scale is atanh(rhoMin), which is the
#' difference between a correlation of rhoMin and of zero.
#' @param testType either "oneSample" (default) for one correlation, or
#' "twoSample" for the difference between the correlations of two groups.
#' @param exact logical, \code{FALSE} (default) for the z-approximation.
#' \code{TRUE} is not yet available.
#' @param ... further arguments passed to \code{\link{designSaviZ}}, such as
#' alpha, beta, alternative, eType, relevanceTest and alphaRelevance.
#'
#' @returns a 'saviDesign' object as returned by \code{\link{designSaviZ}},
#' with testName "Correlation", exact, and a note on the approximation.
#' @export
#'
#' @examples
#' designSaviCor(rhoMin=0.3)
#' designSaviCor(rhoMin=0.3, beta=0.2, alternative="greater")
designSaviCor <- function(rhoMin, testType=c("oneSample", "twoSample"),
                          exact=FALSE, ...) {
  testType <- match.arg(testType)

  if (isTRUE(exact))
    saviStop("The exact savi test for correlations is not yet available. ",
             "Use exact=FALSE for the z-approximation with Fisher's transform.")

  if (!is.numeric(rhoMin) || length(rhoMin) != 1 || is.na(rhoMin) ||
      abs(rhoMin) >= 1)
    saviStop("rhoMin should be a number between -1 and 1.")

  result <- designSaviZ("meanDiffMin"=atanh(rhoMin), "sigma"=1,
                        "testType"=testType, ...)

  # Note: n pairs count as n - 3 observations of the z-test
  if (!is.null(result[["nPlan"]]))
    result[["nPlan"]] <- result[["nPlan"]]+3

  result[["testName"]] <- "Correlation"
  result[["exact"]] <- FALSE
  result[["rhoMin"]] <- rhoMin
  result[["note"]] <- c(
    result[["note"]],
    paste("z-approximation: savi z-test on Fisher's z-transform atanh(r),",
          "with n - 3 as sample size. The exact test is not yet available."))

  return(result)
}

#' Savi test for correlations
#'
#' Tests whether a correlation is zero, or whether the correlations of two
#' groups are equal. Currently only the z-approximation is available
#' (\code{exact=FALSE}): a savi z-test on Fisher's z-transform atanh(r) of
#' the sample correlation, which is approximately normal with mean atanh(rho)
#' and variance 1/(n-3). The approximation is good for bivariate normal data
#' and not too small samples; the exact test is not yet implemented.
#'
#' The e-values are 1 as long as a group has fewer than 4 pairs, the
#' effective sample size is smaller than nEffMin, or the sample correlation
#' is exactly plus or minus one.
#'
#' The result can be continued with new pairs, see
#' \code{\link{update.saviTest}}: \code{update(object, x=..., y=...)}, and
#' for the second group \code{x2} and \code{y2}.
#'
#' @param x,y numeric vectors of the same length, the pairs of the (first)
#' group. Without data the result is the start of an analysis: no evidence
#' yet, to which data are added with \code{\link{update.saviTest}}.
#' @param x2,y2 numeric vectors of the same length, the pairs of the second
#' group. Only for a design with testType "twoSample".
#' @param designObj an object obtained from \code{\link{designSaviCor}}.
#' @param exact logical, \code{FALSE} for the z-approximation. Default
#' \code{NULL}: as in the designObj. \code{TRUE} is not yet available.
#' @param nEffMin numeric > 0, the e-values are 1 as long as the effective
#' sample size is smaller than nEffMin. Default 2.
#' @param ciValue numeric, the coverage of the confidence sequence. Default
#' \code{NULL} yields 1 - alpha.
#' @param sequential logical, if \code{TRUE} the data are also analysed
#' after each pair. Only for one sample. Default \code{NULL}: \code{TRUE} for
#' one sample of at most 200 pairs.
#' @param maxRoot numeric, as in \code{\link{saviZTest}}.
#'
#' @returns an object of class 'saviTest', with the correlation(s) as
#' estimate, the z-statistic, the e-value, the e-relevance value if the
#' design has a relevance test, and a confidence sequence: for one sample for
#' the correlation, for two samples for the difference on Fisher's z-scale.
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- rnorm(60)
#' y <- 0.5*x+rnorm(60)
#'
#' designObj <- designSaviCor(rhoMin=0.3)
#' saviCorTest(x, y, designObj=designObj)
#'
#' # In batches
#' res <- saviCorTest(designObj=designObj)
#' res <- update(res, x=x[1:25], y=y[1:25])
#' res <- update(res, x=x[26:60], y=y[26:60])
#' res$eValue
saviCorTest <- function(x=NULL, y=NULL, x2=NULL, y2=NULL, designObj=NULL,
                        exact=NULL, nEffMin=2, ciValue=NULL, sequential=NULL,
                        maxRoot=10) {
  isEmptyStart <- length(x)==0 && length(x2)==0

  if (is.null(designObj)) {
    if (isEmptyStart)
      saviStop("Without data a designObj is needed, see designSaviCor().")

    designObj <- designSaviCor(
      0.3, "testType"=if (length(x2) > 0) "twoSample" else "oneSample")
    designObj[["pilot"]] <- TRUE

    warning("No designObj given. Default test computed for a minimal ",
            "correlation of 0.3.")
  }

  if (is.null(exact))
    exact <- isTRUE(designObj[["exact"]])

  if (isTRUE(exact))
    saviStop("The exact savi test for correlations is not yet available. ",
             "Use exact=FALSE for the z-approximation with Fisher's transform.")

  testType <- designObj[["testType"]]

  if (!(testType %in% c("oneSample", "twoSample")))
    saviStop('The designObj should have testType "oneSample" or "twoSample", ',
             "see designSaviCor().")

  if (testType=="oneSample" && length(x2) > 0)
    saviStop("The design is for one sample, thus, only x and y can be given.")

  # Note: The design of a z-test on Fisher's scale also defines this test
  if (!identical(designObj[["testName"]], "Correlation")) {
    designObj[["testName"]] <- "Correlation"
    designObj[["exact"]] <- FALSE
  }

  if (is.null(ciValue))
    ciValue <- 1-designObj[["alpha"]]

  relevanceTest <- isTRUE(designObj[["relevanceTest"]])

  ### The analysis without data ----
  #
  result <- constructSaviTestObj("Z-Test")

  result[["testName"]] <- "Correlation"
  result[["testType"]] <- testType
  result[["exact"]] <- FALSE
  result[["statistic"]] <- c("z"=NA_real_)
  result[["estimate"]] <- NA_real_
  result[["dataName"]] <- if (isEmptyStart) "no data yet" else
    paste(deparse1(substitute(x)), "and", deparse1(substitute(y)))
  result[["designObj"]] <- designObj
  result[["ciValue"]] <- ciValue
  result[["n"]] <- if (testType=="oneSample") c("n1"=0) else c("n1"=0, "n2"=0)
  result[["eValue"]] <- 1
  result[["eRelevance"]] <- if (relevanceTest) 1
  result[["confSeq"]] <- c(-Inf, Inf)
  result[["state"]] <- constructSaviState("Correlation", testType,
                                          "variables"=c("x", "y"))
  result[["analysisSettings"]] <- list("nEffMin"=nEffMin)

  result <- completeSaviObj(result)

  if (isEmptyStart)
    return(result)

  ### The data: one update of the analysis without data ----
  #
  if (is.null(sequential))
    sequential <- testType=="oneSample" && length(x) <= 200

  # Note: A single analysis has no paths, as for the other tests
  result <- updateSaviCor(result, "x"=x, "y"=y, "x2"=x2, "y2"=y2,
                          "sequential"=sequential, "wantPaths"=sequential,
                          "maxRoot"=maxRoot)
  return(result)
}

#' Helper function: Updates a correlation test with new pairs
#'
#' The part of \code{\link{update.saviTest}} for \code{\link{saviCorTest}}.
#'
#' @inheritParams saviCorTest
#' @param object a 'saviTest' object of \code{\link{saviCorTest}}.
#' @param wantPaths as in \code{\link{update.saviTest}}.
#'
#' @returns the updated 'saviTest' object.
#' @keywords internal
#'
#' @examples
#' res <- saviCorTest(designObj=designSaviCor(rhoMin=0.3))
#' res <- safestats:::updateSaviCor(res, x=c(1, 2, 4, 3, 6), y=c(2, 1, 5, 4, 5))
#' res$estimate
updateSaviCor <- function(object, x=NULL, y=NULL, x2=NULL, y2=NULL,
                          sequential=FALSE, wantPaths=TRUE, maxRoot=10) {
  designObj <- object[["designObj"]]
  testType <- object[["testType"]]
  isTwoSample <- testType=="twoSample"
  state <- object[["state"]]

  if (is.null(state))
    saviStop("The object has no state, see saviCorTest().")

  if (!isTwoSample && length(x2) > 0)
    saviStop("The test is for one sample, thus, only x and y can be given.")

  if (sequential && isTwoSample)
    saviStop("sequential=TRUE is only available for one sample. For two ",
             "samples each batch is analysed at its end.")

  cleanPairs <- function(first, second) {
    if (length(first) != length(second))
      saviStop("The two variables of a group should have the same length.")

    if (length(first)==0)
      return(matrix(0, nrow=0, ncol=2))

    isComplete <- stats::complete.cases(first, second)
    cbind(as.numeric(first[isComplete]), as.numeric(second[isComplete]))
  }

  newPairs <- list(cleanPairs(x, y), cleanPairs(x2, y2))[seq_len(1L+isTwoSample)]
  nNew <- vapply(newPairs, nrow, integer(1))

  nEffMin <- object[["analysisSettings"]][["nEffMin"]]

  if (is.null(nEffMin))
    nEffMin <- 2

  relevanceTest <- isTRUE(designObj[["relevanceTest"]])
  ciValue <- object[["ciValue"]]

  paths <- if (wantPaths) saviPaths(object)
  nBefore <- state[["crossMat"]][1, 1, ]

  # Note: An object with data, but without paths, holds one analysis. That
  # analysis is the first row of the paths.
  if (wantPaths && is.null(paths) && sum(nBefore) > 0)
    paths <- data.frame(
      "index"=sum(nBefore), "time"=NA_real_, "n1"=nBefore[1],
      "n2"=if (isTwoSample) nBefore[2] else NA_real_,
      "group"=if (isTwoSample) NA_integer_ else 1L,
      "logE"=log(unname(object[["eValue"]])),
      "logERelevance"=if (relevanceTest) log(object[["eRelevance"]]) else NA_real_,
      "lower"=object[["confSeq"]][1], "upper"=object[["confSeq"]][2])

  if (sum(nNew)==0)
    return(setSaviTestPaths(object, paths))

  firstCentre <- if (is.null(state[["centre"]]))
    newPairs[[which(nNew > 0)[1]]][1, ]

  ## The analyses within the batch ----
  #
  batchRows <- NULL

  if (sequential && nNew[1] > 1) {
    centre <- if (is.null(firstCentre)) state[["centre"]] else firstCentre
    oldMat <- state[["crossMat"]][, , 1]

    xCentred <- newPairs[[1]][, 1]-centre[1]
    yCentred <- newPairs[[1]][, 2]-centre[2]
    keep <- seq_len(nNew[1]-1L)

    someAnalyses <- computeIpdMaCorrelationPaths(
      "n1"=(oldMat[1, 1]+seq_len(nNew[1]))[keep],
      "sum1"=(oldMat[1, 2]+cumsum(xCentred))[keep],
      "sumSq1"=(oldMat[2, 2]+cumsum(xCentred^2))[keep],
      "corSums"=list("sumY1"=(oldMat[1, 3]+cumsum(yCentred))[keep],
                     "sumSqY1"=(oldMat[3, 3]+cumsum(yCentred^2))[keep],
                     "sumXY1"=(oldMat[2, 3]+cumsum(xCentred*yCentred))[keep]),
      "designObj"=designObj, "testType"="oneSample",
      "relevanceTest"=relevanceTest, "nEffMin"=nEffMin)

    # Note: No evidence as long as there are fewer than 4 pairs
    logEVec <- someAnalyses[["logE"]]
    logEVec[is.na(logEVec)] <- 0
    logERelevanceVec <- someAnalyses[["logERelevance"]]

    if (relevanceTest)
      logERelevanceVec[is.na(logERelevanceVec)] <- 0
    else
      logERelevanceVec <- rep(NA_real_, length(keep))

    batchRows <- data.frame(
      "index"=nBefore[1]+keep, "time"=NA_real_, "n1"=nBefore[1]+keep,
      "n2"=NA_real_, "group"=1L, "logE"=logEVec,
      "logERelevance"=logERelevanceVec, "lower"=NA_real_, "upper"=NA_real_)
  }

  ## The state and the analysis at the end of the batch ----
  #
  state <- addSaviStateData(state, newPairs, "centre"=firstCentre)
  state <- recentreSaviState(state)

  finalAnalysis <- computeCorrelationAnalysis(state, designObj, "nEffMin"=nEffMin)

  n <- finalAnalysis[["n"]]
  r <- finalAnalysis[["r"]]
  nEff <- finalAnalysis[["nEff"]]
  zStat <- finalAnalysis[["statistic"]]

  # Note: The confidence sequence of the z-test on Fisher's scale. For one
  # sample it is transformed back to the correlation.
  confSeq <- c(-Inf, Inf)

  if (is.finite(zStat) && nEff >= nEffMin) {
    confSeq <- computeConfidenceIntervalZ(
      "nEff"=nEff, "meanObs"=zStat/sqrt(nEff),
      "parameter"=designObj[["parameter"]], "sigma"=1, "ciValue"=ciValue,
      "alternative"="twoSided", "eType"=designObj[["eType"]],
      "maxRoot"=maxRoot)
  }

  if (!isTwoSample)
    confSeq <- tanh(confSeq)

  batchRows <- rbind(batchRows, data.frame(
    "index"=sum(n), "time"=NA_real_, "n1"=n[1],
    "n2"=if (isTwoSample) n[2] else NA_real_,
    "group"=if (isTwoSample) NA_integer_ else 1L,
    "logE"=log(finalAnalysis[["eValue"]]),
    "logERelevance"=if (relevanceTest) log(finalAnalysis[["eRelevance"]]) else NA_real_,
    "lower"=confSeq[1], "upper"=confSeq[2]))

  state[["crossing"]] <- updateSaviCrossing(
    state[["crossing"]], "nTotal"=batchRows[["index"]],
    "logE"=batchRows[["logE"]], "logERelevance"=batchRows[["logERelevance"]],
    "alpha"=designObj[["alpha"]],
    "alphaRelevance"=if (relevanceTest) designObj[["relevanceTestSim"]][["alpha"]])

  ## Fill: Result ----
  #
  object[["statistic"]] <- c("z"=zStat)
  object[["n"]] <- if (isTwoSample) c("n1"=n[1], "n2"=n[2]) else c("n1"=n[1])
  object[["estimate"]] <- if (isTwoSample)
    c("correlation of x and y"=r[1], "correlation of x2 and y2"=r[2]) else
      c("correlation"=r[1])
  object[["eValue"]] <- finalAnalysis[["eValue"]]
  object[["eRelevance"]] <- finalAnalysis[["eRelevance"]]
  object[["confSeq"]] <- confSeq
  object[["state"]] <- state

  if (wantPaths)
    paths <- rbind(paths, batchRows)

  object <- setSaviTestPaths(object, paths)

  if (identical(object[["dataName"]], "no data yet"))
    object[["dataName"]] <- "data added with update()"

  return(object)
}
