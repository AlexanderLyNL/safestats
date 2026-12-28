#' Helper functions: Check the input of the savi logrank test
#'
#' The checks of \code{\link{saviLogrankTest}}, apart from its computations:
#' \code{checkSaviLogrankDesign} checks the design object,
#' \code{checkSaviLogrankData} the survival times and the grouping variable
#' once these are extracted from the formula or the data, and
#' \code{checkSaviLogrankTestInput} does both. Problems are signalled as
#' errors of class "saviInputError".
#'
#' @inheritParams saviLogrankTest
#'
#' @return \code{checkSaviLogrankDesign} returns \code{invisible(TRUE)}. The
#' other two return a list with survTime, group (as a factor) and
#' groupLevels.
#' @export
#'
#' @examples
#' survData <- generateSurvData(nP=20, nT=20, lambdaP=0.02, lambdaT=0.01,
#'                              seed=1)
#' checked <- checkSaviLogrankTestInput(
#'   survTime=survival::Surv(survData$time, survData$status),
#'   group=survData$group, pilot=TRUE)
#' checked$groupLevels
checkSaviLogrankTestInput <- function(survTime, group, designObj=NULL,
                                      pilot=FALSE) {
  checkSaviLogrankDesign("designObj"=designObj, "pilot"=pilot)
  result <- checkSaviLogrankData("survTime"=survTime, "group"=group)
  return(result)
}

#' @rdname checkSaviLogrankTestInput
#' @export
checkSaviLogrankDesign <- function(designObj=NULL, pilot=FALSE) {
  if (base::isFALSE(pilot) && is.null(designObj))
    saviStop("Please provide a savi logrank design object, or run the function with pilot=TRUE. ",
         "A design object can be obtained by running designSaviLogrank().")

  if (!is.null(designObj)) {
    if (names(designObj[["parameter"]]) != "log(thetaS)" && names(designObj[["parameter"]]) != "thetaS")
      warning("The provided design is not constructed for the logrank test,",
              "please use designSaviLogrank() instead. The test results might be invalid.")
  }

  return(invisible(TRUE))
}

#' @rdname checkSaviLogrankTestInput
#' @export
checkSaviLogrankData <- function(survTime, group) {
  if (is.null(survTime))
    saviStop("Can't extract survTime from the given input (formula or survTime)")

  if (is.null(group))
    saviStop("Can't extract group from the given input (formula or survTime)")

  if (!is.factor(group))
    group <- as.factor(group)

  if (!inherits(survTime, "Surv"))
    saviStop("Provided variable 'survTime' is not of class 'Surv'.",
         "Please preprocess this variable with the Surv function from the survival package.")

  groupLevels <- levels(group)

  if (length(groupLevels) > 2)
    saviStop("K-sample log rank test not yet implemented")

  result <- list("survTime"=survTime, "group"=group,
                 "groupLevels"=groupLevels)
  return(result)
}

#' Safe Anytime-Valid Logrank Test
#'
#' A savi test to test whether there is a difference between two survival curves. This function
#' builds on the Mantel-Cox version of the logrank test.
#'
#' @inheritParams computeLogrankZ
#' @importFrom survival Surv
#'
#' @param formula a formula expression as for other survival models, of the form Surv(time, status) ~ groupingVariable,
#' see \code{\link[survival]{Surv}} for more details.
#' @param designObj a savi logrank design obtained from \code{\link{designSaviLogrank}}.
#' @param data an optional data frame in which to interpret the variables occurring in survTime and group.
#' @param survTime an optional survival time object of class 'Surv' created with \code{\link[survival]{Surv}}, or
#' a name of a column in the data set of class 'Surv'. Does not need specifying if a formula is provided, therefore
#' set to \code{NULL} by default.
#' @param group an optional factor, a grouping variable. Currently, only two levels allowed. Does not need specifying
#' if a formula is provided, therefore set to \code{NULL} by default.
#' @param pilot a logical indicating whether a pilot study is run. If \code{TRUE}, it is assumed that the number of
#' samples is exactly as planned. The default null h0=1 is used, alpha=0.05, and alternative="twoSided" is used.
#' To change these default values, please use \code{\link{designSaviLogrank}}.
#' @param ciValue numeric, represents the ciValue-level of the confidence sequence. Default ciValue=NULL, and
#' ciValue = 1 - alpha, where alpha is taken from the design object.
#' @param previous for internal use by \code{\link{update.saviTest}}: the
#' earlier analysis that is continued. Default \code{NULL}.
#' @param exact a logical indicating whether the exact savi logrank test needs to be performed based on
#' the hypergeometric likelihood. If \code{FALSE} then the savi z-test (for Gaussian data)
#' applied to the logrank z-statistic is used instead. Default \code{NULL} takes the type of the design object, thus,
#' exact unless the design was made with \code{exact=FALSE}.
#' @param sequential a logical indicating whether the e-value (and for the Gaussian test also the confidence
#' sequence) should be stored after each time at which at least one event occurred. Default \code{TRUE}. This is
#' needed for \code{plot()}.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns an object of class 'saviTest', as \code{\link{saviTTest}()}, which can be printed and plotted.
#' An object of class 'saviTest' is a list containing at least the following components:
#'
#' \describe{
#'   \item{statistic}{the logrank z-statistic.}
#'   \item{n}{the number of observed events.}
#'   \item{eValue}{the e-value of the savi test.}
#'   \item{confSeq}{an anytime-valid confidence sequence for the hazard ratio. Only for the Gaussian test, that is,
#'   \code{exact=FALSE}.}
#'   \item{estimate}{an estimate of the hazard ratio. Only for the Gaussian test.}
#'   \item{testType}{"eLogrank" for the exact test, "gLogrank" for the Gaussian test.}
#'   \item{dataName}{a character string giving the name(s) of the data.}
#'   \item{designObj}{an object of class "saviDesign" obtained from \code{\link{designSaviLogrank}}.}
#'   \item{sumStats}{a list containing the time of events, the progression of the risk sets and events.}
#'   \item{eValueVec}{if sequential, the e-values after each time with at least one event.}
#'   \item{n1Vec, nEventsVec}{if sequential, the cumulative number of events at those times. This is the
#'   horizontal axis of \code{plot()}.}
#'   \item{timeVec}{if sequential, the times with at least one event.}
#'   \item{zVec}{if sequential, the logrank z-statistic at those times.}
#'   \item{confSeqMatrix}{if sequential and Gaussian, the confidence sequence for the hazard ratio at those times.}
#'   \item{fpt}{if sequential, the index of the first time at which the e-value is at least 1/alpha, and
#'   \code{Inf} if this did not happen.}
#'   \item{call}{the expression with which this function is called.}
#' }
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
#'
#' @examples
#' # Example taken from survival::survdiff
#'
#' designObj <- designSaviLogrank(hrMin=1/2)
#'
#' ovData <- survival::ovarian
#' ovData$survTime <- survival::Surv(ovData$futime, ovData$fustat)
#'
#' saviLogrankTest(formula=survTime~ rx, data=ovData, designObj=designObj)
#'
#' saviLogrankTest(survTime=survTime, group=rx, data=ovData, designObj=designObj)
#'
#' # The e-value after each event, as for saviTTest()
#' dat <- generateSurvData(nP=300, nT=300, lambdaP=0.0065, lambdaT=0.0065/2,
#'                         seed=1)
#' designObj <- designSaviLogrank(hrMin=1/2, alternative="less")
#' result <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
#'                           designObj=designObj)
#' result
#' plot(result)
#'
#' # The Gaussian test also yields a confidence sequence for the hazard ratio
#' resultG <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
#'                            designObj=designObj, exact=FALSE)
#' plot(resultG, wantConfSeqPlot=TRUE)
#'
#' # Examples taken from coin::logrank_test
#' ## Example data (Callaert, 2003, Tab. 1)
#' #'
#' callaert <- data.frame(
#'   time = c(1, 1, 5, 6, 6, 6, 6, 2, 2, 2, 3, 4, 4, 5, 5),
#'   group = factor(rep(0:1, c(7, 8)))
#' )
#'
#' designObj <- designSaviLogrank(hrMin=1/2)
#'
#' saviLogrankTest(survival::Surv(callaert$time)~callaert$group,
#'                 designObj = designObj)
#'
#' saviLogrankTest(survTime=survival::Surv(callaert$time),
#'                 group=callaert$group, designObj = designObj)
#'
#' result <- saviLogrankTest(survTime=survival::Surv(callaert$time),
#'                 group=callaert$group, designObj = designObj)
#'
#' result
#'
#' ##  Sequentially
#' # Greater
#' eValueGreater <- exp(cumsum(result$sumStats$logEValueGreater))
#' # Less
#' eValueLess <- exp(cumsum(result$sumStats$logEValueLess))
#'
#' # twoSided
#' eValueTwoSided <- 1/2*eValueGreater+1/2*eValueLess
#'
#' eValueTwoSided
#' result$eValue
#'
#' ###### Example switching between savi exact and savi Gaussian logrank test
#'
#' designObj <- designSaviLogrank(0.8, alternative="less")
#'
#' dat <- safestats::generateSurvData(300, 300, 2, 0.0065, 0.0065*0.8, seed=1)
#' survTime <- survival::Surv(dat$time, dat$status)
#'
#' resultE <- saviLogrankTest(survTime ~ dat$group,
#'                            designObj = designObj)
#'
#' resultG <- saviLogrankTest(survTime ~ dat$group,
#'                            designObj = designObj, exact=FALSE)
#'
#' resultE
#' resultG
#'
#' ###### Example switching between savi exact and savi Gaussian logrank test other side
#'
#' designObj <- designSaviLogrank(1/0.8, alternative="greater")
#'
#' resultE <- saviLogrankTest(survTime ~ dat$group,
#'                            designObj = designObj)
#'
#' resultG <- saviLogrankTest(survTime ~ dat$group,
#'                            designObj = designObj, exact=FALSE)
#'
#' if (log(resultE$eValue) >= 0 && log(resultG$eValue) >= 0 )
#'   stop("one-sided wrong")
#'
saviLogrankTest <- function(formula, designObj=NULL, ciValue=NULL, data=NULL, survTime=NULL,
                            group=NULL, pilot=FALSE, exact=NULL, computeZ=TRUE,
                            sequential=TRUE, previous=NULL, ...) {

  result <- constructSaviTestObj("Logrank")

  # Check inputs  ----
  #
  checkSaviLogrankDesign("designObj"=designObj, "pilot"=pilot)

  argumentNames <- getArgs()

  if (!missing(formula)) {
    formulaTerms <- stats::terms(formula)

    if (length(attributes(formulaTerms)[["term.labels"]]) > 1)
      saviStop("Savi log rank test with covariates not yet supported")

    theData <- try(stats::model.frame(formula, data=data, ...))

    if (isTryError(theData))
      saviStop("Formula could not be converted into a model.frame.")

    if (!is.null(survTime))
      warning("Both a formula and survTime specified. survTime is overwritten")

    if (!is.null(group))
      warning("Both a formula and group specified. group is overwritten")

    survTime <- theData[, 1]
    group <- theData[, 2]

    if (is.null(survTime))
      saviStop("Could not extract the survival times from the formula")

    if (is.null(group))
      saviStop("Could not extract the grouping variable from the formula")

    yLabel <- names(theData)[1]
    groupLabel <- names(theData)[2]
  } else {
    if (!missing(data)) {
      survTime <- data[[argumentNames[["survTime"]]]]
      group <- data[[argumentNames[["group"]]]]
    }

    if (is.null(survTime))
      saviStop("Could not extract the provided survTime variable.")

    if (is.null(group))
      saviStop("Could not extract the provided group variable.")

    yLabel <- extractNameFromArgs(argumentNames, "survTime")
    groupLabel <- extractNameFromArgs(argumentNames, "group")
  }

  # Check data survTime----
  #
  # Note: Checking the data is separate from the computations
  checkedData <- checkSaviLogrankData("survTime"=survTime, "group"=group)
  group <- checkedData[["group"]]
  groupLevels <- checkedData[["groupLevels"]]

  dataSetName <- argumentNames[["data"]]

  # Note: The data can be given as a call, such as subset(dat, ...)
  if (length(dataSetName) > 1)
    dataSetName <- paste0(dataSetName[1], "(",
                          paste(dataSetName[-1], collapse=", "), ")")

  dataName <- if (is.null(dataSetName)) "" else paste0(dataSetName, ": ")

  dataName <- paste0(dataName, yLabel, " by ", groupLabel, " (",
                     paste(groupLevels, collapse=", "), ")")

  # Check designObj ----
  #
  if (isTRUE(pilot)) {
    alpha <- 0.05
    alternative <- "twoSided"
    h0 <- 1

    survTimeMatrix <- as.matrix(survTime)
    nEvents <- sum(survTimeMatrix[, "status"]==1)

    if (is.null(designObj)) {
      designObj <- designSaviLogrank(
        "hrMin"=NULL, "beta"=NULL, "nEvents"=nEvents, "alpha"=alpha,
        "alternative"=alternative, "h0"=h0, "exact"=FALSE)
      designObj[["pilot"]] <- TRUE
    } else {
      warning("The pilot flag is ignored, since a designObj is given",
              "The analysis will be run based on the designObj.")
    }
  }

  # Note: By default the test is of the same type as the design
  #
  if (is.null(exact))
    exact <- if (is.null(designObj[["exact"]])) TRUE else isTRUE(designObj[["exact"]])

  if (!exact)
    computeZ <- TRUE

  alpha <- designObj[["alpha"]]
  alternative <- designObj[["alternative"]]
  ratio <- designObj[["ratio"]]
  h0 <- designObj[["h0"]]

  if (is.null(ratio))
    ratio <- 1

  thetaS <- designObj[["parameter"]]

  # Note(Alexander): Sign is needed for the savi Gaussian logrank test
  #
  phiS <- log(thetaS)

  # Note(Alexander): Remove sign for savi exact logrank test
  #
  if (thetaS > 1)
    thetaS <- 1/thetaS

  # Compute stats ------
  #
  # Note: A continued analysis only processes the event times after the
  # last one of the earlier analysis, and adds them to its sums
  previousStats <- if (!is.null(previous)) previous[["sumStats"]]
  afterTime <- NULL

  if (!is.null(previousStats) && length(previousStats[["stopTimeVector"]]) > 0) {
    afterTime <- max(previousStats[["stopTimeVector"]])

    survMatrix <- as.matrix(survTime)
    eventTimes <- survMatrix[survMatrix[, "status"]==1,
                             if ("stop" %in% colnames(survMatrix)) "stop" else "time"]

    if (sum(eventTimes <= afterTime) != previousStats[["nEvents"]])
      saviStop("The data don't agree with the earlier analysis: up to time ",
               format(afterTime), " the earlier analysis has ",
               previousStats[["nEvents"]], " events, and the new data have ",
               sum(eventTimes <= afterTime), ". update() needs the data as ",
               "they are now, in which the past is unchanged. Otherwise run ",
               "saviLogrankTest() on all data.")

    if (!any(eventTimes > afterTime))
      return(previous)
  } else {
    previousStats <- NULL
  }

  sumStats <- computeLogrankZ("survObj"=survTime, "group"=group,
                              "computeZ"=computeZ, "computeExactE"=exact,
                              "theta0"=h0, "thetaS"=thetaS,
                              "afterTime"=afterTime)

  if (!is.null(previousStats))
    sumStats <- mergeLogrankSumStats(previousStats, sumStats)

  nEvents <- sumStats[["nEvents"]]

  result[["testType"]] <- if (exact) "eLogrank" else "gLogrank"
  result[["exact"]] <- exact
  result[["dataName"]] <- dataName
  result[["designObj"]] <- designObj
  result[["call"]] <- sys.call()

  # Note: For update(): the settings of this call hold for the updates
  result[["analysisSettings"]] <- list(
    "formula"=if (!missing(formula)) formula, "exact"=exact,
    "computeZ"=computeZ, "sequential"=sequential, "ciValue"=ciValue)

  # Note: Without events there is no evidence, thus, e-value 1
  #
  if (is.null(nEvents) || nEvents == 0) {
    result[["n"]] <- c("nEvents"=0)
    result[["eValue"]] <- c("e"=1)
    result[["sumStats"]] <- sumStats
    result[["ciValue"]] <- NULL
    result[["note"]] <- "No events observed."
    return(result)
  }

  # Vars for the sequential analysis: one entry per time with at least one event
  #
  eValueVec <- confSeqMatrix <- zVec <- NULL
  nEventsVec <- cumsum(sumStats[["obs0Vector"]] + sumStats[["obs1Vector"]])
  timeVec <- sumStats[["stopTimeVector"]]
  nEffVec <- ratio/(1+ratio)^2*nEventsVec
  mIter <- length(nEventsVec)

  if (computeZ) {
    cumVar <- cumsum(sumStats[["varVector"]])
    zVec <- cumsum(sumStats[["oMinEVector"]])/sqrt(cumVar)
    zVec[cumVar <= 0] <- 0
  }

  # Compute e-value ------
  #
  if (exact) {
    cumLogLess <- cumsum(sumStats[["logEValueLess"]])
    cumLogGreater <- cumsum(sumStats[["logEValueGreater"]])

    eValueVec <- switch(alternative,
                        "greater"=exp(cumLogGreater),
                        "less"=exp(cumLogLess),
                        "twoSided"=1/2*exp(cumLogGreater)+1/2*exp(cumLogLess))

    eValue <- eValueVec[mIter]

    if (computeZ)
      result[["statistic"]] <- sumStats[["z"]]

    result[["ciValue"]] <- NULL
  } else {
    nEff <- ratio/(1+ratio)^2*nEvents

    zStat <- sumStats[["z"]]
    meanObs <- zStat/sqrt(nEff)

    result[["statistic"]] <- zStat
    result[["estimate"]] <- c("hazard ratio"=exp(meanObs))

    if (is.null(ciValue))
      ciValue <- 1 - alpha

    # Note(Alexander): This is the same as
    #     zStat <- sqrt(nEff)*(meanObs - log(h0))
    #
    # but to avoid rounding errors zStat is used instead
    #
    # Note: The Gaussian test uses the e-variable type of the design
    #
    gaussianEType <- designObj[["eType"]]

    if (is.null(gaussianEType))
      gaussianEType <- "mom"

    tempParameter <- matchEParameterWith(
      "parameter"=NULL,
      "analysisType"="z",
      "esMin"=phiS, "sigma"=1,
      "alternative"=alternative,
      "eType"=gaussianEType, exact=FALSE
    )

    computeGaussianEValue <- function(z, nEff) {
      tempResult <- saviZTestStat(
        "z"=unname(z - sqrt(nEff)*log(h0)), "parameter"=tempParameter,
        "n1"=nEff, "n2"=NULL, "alternative"=alternative,
        "paired"=FALSE, "sigma"=1, "eType"=gaussianEType)
      return(tempResult)
    }

    computeGaussianConfSeq <- function(z, nEff) {
      tempConfSeq <- computeConfidenceIntervalZ(
        "nEff"=nEff, "meanObs"=z/sqrt(nEff),
        "parameter"=1/2*phiS^2, "sigma"=1,
        "ciValue"=ciValue, "alternative"="twoSided",
        "eType"="mom")
      return(exp(tempConfSeq))
    }

    tempResult <- computeGaussianEValue(zStat, nEff)
    eValue <- tempResult[["eValue"]]
    result[["eValueApproxError"]] <- tempResult[["eValueApproxError"]]

    result[["ciValue"]] <- ciValue
    result[["confSeq"]] <- computeGaussianConfSeq(zStat, nEff)

    if (isTRUE(sequential)) {
      eValueVec <- numeric(mIter)
      confSeqMatrix <- matrix(nrow=mIter, ncol=2)

      # Note: A continued analysis keeps the analyses it already has
      nDone <- 0L

      if (!is.null(previousStats) && !is.null(previous[["eValueVec"]]) &&
          is.matrix(previous[["confSeqMatrix"]]) &&
          length(previous[["eValueVec"]])==length(previousStats[["stopTimeVector"]]) &&
          length(previous[["eValueVec"]]) < mIter) {
        nDone <- length(previous[["eValueVec"]])
        eValueVec[seq_len(nDone)] <- previous[["eValueVec"]]
        confSeqMatrix[seq_len(nDone), ] <- previous[["confSeqMatrix"]]
      }

      for (i in seq_len(mIter)[seq_len(mIter) > nDone]) {
        eValueVec[i] <- computeGaussianEValue(zVec[i], nEffVec[i])[["eValue"]]
        confSeqMatrix[i, ] <- computeGaussianConfSeq(zVec[i], nEffVec[i])
      }
    }
  }

  names(eValue) <- "e"
  names(nEvents) <- "nEvents"

  if (!is.null(result[["statistic"]]))
    names(result[["statistic"]]) <- "z"

  result[["n"]] <- nEvents
  result[["eValue"]] <- eValue

  sumStats[["ratio"]] <- ratio
  result[["sumStats"]] <- sumStats

  # Fill sequential ----
  #
  if (isTRUE(sequential)) {
    result[["eValueVec"]] <- unname(eValueVec)
    result[["confSeqMatrix"]] <- confSeqMatrix

    # Note: n1Vec is the horizontal axis of plot.saviTest(), here the
    # number of events
    #
    result[["n1Vec"]] <- nEventsVec
    result[["nEventsVec"]] <- nEventsVec
    result[["timeVec"]] <- timeVec
    result[["zVec"]] <- zVec

    result[["fpt"]] <- suppressWarnings(
      min(which(eValueVec >= 1/alpha))
    )
  }

  result <- completeSaviObj(result)
  return(result)
}


#' @describeIn saviLogrankTest Savi Logrank Test based on Summary Statistic Z
#' All provided data (i.e., z-scores) are assumed to be centred on a hazard ratio = 1, thus, log(hr) = 0 ,
#' and the proper (e.g., hypergeometric) scaling is applied to the data, so sigma = 1. The null hypothesis
#' in the design object pertains to the population and is allowed to differ from log(theta) = 0.
#'
#' @param z numeric representing the observed logrank z statistic.
#' @param nEvents numeric > 0, observed number of events.
#' @param dataNull numeric > 0, the null hypothesis corresponding to the z statistics.
#' By default dataNull = 1 representing equality of the hazard ratio.
#' @param sigma numeric > 0, scaling in the data.
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
saviLogrankTestStat <- function(z, nEvents, designObj, ciValue=NULL,
                                dataNull=1, sigma=1) {

  if (length(z) != length(nEvents))
    saviStop("The provided number of z-scores and number of events not equal.")

  names(nEvents) <- "nEvents"

  result <- list("statistic"=z, "n"=nEvents, "estimate"=NULL, "eValue"=NULL,
                 "confSeq"=NULL, "testType"="logrank", "dataName"="Logrank z")

  if (is.null(ciValue))
    ciValue <- 1 - designObj[["alpha"]]

  nEff <- designObj[["ratio"]]/(1+designObj[["ratio"]])^2*nEvents

  # Note(Alexander): Assumed the data are centred at log(hr)=0 and standardised,
  # thus, sigma = 1 data scale
  if (length(z)==1) {
    meanObs <- sigma*z/sqrt(nEff) + log(dataNull)
    # TODO(Alexander): For the standard version with h0 = 1 this doesn't matter at all of course
    #                  Do check when dataNull different from population null again
    zStat <- z - sqrt(nEff)/sigma*log(designObj[["h0"]])
  } else {
    meanObs <- sum(sigma*z/sqrt(nEff)+log(dataNull))/sum(nEff)
    zStat <- sqrt(nEff)/sigma*(meanObs - log(designObj[["h0"]]))
  }

  phiS <- log(designObj[["parameter"]])

  gaussianEType <- designObj[["eType"]]

  if (is.null(gaussianEType))
    gaussianEType <- "mom"

  tempParameter <- matchEParameterWith(
    "parameter"=NULL,
    "analysisType"="z",
    "esMin"=phiS, "sigma"=1,
    "alternative"=designObj[["alternative"]],
    "eType"=gaussianEType, exact=FALSE
  )

  tempResult <- saviZTestStat("z"=unname(zStat), "parameter"=tempParameter,
                              "n1"=nEff, "n2"=NULL,
                              "alternative"=designObj[["alternative"]],
                              "paired"=FALSE, "sigma"=1,
                              "eType"=gaussianEType)

  eValue <- tempResult[["eValue"]]
  names(eValue) <- "e"

  tempConfSeq <- computeConfidenceIntervalZ(
    "nEff"=nEff, "meanObs"=meanObs, "parameter"=1/2*phiS^2,
    "sigma"=1, "ciValue"=ciValue, "alternative"="twoSided",
    "eType"="mom")

  result[["confSeq"]] <- exp(tempConfSeq)

  result[["eValue"]] <- eValue
  result[["eValueApproxError"]] <- tempResult[["eValueApproxError"]]
  result[["ciValue"]] <- ciValue
  result[["testName"]] <- "Logrank"
  result[["designObj"]] <- designObj

  names(result[["statistic"]]) <- "z"
  class(result) <- "saviTest"
  result <- completeSaviObj(result)
  return(result)
}


#' Designs a Safe Anytime-Valid Logrank Test Experiment
#'
#' A designed experiment requires (1) an anticipated number of events nEvents, or even better nPlan, the number of
#' participants to be recruited in the study, and (2) the parameter of the savi test, i.e., thetaS. Provided with a
#' clinically relevant minimal hazard ratio hrMin, this function outputs thetaS = hrMin as the savi test defining
#' parameter in accordance to the GROW criterion. If a tolerable type II error beta is provided then nEvents can be
#' sampled. The sampled nEvents is then the smallest nEvents for which hrMin is found with power of at least 1 - beta
#' under optional stopping. If exact equal \code{FALSE}, then the computations exploit the local asymptotic normal
#' approximation to sampling distribution of the logrank test derived by Schoenfeld (1981).
#'
#'
#' @inheritParams designSaviZ
#' @param nEvents numeric > 0, targetted number of events.
#' @param h0 numeric > 0, represents the null hypothesis, default h0=1.
#' @param hrMin numeric that defines the minimal relevant hazard ratio, the smallest hazard ratio that we want to
#' detect.
#' @param exact a logical indicating whether the design should be based on the exact savi logrank test based on the
#' hypergeometric likelihood. Default is \code{TRUE}, if \code{FALSE} then the design is based on a  savi z-test.
#' @param ratio numeric > 0 representing the randomisation ratio of condition 2 (Treatment) over condition 1 (Placebo),
#' thus, m1/m0. Note that m1 and m0 are not used to specify ratio. Ratio is only used when \code{zApprox=TRUE}, which
#' ignores m1 and m0.
#' @param power numeric in (0, 1) that specifies the desired power, that is, the targetted chance to stop for
#' the alternative over the null hypothesis, when the alternative holds true. Note that prior to version 0.8.8
#' power <- 1-beta. This overrides the "beta" argument
#' @param alternative a character string specifying the alternative hypothesis, which must be one of
#' "twoSided" (default),"greater" or "less". The alternative is pitted against the null hypothesis of equality
#' of the survival distributions. More specifically, let lambda1 be the hazard rate of group 1 (i.e., placebo), and
#' lambda2 the hazard ratio of group 2 (i.e., treatment), then the null hypothesis states that the hazard ratio
#' theta = lambda2/lambda1 = 1. If alternative = "less", the null hypothesis is compared to theta < 1, thus,
#' lambda2 < lambda1, that is, the hazard of group 2 (i.e., treatment) is less than that of group 1 (i.e., placebo),
#' hence, the treatment is beneficial. If alternative = "greater", then the null hypothesis is compared to theta > 1,
#' thus, lambda2 > lambda1, hence, harm.
#' @param m0 Number of subjects in the control group 0/1 at the beginning of the trial, i.e., \code{nPlan[1]}.
#' @param m1 Number of subjects in the treatment group 1/2 at the beginning of the trial, i.e., \code{nPlan[2]}.
#' @param parameter Numeric > 0, represents the savi tests defining thetaS. Default NULL so it's decided by the
#' algorithm, typically, this equals hrMin, which corresponds to the GROW choice.
#' @param nSim integer > 0, the number of simulations needed to compute power or the number of events for the exact
#' savi logrank test under continuous monitoring
#' @param groupSizePerTimeFunction A function without parameters and integer output. This function provides the number
#' of events at each time step. For instance, if \code{rpois(1, 7)} leads to a random number of events at each time
#' step.
#' @param nBoot integer > 0 representing the number of bootstrap samples to assess the accuracy of the approximation of
#' power or nEvents for the exact savi logrank test under continuous monitoring
#' @param pb logical, if \code{TRUE}, then show progress bar.
#' @param relevanceTest logical, if \code{TRUE} then impose rule to stop
#' for minimal efficiency if e <= alphaRelevance. Default \code{FALSE}.
#' @param relevanceSize numeric, the minimal clinical relevant standardised mean
#' difference that we do not want to miss under the alternative.
#' Default relevanceSize=NULL implies relevanceSize=abs(meanDiffMin)
#' @param wantEValuesAtNMax logical. If \code{TRUE} then compute eValues at nMax. Default \code{FALSE}.
#' @param wantSimData logical. If \code{TRUE}, then output the simulated data.
#'
#' @param hrTrue numeric > 0, the hazard ratio with which the data are simulated. Default \code{NULL} sets it to
#' hrMin.
#' @param nPlan numeric > 0, an alias of nEvents, the name used by the other savi design functions such as
#' \code{\link{designSaviT}()}. Only used if nEvents is \code{NULL}.
#' @param wantSampling logical, if \code{FALSE} then no simulations are run, and only the parameter of the test is
#' set. Default \code{TRUE}.
#'
#' @return Returns an object of class 'saviDesign', as \code{\link{designSaviT}()}, which can be printed and, if
#' simulations were run, plotted. It includes:
#'
#' \describe{
#'   \item{nPlan}{the planned number of events (with name "nEvents"), either (1) specified by the user, or
#'   (2) simulated based on the power and hrMin. As for the other savi designs it is stored as nPlan.}
#'   \item{nPlanTwoSe}{twice the bootstrap standard error of the simulated nPlan.}
#'   \item{nMean}{the mean number of events when the experiment is stopped as soon as the e-value
#'   is at least 1/alpha, or nPlan is reached.}
#'   \item{nPlanBatch}{the number of events at which the simulations were stopped. For hazard ratios between 0.3 and
#'   3.33 this is the number of events needed if the data can only be analysed once, based on the Gaussian
#'   approximation.}
#'   \item{parameter}{the parameter that defines the savi test, thetaS.}
#'   \item{esMin}{the minimally clinically relevant hazard ratio specified by the user.}
#'   \item{esTrue}{the hazard ratio with which the data were simulated.}
#'   \item{alpha}{the tolerable type I error provided by the user.}
#'   \item{power}{the power, either (1) specified by the user, or (2) simulated based on nEvents and hrMin.}
#'   \item{alternative}{any of "twoSided", "greater", "less" provided by the user.}
#'   \item{testType}{"eLogrank" for the exact test, "gLogrank" for the Gaussian test.}
#'   \item{testName}{"Logrank".}
#'   \item{ratio}{default is 1. It defines the ratio between the planned randomisation of
#'   condition 2 over condition 1.}
#'   \item{samplePaths}{the simulated e-values after each event, a sparse matrix with a row per simulated trial.
#'   After the first time the e-value is at least 1/alpha it is kept constant.}
#'   \item{breakVector}{a sparse vector with a 1 for each simulated trial that did not reach 1/alpha.}
#'   \item{designScenario}{"1a" if nPlan was simulated, "1b" without simulations, "2" if the power was simulated.}
#'   \item{pilot}{\code{FALSE} to indicate that the design is not a pilot study.}
#'   \item{call}{the expression with which this function is called.}
#' }
#'
#' @export
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'   `r addCite(schoenfeld1981asymptotic)`
#'
#' @examples
#' designSaviLogrank(hrMin=0.7)
#' designSaviLogrank(hrMin=0.7, exact=FALSE)
#' designSaviLogrank(hrMin=0.7, beta=0.3, nSim=10)
#' designSaviLogrank(hrMin=0.7, nEvents=190, nSim=10)
#'
#' # As for designSaviT(), designs with simulations can be plotted
#' designObj <- designSaviLogrank(hrMin=0.5, power=0.8, alternative="less",
#'                                nSim=100, pb=FALSE, seed=1)
#' designObj
#' plot(designObj)
designSaviLogrank <- function(
    hrMin=NULL, power=NULL, nEvents=NULL,
    alpha=0.05, h0=1, alternative=c("twoSided", "greater", "less"),
    m0=50000L, m1=50000L,
    testType=c("exactLogrank", "gaussianLogrank"),
    ratio=1, exact=TRUE, parameter=NULL,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow"),
    wantSamplePaths=TRUE,
    groupSizePerTimeFunction=returnOne,
    pb=TRUE, seed=NULL, nSim=1e3L, nBoot=nSim,
    beta=NULL, relevanceTest=FALSE, relevanceSize=NULL,
    wantEValuesAtNMax=NULL, wantSimData=FALSE,
    hrTrue=NULL, nPlan=NULL, wantSampling=TRUE, ...) {
  preserveSeedOnExit(seed)

  checkSaviInput(0 < alpha, alpha < 1)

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

  if (testType=="gaussianLogrank")
    exact <- FALSE

  # Note: As in designSaviT() the planned sample size is called nPlan. For the
  # logrank test this is the planned number of events.
  #
  if (is.null(nEvents) && !is.null(nPlan))
    nEvents <- nPlan

  if (isTRUE(relevanceTest)) {
    warning("The relevance test is not yet implemented for the logrank test. ",
            "relevanceTest is set to FALSE.")
    relevanceTest <- FALSE
  }

  # Note: Only the exact test, which has a point prior on the hazard ratio
  # thetaS, takes the reciprocal of a hazard ratio on the wrong side of a
  # one-sided alternative. The Gaussian test is defined on the log hazard
  # ratio, of which designSaviZ() and saviZTestStat() handle the side: by
  # the sign for "grow", and by restricting the prior to that side otherwise
  if (isTRUE(exact)) {
    if (!is.null(hrMin))
      hrMin <- checkAndReturnsEsMinParameterSide("paramToCheck"=hrMin, "alternative"=alternative, "esMinName"="hrMin")

    if (!is.null(parameter))
      parameter <- checkAndReturnsEsMinParameterSide("paramToCheck"=parameter, "alternative"=alternative, "esMinName"="thetaS")

    if (!is.null(hrTrue))
      hrTrue <- checkAndReturnsEsMinParameterSide("paramToCheck"=hrTrue, "alternative"=alternative, "esMinName"="hrMin")
  }

  if (is.null(hrTrue))
    hrTrue <- hrMin

  thetaS <- if (is.null(parameter)) hrMin else parameter

  power <- matchPowerWith("power"=power, "beta"=beta)

  if (!exact) {
    # Gaussian approximation ----
    #
    if (!is.null(hrMin)) {
      logHazardRatio <- if (alternative=="twoSided") abs(log(hrMin)) else log(hrMin)
      meanDiffMin <- logHazardRatio*sqrt(ratio)/(1+ratio)
    } else {
      logHazardRatio <- NULL
      meanDiffMin <- NULL
    }

    # Note(Alexander): I scaled meanDiffMin so I can get nPlan correct.
    # I'll scale back below
    #
    if (!is.null(hrTrue)) {
      logHazardRatioTrue <- if (alternative=="twoSided") abs(log(hrTrue)) else log(hrTrue)
      meanDiffTrue <- logHazardRatioTrue*sqrt(ratio)/(1+ratio)
    } else {
      meanDiffTrue <- NULL
    }

    result <- designSaviZ("meanDiffMin"=meanDiffMin , "power"=power,
                          "alpha"=alpha, "nPlan"=nEvents,
                          "alternative"=alternative, "eType"=eType,
                          "meanDiffTrue"=meanDiffTrue,
                          "sigma"=1, "testType"="oneSample",
                          "pb"=pb, "seed"=seed, "nSim"=nSim, "nBoot"=nBoot,
                          "wantSamplePaths"=wantSamplePaths)

    # Note: As for the other savi designs the planned sample size is nPlan,
    # which for the logrank test is the planned number of events
    #
    nEventsBatch <- result[["nPlanBatch"]]

    for (item in c("nPlan", "nPlanBatch")) {
      if (!is.null(result[[item]]))
        names(result[[item]]) <- sub("^n1?Plan", "nEvents", item)
    }

    if (!is.null(result[["nMean"]]))
      names(result[["nMean"]]) <- "nEventsMean"

    # Note: Further notes, such as on the power, are kept
    if (!is.null(nEventsBatch)) {
      result[["note"]] <- c(paste0("If it is only possible to look at the data once, ",
                                   "then nEvents = ", nEventsBatch[1], "."),
                            result[["note"]][-1])
    }

    result[["parameter"]] <- if (!is.null(parameter)) {
      parameter
    } else if (!is.null(hrMin)) {
      thetaS
    } else {
      # Note: Without hrMin the z-design finds the parameter with the narrowest
      # confidence interval at nEvents, and its esMin is the scaled log hazard
      # ratio log(hr)*sqrt(ratio)/(1+ratio), as above. thetaS is the hazard
      # ratio itself. (exp of the z-parameter, such as gMom, is not a hazard ratio.)
      exp(unname(result[["esMin"]])*(1+ratio)/sqrt(ratio))
    }

    names(result[["parameter"]]) <- "thetaS"

    if (!is.null(hrMin))
      names(hrMin) <- "hazard ratio"

    result[["esMin"]] <- hrMin
    result[["esTrue"]] <- hrTrue

    result[["testType"]] <- "gLogrank"
    result[["testName"]] <- "Logrank"
    result[["paired"]] <- NULL
    result[["call"]] <- sys.call()

    if (!is.null(h0))
      names(h0) <- "theta"

    result[["h0"]] <- h0
    result[["ratio"]] <- ratio
    result[["exact"]] <- exact

    class(result) <- "saviDesign"
    return(result)
  }

  # Exact ----
  #
  result <- constructSaviDesignObj("Logrank")

  if (missing(m1) && !missing(ratio))
    m1 <- ceil(ratio*m0)

  ratio <- m1/m0

  designScenario <- NULL
  tempResult <- list()

  if (!is.null(hrMin) && !is.null(power) && is.null(nEvents) && wantSampling) {
    designScenario <- "1a"

    samplingResult <- computeLogrankNEvents(
      "hrMin"=hrMin, "power"=power, "hrTrue"=hrTrue, "m0"=m0, "m1"=m1,
      "alpha"=alpha, "alternative"=alternative, "nSim"=nSim, "nBoot"=nBoot,
      "groupSizePerTimeFunction"=groupSizePerTimeFunction,
      "parameter"=parameter, "pb"=pb, "seed"=seed,
      "wantSamplePaths"=wantSamplePaths, "wantSimData"=wantSimData)

    tempResult <- designSavi1aHelper(
      "samplingResult"=samplingResult, "esMin"=hrMin, "power"=power,
      "beta"=NULL, "ratio"=1, "testType"="oneSample")

    names(tempResult[["nPlan"]]) <- "nEvents"
    names(tempResult[["nMean"]]) <- "nEventsMean"

    nEventsBatch <- tempResult[["nPlanBatch"]]

    if (!is.null(nEventsBatch))
      names(tempResult[["nPlanBatch"]]) <- "nEventsBatch"

    # Note: The batch number of events is based on the Gaussian
    # approximation of Schoenfeld (1981)
    #
    # Further notes, such as on the power, are kept
    furtherNotes <- tempResult[["note"]][-1]

    batchNote <- if (isTRUE(samplingResult[["batchApprox"]])) {
      paste0("If it is only possible to look at the data once, ",
             "then nEvents = ", nEventsBatch, " (Gaussian approximation).")
    } else {
      NULL
    }

    tempResult[["note"]] <- c(batchNote, furtherNotes)

    if (length(tempResult[["note"]])==0)
      tempResult["note"] <- list(NULL)
  } else if (!is.null(hrMin) && is.null(nEvents)) {
    designScenario <- "1b"

    tempResult <- list("parameter"=thetaS, "esMin"=hrMin)
  } else if (is.null(hrMin) && is.null(power) && !is.null(nEvents)) {
    # TODO(Alexander):
    # - For the case with only nEvents,
    # - How to do GROW? Or forget about it.
    #
    #       Do we have a PILOT version for this?

    warning("Designs without minimal clinically relevant hazard ratios not yet implemented")
  } else if (!is.null(hrMin) && is.null(power) && !is.null(nEvents)) {
    designScenario <- "2"

    samplingResult <- computeLogrankBetaFrom(
      "hrMin"=hrMin, "nEvents"=nEvents, "hrTrue"=hrTrue, "m0"=m0, "m1"=m1,
      "alpha"=alpha, "alternative"=alternative, "nSim"=nSim, "nBoot"=nBoot,
      "groupSizePerTimeFunction"=groupSizePerTimeFunction,
      "parameter"=parameter, "pb"=pb, "seed"=seed,
      "wantSamplePaths"=wantSamplePaths, "wantSimData"=wantSimData)

    tempResult <- designSavi2Helper(
      "samplingResult"=samplingResult, "esMin"=hrMin, "nPlan"=nEvents,
      "ratio"=ratio, "testType"="oneSample")

    names(tempResult[["nPlan"]]) <- "nEvents"

    # Note: As for the other savi designs the power is reported
    tempResult[["beta"]] <- tempResult[["betaTwoSe"]] <- tempResult[["bootObjBeta"]] <- NULL
  } else if (is.null(hrMin) && !is.null(power) && !is.null(nEvents)) {
    # TODO(Alexander): Normal approximation. Flag normal approximation
    warning("Designs without minimal clinically relevant hazard ratios not yet implemented")
  }

  if (is.null(designScenario)) {
    saviStop("Can't design: Please provide this function with either: \n",
         "(1.a) non-null hrMin, non-null power and NULL nEvents, or \n",
         "(1.b) non-null hrMin, NULL power, and NULL nEvents, or \n",
         "(2) non-null hrMin, NULL power and non-null nEvents.")
  }

  # Fill and name ----
  #
  result <- utils::modifyList(result, tempResult)

  if (!is.null(thetaS))
    names(thetaS) <- "thetaS"

  names(hrMin) <- "hazard ratio"

  if (!is.null(h0))
    names(h0) <- "theta"

  result[["parameter"]] <- thetaS
  result[["esMin"]] <- hrMin
  result[["esTrue"]] <- unname(hrTrue)
  result[["alpha"]] <- alpha
  result[["alternative"]] <- alternative
  result[["h0"]] <- h0
  result[["testType"]] <- "eLogrank"
  result[["testName"]] <- "Logrank"
  result[["exact"]] <- exact
  result[["ratio"]] <- ratio
  result[["pilot"]] <- FALSE
  result[["designScenario"]] <- designScenario
  result[["relevanceTest"]] <- relevanceTest
  result[["call"]] <- sys.call()

  result <- Filter(Negate(is.null), result)
  class(result) <- "saviDesign"

  result <- completeSaviObj(result)
  return(result)
}


#' Helper function to design a savi logrank test (output beta)
#'
#' Finds the parameter and beta when provided with only alpha, esMin, and nPlan
#'
#' @inheritParams designSaviLogrank
#'
#' @return A list with the parameter and beta amongst other items
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'   `r addCite(schoenfeld1981asymptotic)`
#'
#' @export
#'
#' @examples
#' designSaviLogrank2WantBeta(hrMin=0.9, nEvents=7, nSim=10)
designSaviLogrank2WantBeta <- function(
    hrMin, nEvents,
    alpha=0.05, alternative=c("twoSided", "greater", "less"),
    m0=50000L, m1=50000L,
    testType=c("oneSample", "paired", "twoSample"),
    ratio=1, parameter=NULL,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow"),
    wantSamplePaths=TRUE,
    groupSizePerTimeFunction=returnOne,
    pb=TRUE, seed=NULL, nSim=1e3L, nBoot=nSim, ...) {
  preserveSeedOnExit(seed)


  alternative <- match.arg(alternative)
  eType <- match.arg(eType)
  testType <- match.arg(testType)

  samplingResult <- computeLogrankBetaFrom(
    "hrMin"=hrMin, "nEvents"=nEvents,
    "alpha"=alpha, "alternative"=alternative,
    "m0"=m0, "m1"=m1,
    "testType"=testType, "ratio"=1, "parameter"=parameter,
    "eType"=eType, "wantSamplePaths"=wantSamplePaths,
    "groupSizePerTimeFunction"=returnOne,
    "pb"=pb, "seed"=seed, "nSim"=nSim, "nBoot"=nBoot)

  #

  beta <- samplingResult[["beta"]]
  bootObjBeta <- samplingResult[["bootObjBeta"]]
  betaTwoSe <- 2*bootObjBeta[["bootSe"]]

  logImpliedTarget <- samplingResult[["logImpliedTarget"]]
  bootObjLogImpliedTarget <- samplingResult[["bootObjLogImpliedTarget"]]
  logImpliedTargetTwoSe <- 2*bootObjLogImpliedTarget[["bootSe"]]
}



#' Helper function computes single component of the logrank statistic
#'
#' @param obs0 integer, number of observations in the control group
#' @param obs1 integer, number of observations in the treatment group
#' @param y0 integer, total number of participants in the control group
#' @param y1 integer, total number of participants in the treatment group
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns a list containing at least the following components:
#' \describe{
#'   \item{oMinE}{observed minus expected.}
#'   \item{v}{hypergeometric variance.}
#' }
#' @export
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @examples
#' y0Vector <- c(6, 4, 4, 1, 0)
#' y1Vector <- c(6, 6, 5, 2, 2)
#' obs0Vector <- c(1, 0, 2, 1, 0)
#' obs1Vector <- c(0, 1, 1, 0, 1)
#'
#' varVector <- oMinEVector <-y0Vector
#'
#' for (i in seq_along(y0Vector)) {
#'   tempResult <- logrankSingleZ(obs0=obs0Vector[i], obs1=obs1Vector[i],
#'                               y0=y0Vector[i], y1=y1Vector[i])
#'   oMinEVector[i] <- tempResult[["oMinE"]]
#'   varVector[i] <- tempResult[["v"]]
#' }
#'
#' sum(oMinEVector)/sqrt(sum(varVector))
#'
logrankSingleZ <- function(obs0, obs1, y0, y1, ...) {
  dTotal <- obs0 + obs1
  yTotal <- y0 + y1

  o1 <- obs1
  e1 <- dTotal*y1/yTotal

  if (yTotal==1) {
    variance <- 0
  } else {
    logVar <- log(y0)+log(y1)+log(dTotal)+log(yTotal-dTotal) -
      (2*log(yTotal) + log(yTotal-1))
    variance <- exp(logVar)
  }

  result <- list("oMinE"=o1-e1, "v"=variance)
  return(result)
}

#' Helper function computes single component of the exact logrank e-value
#'
#' @param obs0 integer, number of observations in the control group.
#' @param obs1 integer, number of observations in the treatment group.
#' @param y0 integer, total number of participants in the control group.
#' @param y1 integer, total number of participants in the treatment group.
#' @param y1 integer, total number of participants in the treatment group.
#' @param thetaS numeric > 0 represents the savi test defining (GROW) alternative
#' hypothesis obtained from \code{designSaviLogrank()}.
#' @param theta0 numeric > 0 represents the null hypothesis. Default theta0=1.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns a list containing at least the following components:
#' \describe{
#'   \item{logP0}{Log likelihood of Fisher's hypergeometric at the null}
#'   \item{logEValueLess}{Log likelihood of Fisher's hypergeometric at the alternative}
#'   \item{logEValueGreater}{Log likelihood of Fisher's hypergeometric at 1/alternative}
#' }
#' @export
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @examples
#' #'
#' y0Vector <- c(5, 4, 3, 3, 2, 1)
#' y1Vector <- c(5, 5, 4, 2, 2, 0)
#' obs0Vector <- c(1, 1, 0, 1, 0, 1)
#' obs1Vector <- c(0, 0, 1, 0, 1, 0)
#'
#' logEValueGreater <- logEValueLess <- vector("numeric", length(y0Vector))
#'
#' for (i in seq_along(y0Vector)) {
#'   tempResult <- logrankSingleEExact(obs0=obs0Vector[i], obs1=obs1Vector[i],
#'                                     y0=y0Vector[i], y1=y1Vector[i],
#'                                     thetaS=0.7, theta0=1)
#'   logEValueLess[i] <- tempResult[["logEValueLess"]]
#'   logEValueGreater[i] <- tempResult[["logEValueGreater"]]
#' }
#'
#' eValueLess <- exp(sum(logEValueLess))
#' eValueLess #1.116161
#' eValueGreater <- exp(sum(logEValueGreater))
#' eValueGreater # 0.7665818
#' eValue <- 1/2*eValueLess + 1/2*eValueGreater
#' eValue # 0.9413714
#'
logrankSingleEExact <- function(obs0, obs1, y0, y1, thetaS, theta0=1, ...) {
  logP0 <- log(BiasedUrn::dFNCHypergeo(x=obs1, m1=y1, m2=y0, n=obs0+obs1, odds=theta0))
  logPLess <- log(BiasedUrn::dFNCHypergeo(x=obs1, m1=y1, m2=y0, n=obs0+obs1, odds=thetaS))
  logEValueLess <- logPLess-logP0
  logPGreater <- log(BiasedUrn::dFNCHypergeo(x=obs1, m1=y1, m2=y0, n=obs0+obs1, odds=1/thetaS))
  logEValueGreater <- logPGreater-logP0

  result <- list("logP0"=logP0, "logEValueLess"=logEValueLess, "logEValueGreater"=logEValueGreater)
  return(result)
}

#' Computes the sufficient statistics needed to compute 'logrankSingleZ'
#'
#' @param survDataFrame a 'Surv' object converted to a matrix, then to a data.frame
#' @param y0Index vector of integers corresponding to the control group
#' @param y1Index vector of integers corresponding to the treatment group
#' @param timeNow numeric, current time
#' @param timeBefore numeric, previous time
#' @param survType character, either "right" or "counting" (left truncated, right censored)
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns a list containing at least the following components:
#' \describe{
#'   \item{obs0}{number of observations in the control group.}
#'   \item{obs1}{number of observations in the treatment group.}
#'   \item{y0}{total number of participants in the control group.}
#'   \item{y1}{total number of participants in the treatment group.}#'
#' }
#' @export
#'
#' @examples
#'
#' data <- generateSurvData(nP = 5,
#'                          nT = 5,
#'                          lambdaP = 0.03943723,
#'                          lambdaT = 0.5*0.03943723,
#'                          endTime = 40,
#'                          seed = 2006)
#'
#' survObj <- survival::Surv(data$time, data$status)
#'
#' survDataFrame <- as.data.frame(as.matrix(survObj))
#' y0Index <- which(data$group=="P")
#' y1Index <- which(data$group=="T")
#'
#' timeNow <- 4
#' timeBefore <- 0
#'
#' computeStatsForLogrank(survDataFrame, y0Index, y1Index, timeNow, timeBefore)
#'
#' timeNow <- 13
#' timeBefore <- 4
#'
#' computeStatsForLogrank(survDataFrame, y0Index, y1Index, timeNow, timeBefore)
computeStatsForLogrank <- function(survDataFrame, y0Index, y1Index, timeNow, timeBefore,
                                   survType="right", ...) {
  timeLabel <- switch(survType,
                      "counting"="stop",
                      "right"="time")

  eventIndex <- which(survDataFrame[[timeLabel]]==timeNow &
                        survDataFrame[["status"]]==1)

  obs0 <- length(intersect(eventIndex, y0Index))
  obs1 <- length(intersect(eventIndex, y1Index))

  currentIndex <- which(survDataFrame[[timeLabel]] >= timeNow &
                          survDataFrame[[timeLabel]] > timeBefore)

  y0 <- length(intersect(currentIndex, y0Index))
  y1 <- length(intersect(currentIndex, y1Index))

  result <- list("obs0"=obs0, "obs1"=obs1, "y0"=y0, "y1"=y1)
  return(result)
}


#' Helper function to computes the logrank statistic for 'Surv' objects of type
#' "right" and "counting" with the hypergeometric variance.
#'
#' This function was created to complement \code{\link[survival]{survdiff}} from the
#' 'survival' package, which is restricted to 'Surv' objects of type "right". Most likely
#' \code{\link[survival]{survdiff}} is much faster
#'
#' @param afterTime numeric, if given only the event times after afterTime
#' are processed, as for a continued analysis. Default \code{NULL}: all.
#' @param survObj a Surv object that is either of type
#' @param group a grouping factor with 2 levels
#' @param computeZ logical. If \code{TRUE} computes the logrank z-statistic.
#' Default is \code{TRUE}.
#' @param computeExactE logical. If \code{TRUE} computes one-sided exact logrank e-value.
#' Default is \code{FALSE}.
#' @param theta0 numeric > 0 used only for the e-value, i.e., if computeExactE is \code{TRUE}.
#' Default is 1.
#' @param thetaS numeric > 0 used only for the e-value, i.e., if computeExactE is \code{TRUE}.
#' Default is NULL.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns a list containing at least the following components:
#' \describe{
#'   \item{nEvents}{the number of events.}
#'   \item{z}{the observed logrank statistic.}
#'   \item{oMinEVector}{vector of observed minus expected.}
#'   \item{varVector}{vector of hypergeometric variances.}
#'   \item{stopTimeVector}{vector at which the events occurred.}
#' }
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'   `r addCite(schoenfeld1981asymptotic)`
#'
#' @export
#'
#' @examples
#' data <- generateSurvData(nP = 5,
#'                          nT = 5,
#'                          lambdaP = 0.03943723,
#'                          lambdaT = 0.5*0.03943723,
#'                          endTime = 40,
#'                          seed = 2006)
#'
#' survObj <- survival::Surv(data$time, data$status)
#'
#' survObj <- survival::Surv(data$time, data$status)
#'
#' result <- computeLogrankZ(survObj, data$group)
#' result$z
#' sqrt(survival::survdiff(survObj~data$group)$chisq)
computeLogrankZ <- function(survObj, group, computeZ=TRUE, computeExactE=FALSE,
                            theta0=1, thetaS=NULL, afterTime=NULL, ...) {
  result <- list()

  # Check exact requirements -----
  #
  if (computeExactE)
    if (is.null(thetaS))
      saviStop("Can't compute exact E-value without a designed alternative.",
           "Please check designSaviLogrank.")

  # Get group label info -----
  #
  groupElements <- unique(group)

  if (length(groupElements) > 2)
    saviStop("Logrank with more than 2 groups not yet implemented")

  if (length(groupElements) < 2)
    saviStop("Only data of one of the groups")

  groupElementsOrdered <- groupElements[order(groupElements)]

  groupLabel0 <- groupElementsOrdered[1]
  groupLabel1 <- groupElementsOrdered[2]

  survType <- attr(survObj, "type")

  timeLabel <- switch(survType,
                      "right"="time",
                      "counting"="stop")

  survDataFrame <- as.data.frame(as.matrix(survObj))
  survDataFrame[["group"]] <- group

  stopTimeIndeces <- which(survDataFrame[["status"]]==1)

  nEvents <- length(stopTimeIndeces)

  stopTimeVector <- unique(survDataFrame[[timeLabel]][stopTimeIndeces])
  stopTimeVector <- stopTimeVector[order(stopTimeVector)]

  # Note: For a continued analysis only the event times after afterTime
  if (!is.null(afterTime)) {
    stopTimeVector <- stopTimeVector[stopTimeVector > afterTime]
    nEvents <- sum(survDataFrame[[timeLabel]][stopTimeIndeces] > afterTime)
  }

  lengthStopTime <- length(stopTimeVector)

  # Init: Resultvectors ----
  #
  varVector <- oMinEVector <- logEValueGreater <- logEValueLess <- logP0 <- NULL

  if (lengthStopTime > 0) {
    y0Vector <- y1Vector <- obs0Vector <- obs1Vector <- rep(NA, length = lengthStopTime)

    if (computeZ)
      varVector <- oMinEVector <- rep(NA, length = lengthStopTime)

    if (computeExactE)
      logEValueGreater <- logEValueLess <- logP0 <- rep(NA, length = lengthStopTime)

    timeBeforeVector <- c(if (is.null(afterTime)) 0 else afterTime,
                          utils::head(stopTimeVector, -1L))
  } else {
    warning("No events")
    result <- list(n=0, z=0, oMinEVector=NULL, varVector=NULL, stopTimeVector=NULL,
                   y0Vector=NULL, y1Vector=NULL, obs0Vector=NULL, obs1Vector=NULL)
    return(result)
  }

  # Loop data -----
  #
  if (survType=="counting") {
    for (i in seq_along(stopTimeVector)) {
      timeNow <- stopTimeVector[i]
      timeBefore <- timeBeforeVector[i]

      subSurvDataFrame <- survDataFrame[survDataFrame[["start"]] < timeNow, ]

      y0Index <- which(subSurvDataFrame[["group"]]==groupLabel0)
      y1Index <- which(subSurvDataFrame[["group"]]==groupLabel1)

      tempStats <- computeStatsForLogrank("survDataFrame"=subSurvDataFrame,
                                          "y0Index"=y0Index,
                                          "y1Index"=y1Index,
                                          "timeNow"=timeNow,
                                          "timeBefore"=timeBefore,
                                          "survType"="counting")

      y0Vector[i] <- tempStats[["y0"]]
      y1Vector[i] <- tempStats[["y1"]]
      obs0Vector[i] <- tempStats[["obs0"]]
      obs1Vector[i] <- tempStats[["obs1"]]

      if (computeZ) {
        tempResult <- do.call(logrankSingleZ, tempStats)
        oMinEVector[i] <- tempResult[["oMinE"]]
        varVector[i] <- tempResult[["v"]]
      }

      if (computeExactE) {
        tempResult <- logrankSingleEExact(obs0=tempStats[["obs0"]], obs1=tempStats[["obs1"]],
                                          y0=tempStats[["y0"]], y1=tempStats[["y1"]],
                                          theta0=theta0, thetaS=thetaS)
        logP0[i] <- tempResult[["logP0"]]
        logEValueLess[i] <- tempResult[["logEValueLess"]]
        logEValueGreater[i] <- tempResult[["logEValueGreater"]]
      }
    }
  } else if (survType=="right") {
    y0Index <- which(survDataFrame[["group"]]==groupLabel0)
    y1Index <- which(survDataFrame[["group"]]==groupLabel1)

    for (i in seq_along(stopTimeVector)) {
      timeNow <- stopTimeVector[i]
      timeBefore <- timeBeforeVector[i]

      tempStats <- computeStatsForLogrank("survDataFrame"=survDataFrame,
                                          "y0Index"=y0Index,
                                          "y1Index"=y1Index,
                                          "timeNow"=timeNow,
                                          "timeBefore"=timeBefore,
                                          "survType"="right")
      y0Vector[i] <- tempStats[["y0"]]
      y1Vector[i] <- tempStats[["y1"]]
      obs0Vector[i] <- tempStats[["obs0"]]
      obs1Vector[i] <- tempStats[["obs1"]]

      if (computeZ) {
        tempResult <- do.call(logrankSingleZ, tempStats)
        oMinEVector[i] <- tempResult[["oMinE"]]
        varVector[i] <- tempResult[["v"]]
      }

      if (computeExactE) {
        tempResult <- logrankSingleEExact(obs0=tempStats[["obs0"]], obs1=tempStats[["obs1"]],
                                          y0=tempStats[["y0"]], y1=tempStats[["y1"]],
                                          theta0=theta0, thetaS=thetaS)
        logP0[i] <- tempResult[["logP0"]]
        logEValueLess[i] <- tempResult[["logEValueLess"]]
        logEValueGreater[i] <- tempResult[["logEValueGreater"]]
      }
    }
  } else {
    saviStop("Currently, only Surv type of 'right', and 'counting' (left truncated and right censored) supported")
  }

  # Return results -----
  #
  result <- list("nEvents"=nEvents, "stopTimeVector"=stopTimeVector,
                 "y0Vector"=y0Vector, "y1Vector"=y1Vector,
                 "obs0Vector"=obs0Vector, "obs1Vector"=obs1Vector,
                 "z"=NULL, "sumOMinE"=NULL, "sumVarOMinE"=NULL,
                 "oMinEVector"=oMinEVector, "varVector"=varVector,
                 "logP0"=logP0, "logEValueLess"=logEValueLess,
                 "logEValueGreater"=logEValueGreater)

  if (computeZ) {
    sumOMinE <- sum(oMinEVector)
    sumVarOMinE <- sum(varVector)

    result[["sumOMinE"]] <- sumOMinE
    result[["sumVarOMinE"]] <- sumVarOMinE
    result[["z"]] <- sumOMinE/sqrt(sumVarOMinE)
  }

  return(result)
}







#' Helper function: Combines the logrank statistics of an earlier analysis
#' with those of the later event times
#'
#' The logrank statistic and the exact e-value are sums over the event
#' times. Hence, a continued analysis adds the terms of the new event times
#' to those of the earlier analysis.
#'
#' @param previousStats,newStats lists as returned by
#' \code{computeLogrankZ}, of which newStats is computed with afterTime equal
#' to the last event time of previousStats.
#'
#' @returns a list of the same form for all event times.
#' @keywords internal
#'
#' @examples
#' dat <- generateSurvData(nP=30, nT=30, lambdaP=0.03, lambdaT=0.015, seed=1)
#' survTime <- survival::Surv(dat$time, dat$status)
#' all <- safestats:::computeLogrankZ(survTime, dat$group)
#' cutTime <- all$stopTimeVector[10]
#' isBefore <- dat$time <= cutTime
#' early <- safestats:::computeLogrankZ(
#'   survival::Surv(pmin(dat$time, cutTime), ifelse(isBefore, dat$status, 1)),
#'   dat$group)
#' late <- safestats:::computeLogrankZ(survTime, dat$group, afterTime=cutTime)
#' safestats:::mergeLogrankSumStats(early, late)$z
#' all$z
mergeLogrankSumStats <- function(previousStats, newStats) {
  result <- newStats

  for (item in c("stopTimeVector", "y0Vector", "y1Vector", "obs0Vector",
                 "obs1Vector", "oMinEVector", "varVector", "logP0",
                 "logEValueLess", "logEValueGreater")) {
    if (!is.null(newStats[[item]]) || !is.null(previousStats[[item]]))
      result[[item]] <- c(previousStats[[item]], newStats[[item]])
  }

  result[["nEvents"]] <- previousStats[["nEvents"]]+newStats[["nEvents"]]

  if (!is.null(result[["oMinEVector"]])) {
    result[["sumOMinE"]] <- sum(result[["oMinEVector"]])
    result[["sumVarOMinE"]] <- sum(result[["varVector"]])
    result[["z"]] <- result[["sumOMinE"]]/sqrt(result[["sumVarOMinE"]])
  }

  return(result)
}

#' Helper function: Updates a logrank test with the data as they are now
#'
#' The part of \code{\link{update.saviTest}} for
#' \code{\link{saviLogrankTest}}.
#'
#' @param object a 'saviTest' object of the logrank test.
#' @param data a data frame with the data as they are now, for an object
#' that was made with a formula.
#' @param survTime,group the survival times and the groups as they are now,
#' for an object that was made without a formula.
#'
#' @returns the updated 'saviTest' object.
#' @keywords internal
#'
#' @examples
#' dat <- generateSurvData(nP=30, nT=30, lambdaP=0.03, lambdaT=0.015, seed=1)
#' designObj <- designSaviLogrank(hrMin=0.5, exact=FALSE)
#'
#' # The data at time 20: later events are not yet seen (status 1 is censored)
#' early <- transform(dat, status=ifelse(time <= 20, status, 1),
#'                    time=pmin(time, 20))
#' res <- saviLogrankTest(survival::Surv(time, status) ~ group, data=early,
#'                        designObj=designObj)
#' res <- safestats:::updateSaviLogrank(res, data=dat)
#' res$eValue
updateSaviLogrank <- function(object, data=NULL, survTime=NULL, group=NULL) {
  settings <- object[["analysisSettings"]]

  if (is.null(settings))
    saviStop("The object has no state. Please run saviLogrankTest() again ",
             "with this version of the package, after which update() can be used.")

  someArgs <- list("designObj"=object[["designObj"]],
                   "ciValue"=settings[["ciValue"]], "exact"=settings[["exact"]],
                   "computeZ"=settings[["computeZ"]],
                   "sequential"=settings[["sequential"]], "previous"=object)

  if (!is.null(settings[["formula"]])) {
    if (is.null(data))
      saviStop("The data as they are now are given as a data frame: ",
               "update(object, data=currentData).")

    result <- do.call(saviLogrankTest, c(
      list("formula"=settings[["formula"]], "data"=data), someArgs))
  } else {
    if (is.null(survTime) || is.null(group))
      saviStop("The data as they are now are given as update(object, ",
               "x=survTime, y=group).")

    result <- do.call(saviLogrankTest, c(
      list("survTime"=survTime, "group"=group), someArgs))
  }

  result[["dataName"]] <- object[["dataName"]]
  result[["call"]] <- object[["call"]]
  return(result)
}

# Sampling functions for design ----

#' Generate Survival Data which Can Be Analysed With the `survival` Package
#'
#'
#' @param nP integer > 0 representing the number of of patients in the placebo group.
#' @param nT integer > 0 representing the number of of patients in the treatment group.
#' @param alpha numeric > 0, representing the shape parameter of the Weibull distribution.
#' If alpha=1, then data are generated from the exponential, i.e., constant hazard. For alpha > 1
#' the hazard increases, if alpha < 1, the hazard decreases.
#' @param lambdaP The (relative) hazard of the placebo group.
#' @param lambdaT The (relative) hazard of the treatment group.
#' @param seed A seed number.
#' @param nDigits numeric, the number of digits to round of the random time to
#' @param startTime numeric, adds this to the random times. Default 1, so the startTime is not 0, which
#' is the start time of \code{\link[stats]{rweibull}}.
#' @param endTime The endtime of the experiment.
#' @param orderTime logical, if \code{TRUE} then put the data set in increasing order
#' @param competeRatio The ratio of the data that is due to competing risk.
#'
#' @return A data set with time, status and group.
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
#'
#' @examples
#' generateSurvData(800, 800, alpha=1, lambdaP=0.008, lambdaT=0.008/2)
generateSurvData <- function(nP, nT, alpha=1, lambdaP, lambdaT, seed=NULL, nDigits=0,
                             startTime=1, endTime=180, orderTime=TRUE, competeRatio=0) {
  preserveSeedOnExit(seed)

  checkSaviInput(competeRatio >=0, competeRatio < 1, is.numeric(startTime), is.numeric(endTime))

  # Note: set.seed(NULL) would re-initialise the random number generator,
  # and thereby undo a set.seed() by the user
  if (!is.null(seed))
    set.seed(seed)
  data <- list()

  if (competeRatio==0) {
    data[["time"]] <- round(c(stats::rweibull("n" = nP, "shape" = alpha,
                                              "scale" = lambdaP^(-1/alpha)),
                              stats::rweibull("n" = nT, "shape" = alpha,
                                              "scale" = lambdaT^(-1/alpha))) + startTime,
                            "digits" = nDigits)
    data[["status"]] <- 2  # 2 is death
    data[["group"]] <- c(rep("P", times = nP), rep("T", times = nT))
    data <- as.data.frame(data)
    data[["status"]][data[["time"]] > endTime] <- 1  # 1 is censored
    data[["time"]][data[["time"]] > endTime] <- endTime
  } else {
    moreNP <- ceil((1+competeRatio)*nP)
    moreNT <- ceil((1+competeRatio)*nT)

    data[["time"]] <- round(c(stats::rweibull("n" = moreNP, "shape" = alpha,
                                              "scale" = lambdaP^(-1/alpha)),
                              stats::rweibull("n" = moreNT, "shape" = alpha,
                                              "scale" = lambdaT^(-1/alpha))) + startTime,
                            "digits" = nDigits)

    data[["status"]] <- 2  # 2 is death
    data[["group"]] <- c(rep("P", times = moreNP), rep("T", times = moreNT))
    data <- as.data.frame(data)
    data[["status"]][data[["time"]] > endTime] <- 0  # 0 is censored
    data[["time"]][data[["time"]] > endTime] <- endTime

    indexOfDeaths <- which(data[["status"]]==2)
    totalNDeaths <- length(indexOfDeaths)
    nCompete <- floor(competeRatio*totalNDeaths)

    if (nCompete < 1)
      nCompete <- 1

    indexOfCompete <- sample(indexOfDeaths, nCompete)

    data[["status"]][indexOfCompete] <- 1
    data[["status"]] <- factor(data[["status"]], 0:2, c("censored", "competing", "death"))
  }

  if (orderTime)
    data <- data[order(data[["time"]]), ]

  return(data)
}


#' Simulate stopping times for the exact savi logrank test
#'
#' @inheritParams designSaviLogrank
#'
#' @param hrTrue numeric that defines the data generating hazard ratio with which data are sampled.
#' @param seed integer, seed number. Default \code{NULL} does not set a seed.
#' @param wantSimData logical. If \code{TRUE}, and nMax is finite, then output the simulated data. Each simulated
#' trial is then continued until nMax.
#' @param nMax An integer. Once nEvents hits nMax the experiment terminates, if it didn't stop due to threshold
#' crossing crossing already. Default set to Inf.
#'
#' @author Muriel Felipe Perez-Ortiz and Alexander Ly
#'
#'
#' @return a list, as that of \code{\link{sampleStoppingTimesSaviT}()}, with amongst other items stoppingTimes,
#' breakVector, eValuesStopped, and, if nMax is finite and they are asked for, samplePaths, eValuesAtNMax and
#' simData. Entries of breakVector are 0, 1. A 0 represents stopping due to 1/alpha threshold crossing, and a 1
#' that the threshold was not crossed, either because nMax was reached, or because one of the groups ran out
#' of participants. In the latter two cases the stopping time is nMax (Inf if nMax is infinite). The columns of
#' samplePaths are the number of events, and after threshold crossing a path is kept constant. simData is a list
#' with matrices obs1 and obsTotal, the number of events in the treatment group and in total at each event time
#' of each simulated trial.
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
#'
#' @examples
#' sampleLogrankStoppingTimes(0.7, nSim=10, nMax=30)
sampleLogrankStoppingTimes <- function(
    hrTrue, alpha=0.05, alternative = c("twoSided", "less", "greater"),
    m0=5e4L, m1=5e4L, nSim=1e3L, groupSizePerTimeFunction = returnOne,
    seed=NULL, power=NULL, beta=NULL,
    relevanceTest=FALSE, relevanceSize=NULL,
    wantEValuesAtNMax=FALSE,
    wantSamplePaths=TRUE, wantSimData=FALSE,
    parameter=NULL, nMax=Inf, pb=TRUE, hrMin=NULL, ...) {
  preserveSeedOnExit(seed)


  checkSaviInput(is.null(parameter) || parameter > 0, alpha > 0, alpha <= 1,
            hrTrue > 0)

  if (isTRUE(relevanceTest))
    warning("The relevance test is not yet implemented for the logrank test.")

  # TODO(Alexander): Remove in v0.9.3
  #
  if (length(alternative)==1 && alternative=="two.sided") {
    warning('The option alternative="two.sided" is deprecated;',
            'Please use alternative="twoSided" instead')
    alternative <- "twoSided"
  }

  alternative <- match.arg(alternative)

  if (is.null(wantEValuesAtNMax))
    wantEValuesAtNMax <- FALSE

  # Note: Sample paths and simulated data can only be stored if there is a
  # maximum number of events
  #
  finiteNMax <- is.finite(nMax)

  if (!finiteNMax) {
    wantSamplePaths <- FALSE
    wantSimData <- FALSE
    wantEValuesAtNMax <- FALSE
  } else {
    nMax <- as.integer(ceil(nMax))
  }

  result <- constructSampleStoppingTimesList(
    "nSim"=nSim, "nMax"=if (finiteNMax) nMax else 1L,
    "wantEValuesAtNMax"=wantEValuesAtNMax,
    "wantSamplePaths"=wantSamplePaths)

  # Note: The parameter of the exact test is at most one, the direction is
  # set by the alternative
  #
  parameter <- matchEParameterWith(
    "parameter"=parameter, "analysisType"="logRank",
    "esMin"=if (is.null(hrMin)) hrTrue else hrMin,
    "alternative"=alternative
  )

  if (parameter > 1)
    parameter <- 1/parameter

  parameter <- unname(parameter)

  stoppingTimes <- numeric(nSim)
  breakVector <- integer(nSim)
  eValuesStopped <- numeric(nSim)
  eValuesAtNMax <- if (wantEValuesAtNMax) numeric(nSim) else NULL
  samplePaths <- result[["samplePaths"]]

  # Note: The simulated data consist of the number of events in the treatment
  # group (obs1) and the total number of events (obsTotal) at each event time
  #
  simData <- NULL

  if (wantSimData)
    simData <- list("obs1"=matrix(NA_integer_, nrow=nSim, ncol=nMax),
                    "obsTotal"=matrix(NA_integer_, nrow=nSim, ncol=nMax),
                    "m0"=m0, "m1"=m1)

  # Note: After the threshold is crossed the simulation of a trial only
  # continues if the full path is needed
  #
  needFullPath <- wantEValuesAtNMax || wantSimData

  if (!is.null(seed))
    set.seed(seed)

  pbSavi <- createSaviProgressBar(pb, title="Savi test threshold crossing")

  ## Cycle through simulations
  #
  for (sim in seq_len(nSim)) {
    ## Reset number of individuals in each group
    y0 <- m0
    y1 <- m1

    nEvents <- 0L
    step <- 0L

    logEValueGreater <- 0
    logEValueLess <- 0
    evidenceNow <- 1

    stopped <- FALSE

    ## Make events happen in each simulation
    repeat {
      ## cannot sample more subjects than there are
      groupSize <- min(groupSizePerTimeFunction(), y1 + y0)

      if (finiteNMax)
        groupSize <- min(groupSize, nMax - nEvents)

      if (groupSize == 1) {
        # Note: With one event the noncentral hypergeometric is a Bernoulli
        pTrue <- hrTrue*y1/(hrTrue*y1 + y0)
        obs1 <- as.integer(stats::runif(1) < pTrue)
      } else {
        obs1 <- rLogrank(n=1, y0=y0, y1=y1, obsTotal=groupSize,
                         theta=hrTrue)
      }

      obs0 <- groupSize - obs1

      ## If we run out of subjects, we never stopped
      if (y1 - obs1 <= 0 || y0 - obs0 <= 0) {
        if (!stopped) {
          stoppingTimes[sim] <- if (finiteNMax) nMax else Inf
          eValuesStopped[sim] <- evidenceNow
          breakVector[sim] <- 1L
        }

        if (wantSamplePaths && !stopped && nEvents < nMax)
          samplePaths[sim, (nEvents+1L):nMax] <- evidenceNow

        if (wantEValuesAtNMax)
          eValuesAtNMax[sim] <- evidenceNow

        break()
      }

      if (groupSize == 1) {
        pNull <- y1/(y1 + y0)
        pLess <- parameter*y1/(parameter*y1 + y0)
        pGreater <- y1/(y1 + parameter*y0)

        if (obs1 == 1L) {
          logEValueLess <- logEValueLess + log(pLess) - log(pNull)
          logEValueGreater <- logEValueGreater + log(pGreater) - log(pNull)
        } else {
          logEValueLess <- logEValueLess + log1p(-pLess) - log1p(-pNull)
          logEValueGreater <- logEValueGreater + log1p(-pGreater) - log1p(-pNull)
        }
      } else {
        tempResults <- logrankSingleEExact(obs0, obs1, y0, y1, parameter)

        logEValueGreater <- logEValueGreater + tempResults[["logEValueGreater"]]
        logEValueLess <- logEValueLess + tempResults[["logEValueLess"]]
      }

      y0 <- y0 - obs0
      y1 <- y1 - obs1

      nEventsBefore <- nEvents
      nEvents <- nEvents + groupSize
      step <- step + 1L

      if (wantSimData) {
        simData[["obs1"]][sim, step] <- obs1
        simData[["obsTotal"]][sim, step] <- groupSize
      }

      evidenceNow <- switch(alternative,
                            "less" = exp(logEValueLess),
                            "greater" = exp(logEValueGreater),
                            "twoSided" = 1/2*exp(logEValueGreater) +
                              1/2*exp(logEValueLess))

      if (!stopped) {
        # Note: The columns of the sample paths are the number of events
        if (wantSamplePaths)
          samplePaths[sim, (nEventsBefore+1L):nEvents] <- evidenceNow

        # Note(Alexander): If exceeds 1/alpha threshold then reject normally
        #
        if (evidenceNow >= 1/alpha) {
          eValuesStopped[sim] <- evidenceNow
          stoppingTimes[sim] <- nEvents
          stopped <- TRUE

          if (wantSamplePaths && nEvents < nMax)
            samplePaths[sim, nEvents:nMax] <- evidenceNow

          if (!needFullPath)
            break()
        }
      }

      # Note(Alexander): If passed maximum number of events stop.
      #
      if (nEvents >= nMax) {
        if (!stopped) {
          eValuesStopped[sim] <- evidenceNow
          stoppingTimes[sim] <- nEvents
          breakVector[sim] <- 1L
        }

        if (wantEValuesAtNMax)
          eValuesAtNMax[sim] <- evidenceNow

        break()
      }
    }

    pbSavi[["update"]](sim/nSim)
  }

  pbSavi[["close"]]()

  result[["stoppingTimes"]] <- stoppingTimes
  breakIndex <- which(breakVector == 1L)
  result[["breakVector"]] <- Matrix::sparseVector(
    "x"=rep(1, length(breakIndex)), "i"=breakIndex, "length"=nSim)
  result[["eValuesStopped"]] <- eValuesStopped
  result[["eValuesAtNMax"]] <- eValuesAtNMax
  result[["parameter"]] <- parameter
  result[["ratio"]] <- m1/m0

  if (finiteNMax)
    result[["n1Vector"]] <- seq_len(nMax)

  if (wantSamplePaths) {
    samplePaths[is.na(samplePaths)] <- 0
    result[["samplePaths"]] <- Matrix::Matrix(samplePaths, sparse=TRUE)
  }

  result[["simData"]] <- simData

  return(result)
}


#' Helper function: Computes the type II error under optional stopping based on the minimal clinically relevant hazard
#' ratio and the maximum number of nEvents.
#'
#' @inheritParams designSaviLogrank
#' @inheritParams sampleLogrankStoppingTimes
#'
#' @return a list which contains at least beta and an adapted bootObject of class  \code{\link[boot]{boot}}.
#' @author Muriel Felipe Perez-Ortiz and Alexander Ly
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
#'
#' @examples
#' computeLogrankBetaFrom(hrMin=0.7, 300, nSim=10)
computeLogrankBetaFrom <- function(
    hrMin, nEvents,
    alpha=0.05, alternative=c("twoSided", "greater", "less"),
    m0=50000L, m1=50000L,
    testType=c("oneSample", "paired", "twoSample"),
    ratio=1, parameter=NULL,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow"),
    wantSamplePaths=TRUE,
    groupSizePerTimeFunction=returnOne,
    pb=TRUE, seed=NULL, nSim=1e3L, nBoot=nSim,
    relevanceTest=FALSE, hrTrue=NULL, wantSimData=FALSE, ...) {
  preserveSeedOnExit(seed)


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

  if (is.null(hrTrue))
    hrTrue <- hrMin

  samplingResult <- sampleLogrankStoppingTimes(
    "hrTrue"=hrTrue, "hrMin"=hrMin, "alternative"=alternative, "alpha"=alpha,
    "m0"=m0, "m1"=m1, "nSim"=nSim,
    "groupSizePerTimeFunction"=groupSizePerTimeFunction,
    "nMax"=nEvents, "parameter"=parameter,
    "wantEValuesAtNMax"=TRUE, "wantSamplePaths"=wantSamplePaths,
    "wantSimData"=wantSimData, "pb"=pb, "seed"=seed)

  result <- computePowerBootstrapper(
    "samplingResult"=samplingResult,
    "parameter"=samplingResult[["parameter"]],
    "nPlan"=nEvents, "nBoot"=nBoot)

  # Note: Power is reported as for the other savi designs, beta is kept for
  # backwards compatibility
  #
  times <- samplingResult[["stoppingTimes"]]
  times[Matrix::which(samplingResult[["breakVector"]]!=0)] <- Inf

  bootObjBeta <- computeBootObj("values"=times, "objType"="beta",
                                "nPlan"=nEvents, "nBoot"=nBoot)

  result[["beta"]] <- bootObjBeta[["t0"]]
  result[["bootObjBeta"]] <- bootObjBeta

  return(result)
}


#' Helper function: Computes the planned sample size based on the minimal clinical relevant hazard ratio,
#' alpha and beta under optional stopping.
#'
#'
#' @inheritParams designSaviLogrank
#' @inheritParams sampleLogrankStoppingTimes
#' @param digits number of significant digits to be used.
#' @param nMax integer, the number of events at which a simulated trial is stopped if the threshold is not crossed.
#' Default \code{NULL} takes the number of events needed if the data can only be analysed once, based on the
#' Gaussian approximation (twice that number plus ten for hazard ratios below 0.3 or above 3.33, for which the
#' approximation is poor).
#'
#' @return a list which contains at least nEvents (also as n1Plan), the mean number of events n1Mean, and adapted
#' bootObjects of class \code{\link[boot]{boot}}, as \code{\link{computeNPlanSaviT}()}.
#' @author Muriel Felipe Perez-Ortiz and Alexander Ly
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @export
#'
#' @examples
#' computeLogrankNEvents(0.7, 0.2, nSim=10)
computeLogrankNEvents <- function(hrMin, beta=NULL, m0=50000, m1=50000, alpha=0.05,
                                  alternative = c("twoSided", "greater","less"),
                                  nSim=1e3L, nBoot=nSim, groupSizePerTimeFunction = returnOne,
                                  nMax=NULL, parameter=NULL, digits = getOption("digits"), pb=TRUE,
                                  power=NULL, hrTrue=NULL, seed=NULL,
                                  wantSamplePaths=TRUE, wantSimData=FALSE, ...) {
  preserveSeedOnExit(seed)


  # TODO(Alexander): Remove in v0.9.3
  #
  if (length(alternative)==1 && alternative=="two.sided") {
    warning('The option alternative="two.sided" is deprecated;',
            'Please use alternative="twoSided" instead')
    alternative <- "twoSided"
  }

  alternative <- match.arg(alternative)

  power <- matchPowerWith("power"=power, "beta"=beta)

  if (is.null(power) || power <= 0 || power >= 1)
    saviStop("Please provide a targeted power (or beta) in (0, 1)")

  if (is.null(hrTrue))
    hrTrue <- hrMin

  batchApprox <- FALSE

  # Note: As for the other savi designs the simulations run until the number
  # of events needed if the data can only be analysed once. This number is
  # computed with the Gaussian approximation of Schoenfeld (1981). For hazard
  # ratios far from one the approximation is poor, and the simulations run
  # longer.
  #
  if (is.null(nMax) || is.infinite(nMax)) {
    ratio <- m1/m0

    logHazardRatio <- if (alternative=="twoSided") abs(log(hrTrue)) else log(hrTrue)
    meanDiffTrue <- logHazardRatio*sqrt(ratio)/(1+ratio)

    tempResult <- computeNPlanBatchSaviZ(
      "meanDiffTrue"=meanDiffTrue, "power"=power, "alpha"=alpha,
      "alternative"=alternative, "testType"="oneSample")

    nBatch <- unname(tempResult[["nPlan"]][1])

    if (hrTrue >= 0.3 && hrTrue <= 1/0.3)
      batchApprox <- TRUE
    else
      nBatch <- 2*nBatch + 10
  } else {
    nBatch <- nMax
  }

  samplingResult <- sampleLogrankStoppingTimes(
    "hrTrue"=hrTrue, "hrMin"=hrMin, "alternative"=alternative, "alpha"=alpha,
    "m0"=m0, "m1"=m1, "nSim"=nSim,
    "groupSizePerTimeFunction"=groupSizePerTimeFunction,
    "nMax"=nBatch, "parameter"=parameter,
    "wantSamplePaths"=wantSamplePaths, "wantSimData"=wantSimData,
    "pb"=pb, "seed"=seed)

  result <- computeNPlanBootstrapper(
    "samplingResult"=samplingResult,
    "parameter"=samplingResult[["parameter"]],
    "power"=power, "nPlanBatch"=nBatch, "nBoot"=nBoot)

  # Note: Names specific to the logrank test, kept for backwards compatibility
  #
  result[["nEvents"]] <- result[["n1Plan"]]
  result[["bootObjNEvents"]] <- result[["bootObjN1Plan"]]
  result[["nEventsBatch"]] <- nBatch
  result[["batchApprox"]] <- batchApprox

  return(result)
}

# Auxilary functions ----

#' Randomly samples from a logrank distribution
#'
#' Draws a number of occurrences in group 1 (treatment) out of
#' obsTotal number of occurrences.
#'
#' @param n integer, number of observations to be sampled.
#' @param y0 Size of the risk set of group 0 (Placebo).
#' @param y1 Size of the risk set of group 1 (Treatment).
#' @param obsTotal Total number of observations.
#' @param theta Odds of group 1 over group 0 (treatment over placebo).
#'
#' @return integer representing the number of occurrences in group 1 out of
#' obsTotal number of occurrences.
#'
#' @export
#'
#' @author Muriel Felipe Perez-Ortiz and Alexander Ly
#'
#' @references
#'   `r addCite(grunwald2024safe)`
#'   `r addCite(schure2024safe)`
#'
#' @examples
#' rLogrank(y0=360, y1=89, obsTotal=12, theta=3.14)
#'
rLogrank <- function(n=1, y0, y1, obsTotal, theta) {
  BiasedUrn::rFNCHypergeo(nran = n, # number of rv's to generate
                          m1   = y1,# number of balls in 1st group (treatment)
                          m2   = y0,# number of balls in 2nd group (placebo)
                          n    = obsTotal, # number balls sampled
                          odds = theta) # odds of 1st over 2nd group (treatment over placebo)
}


#' Auxiliary function for sampling of the logrank simulations to return the integer 1 event per time.
#'
#' @return 1
#' @export
#'
#' @examples
#' returnOne()
returnOne <- function() {
  1L
}
