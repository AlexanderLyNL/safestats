# State of a savi test and its update with new data -----
#
# The state holds what is needed to continue an analysis when new data come
# in: per group the cross-product matrix of (1, variables - centre). For the
# z-test the only variable is the outcome, thus, per group the matrix
#
#   n              sum(x - c)
#   sum(x - c)     sum((x - c)^2)
#
# The same form covers the t-test (which also uses the sum of squares), the
# correlation (variables x and y), and the anova and ancova (covariates and
# outcome), see inst/spec/saviStateSpec.md.

#' Constructs the state of a savi test
#'
#' The state of a savi test holds the sufficient statistics of the data seen
#' so far, so that the analysis can be continued with
#' \code{\link{update.saviTest}} when new data come in, without the earlier
#' data.
#'
#' For each group the state has the cross-product matrix of the rows
#' (1, variables - centre), that is, the number of observations, the sums and
#' the sums of squares and products of the centred variables. The centre is
#' the first observation, which is known from the first observation onwards,
#' and does not influence the test statistic. It only keeps the sums of
#' squares numerically accurate.
#'
#' @param testName character, the name of the test, for instance "Z-Test".
#' @param testType character, one of "oneSample", "paired", "twoSample" and
#' "oneWay".
#' @param variables character vector, the names of the variables. Default
#' "outcome". For an analysis of covariance the covariates followed by the
#' outcome.
#' @param groupNames character vector, the names of the groups. Only needed
#' for the testType "oneWay". Default \code{NULL}: one group, or the two
#' groups "x" and "y".
#'
#' @returns a list of class 'saviState' with the components testName,
#' testType, variables, centre (\code{NULL} as long as there are no data),
#' crossMat (an array with one cross-product matrix per group), nBatches (the
#' number of updates), and crossing (a record of the first analyses at which
#' the thresholds were crossed, see \code{\link{update.saviTest}}).
#' @export
#'
#' @examples
#' state <- constructSaviState("Z-Test", "twoSample")
#' state <- addSaviStateData(state, list(c(1.2, 0.4), c(-0.3)))
#' state$crossMat
#' computeSaviStateSummary(state)
constructSaviState <- function(testName,
                               testType=c("oneSample", "paired", "twoSample", "oneWay"),
                               variables="outcome", groupNames=NULL) {
  testType <- match.arg(testType)

  if (is.null(groupNames)) {
    if (testType=="oneWay")
      saviStop("For a one-way analysis the names of the groups are needed.")

    groupNames <- if (testType=="twoSample") c("x", "y") else "x"
  }

  nGroups <- length(groupNames)
  someNames <- c("one", variables)
  nDim <- length(someNames)

  crossMat <- array(0, dim=c(nDim, nDim, nGroups),
                    dimnames=list(someNames, someNames, groupNames))

  result <- list(
    "version"=1L, "testName"=testName, "testType"=testType,
    "variables"=variables, "centre"=NULL, "crossMat"=crossMat,
    "nBatches"=0L,
    "crossing"=list("nFirstE"=NA_real_, "nFirstRelevance"=NA_real_,
                    "maxLogE"=-Inf, "minLogERelevance"=Inf))

  class(result) <- "saviState"
  return(result)
}

#' Adds data to the state of a savi test
#'
#' @param state a 'saviState' object, see \code{\link{constructSaviState}}.
#' @param groupData a list with per group the new observations: a numeric
#' vector if there is one variable, otherwise a matrix with one column per
#' variable. \code{NULL} or an empty vector for a group without new
#' observations. Missing values are not allowed.
#' @param centre optional numeric vector, the centre to use if the state has
#' none yet. Default \code{NULL}: the first observation of the first group
#' that has data.
#'
#' @returns the 'saviState' object with the data added to its cross-product
#' matrices.
#' @export
#'
#' @examples
#' state <- constructSaviState("Z-Test", "oneSample")
#' state <- addSaviStateData(state, list(c(1.2, 0.4)))
#' state <- addSaviStateData(state, list(c(0.9, 1.5, -0.2)))
#'
#' # The same as all data at once
#' computeSaviStateSummary(state)
#' mean(c(1.2, 0.4, 0.9, 1.5, -0.2))
addSaviStateData <- function(state, groupData, centre=NULL) {
  nVariables <- length(state[["variables"]])
  nGroups <- dim(state[["crossMat"]])[3]

  if (!is.list(groupData))
    groupData <- list(groupData)

  # Note: Empty entries beyond the groups of the state are ignored
  isExtraEmpty <- seq_along(groupData) > nGroups &
    vapply(groupData, function(values) length(values)==0, logical(1))
  groupData <- groupData[!isExtraEmpty]

  if (length(groupData) > nGroups)
    saviStop("The state has ", nGroups, " group(s), but data of ",
             length(groupData), " groups are given.")

  toMatrix <- function(values) {
    if (is.null(values))
      return(matrix(0, nrow=0, ncol=nVariables))

    values <- if (is.matrix(values)) values else
      matrix(as.numeric(values), ncol=nVariables)

    if (ncol(values) != nVariables)
      saviStop("The data should have ", nVariables, " column(s).")

    if (anyNA(values))
      saviStop("Missing values can't be added to the state.")

    return(values)
  }

  groupData <- lapply(groupData, toMatrix)
  nNew <- vapply(groupData, nrow, integer(1))

  if (sum(nNew)==0)
    return(state)

  if (is.null(state[["centre"]])) {
    if (is.null(centre))
      centre <- groupData[[which(nNew > 0)[1]]][1, ]

    state[["centre"]] <- stats::setNames(as.numeric(centre), state[["variables"]])
  }

  for (k in seq_along(groupData)) {
    if (nNew[k]==0)
      next()

    someRows <- cbind(1, sweep(groupData[[k]], 2, state[["centre"]]))
    state[["crossMat"]][, , k] <- state[["crossMat"]][, , k]+crossprod(someRows)
  }

  state[["nBatches"]] <- state[["nBatches"]]+1L
  return(state)
}

#' Moves the centre of the state of a savi test
#'
#' The cross-product matrices are transformed exactly to the new centre. This
#' does not change the test statistic. Moving the centre to the current mean
#' keeps the sums of squares accurate when the data are far from the first
#' observation.
#'
#' @inheritParams addSaviStateData
#' @param centre numeric vector, the new centre. Default \code{NULL}: the
#' mean of all observations so far.
#'
#' @returns the 'saviState' object with the new centre.
#' @export
#'
#' @examples
#' state <- constructSaviState("Z-Test", "oneSample")
#' state <- addSaviStateData(state, list(c(1001.2, 1000.4, 1000.9)))
#' state$centre
#' state <- recentreSaviState(state)
#' state$centre
#' computeSaviStateSummary(state)$mean
recentreSaviState <- function(state, centre=NULL) {
  if (is.null(state[["centre"]]))
    return(state)

  crossMat <- state[["crossMat"]]
  nDim <- dim(crossMat)[1]

  if (is.null(centre)) {
    totalMat <- apply(crossMat, c(1, 2), sum)

    if (anyNA(totalMat[1, ]) || totalMat[1, 1]==0)
      return(state)

    centre <- state[["centre"]]+totalMat[1, -1]/totalMat[1, 1]
  }

  # Note: A row (1, v - new) is the row (1, v - old) times the transform
  transformMat <- diag(nDim)
  transformMat[-1, 1] <- -(centre-state[["centre"]])

  for (k in seq_len(dim(crossMat)[3]))
    crossMat[, , k] <- transformMat %*% crossMat[, , k] %*% t(transformMat)

  dimnames(crossMat) <- dimnames(state[["crossMat"]])

  state[["crossMat"]] <- crossMat
  state[["centre"]] <- stats::setNames(as.numeric(centre), state[["variables"]])
  return(state)
}

#' Summary statistics from the state of a savi test
#'
#' @inheritParams addSaviStateData
#'
#' @returns a list with per group the number of observations n, the mean of
#' the outcome (the last variable), the sum of the centred outcome, and the
#' sum of squares ss of the outcome around its mean.
#' @export
#'
#' @examples
#' state <- constructSaviState("Z-Test", "twoSample")
#' state <- addSaviStateData(state, list(c(1.2, 0.4), c(-0.3, 0.8, 0.1)))
#' computeSaviStateSummary(state)
computeSaviStateSummary <- function(state) {
  crossMat <- state[["crossMat"]]

  n <- crossMat[1, 1, ]
  sumCentred <- crossMat[1, 2, ]
  # Note: The outcome is the last variable
  nDim <- dim(crossMat)[1]
  sumCentred <- crossMat[1, nDim, ]
  centre <- if (is.null(state[["centre"]])) 0 else state[["centre"]][nDim-1]

  meanObs <- ifelse(n > 0, centre+sumCentred/n, NA_real_)
  ss <- ifelse(n > 0, pmax(crossMat[nDim, nDim, ]-sumCentred^2/n, 0), NA_real_)

  list("n"=unname(n), "mean"=unname(meanObs), "sum"=unname(sumCentred),
       "ss"=unname(ss))
}

#' Helper function: The observations of a z- or t-test without missing values
#'
#' @param x,y numeric vectors, the observations of the first and the second
#' group. For a paired test the two measurements.
#' @param testType one of "oneSample", "paired" and "twoSample".
#'
#' @returns a list with x and y: for a paired test x holds the differences of
#' the complete pairs, and y is \code{NULL}.
#' @keywords internal
#'
#' @examples
#' safestats:::cleanZOrTData(c(1, NA, 3), c(2, 5, NA), "paired")
cleanZOrTData <- function(x, y=NULL, testType) {
  if (testType=="paired") {
    if (is.null(y) || length(x) != length(y))
      saviStop("A paired analysis needs x and y of the same length.")

    isComplete <- stats::complete.cases(x, y)
    return(list("x"=as.numeric(x[isComplete]-y[isComplete]), "y"=NULL))
  }

  if (testType=="oneSample") {
    if (length(y) > 0)
      saviStop("The test is a one-sample test, thus, only x can be given.")

    return(list("x"=as.numeric(x[!is.na(x)]), "y"=NULL))
  }

  list("x"=as.numeric(x[!is.na(x)]), "y"=as.numeric(y[!is.na(y)]))
}

#' Helper function: The e-values and confidence intervals of a z-test at a
#' sequence of sample sizes and observed means
#'
#' Vectorised: each entry is one analysis. As long as one of the two groups
#' is empty there is no evidence, thus, the e-values are one and the interval
#' is the real line.
#'
#' @param n1,n2 numeric vectors, the sample sizes of the groups. n2 is
#' \code{NULL} for a one-sample or paired test.
#' @param meanObs numeric vector, the observed mean, or difference of means.
#' @param designObj a 'saviDesign' object of the z-test.
#' @param ciValue numeric, the coverage of the confidence sequence.
#' @param maxRoot numeric, as in \code{\link{saviZTest}}.
#'
#' @returns a data frame with the columns logE, logERelevance (\code{NA}
#' without relevance test), lower and upper.
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample")
#' safestats:::computeZAnalysisPath(n1=1:3, meanObs=c(0.2, 0.7, 0.6),
#'                                  designObj=designObj, ciValue=0.95)
computeZAnalysisPath <- function(n1, n2=NULL, meanObs, designObj,
                                 ciValue=0.95, maxRoot=10) {
  isTwoSample <- !is.null(n2)
  nRows <- length(n1)

  sigma <- designObj[["sigma"]]
  alternative <- designObj[["alternative"]]
  h0 <- designObj[["h0"]]
  eType <- designObj[["eType"]]
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])

  isEmpty <- if (isTwoSample) (n1==0 | n2==0) else n1==0
  nEff <- if (isTwoSample) n1*n2/(n1+n2) else n1

  logE <- numeric(nRows)
  logERelevance <- rep(if (relevanceTest) 0 else NA_real_, nRows)
  lower <- rep(-Inf, nRows)
  upper <- rep(Inf, nRows)

  index <- which(!isEmpty)

  if (length(index) > 0) {
    zStat <- sqrt(nEff[index])*(meanObs[index]-h0)/sigma

    eValues <- computeZEValuePath(
      "z"=zStat, "nEff"=nEff[index], "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "sigma"=sigma, "eType"=eType)

    # Note: Not every e-variable is available in vectorised form
    if (is.null(eValues))
      eValues <- vapply(seq_along(index), function(i) {
        unname(saviZTestStat(
          "z"=zStat[i], "parameter"=designObj[["parameter"]],
          "n1"=n1[index[i]], "n2"=if (isTwoSample) n2[index[i]],
          "sigma"=sigma, "alternative"=alternative,
          "eType"=eType)[["eValue"]])
      }, numeric(1))

    logE[index] <- log(eValues)

    if (relevanceTest)
      logERelevance[index] <- log(computeZRelevancePath(
        "z"=zStat, "nEff"=nEff[index],
        "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
        "alternative"=alternative, "sigma"=sigma))

    confSeqMatrix <- computeConfidenceIntervalZPath(
      "nEff"=nEff[index], "meanObs"=meanObs[index],
      "parameter"=designObj[["parameter"]], "sigma"=sigma,
      "ciValue"=ciValue, "eType"=eType, "maxRoot"=maxRoot)

    lower[index] <- confSeqMatrix[, 1]
    upper[index] <- confSeqMatrix[, 2]
  }

  data.frame("logE"=logE, "logERelevance"=logERelevance,
             "lower"=lower, "upper"=upper)
}

#' Helper function: Updates the record of the crossings of the thresholds
#'
#' The record is for plots and exploration. The e-value to report is the
#' current one, and never the largest so far.
#'
#' @param crossing list, the record so far, see
#' \code{\link{constructSaviState}}.
#' @param nTotal numeric vector, the total sample sizes of the new analyses.
#' @param logE,logERelevance numeric vectors, the log e-values and log
#' e-relevance values of the new analyses.
#' @param alpha,alphaRelevance the thresholds are 1/alpha for the e-value and
#' alphaRelevance for the e-relevance value. \code{NULL} for no threshold.
#'
#' @returns the updated record.
#' @keywords internal
#'
#' @examples
#' crossing <- constructSaviState("Z-Test")$crossing
#' safestats:::updateSaviCrossing(crossing, nTotal=1:3, logE=c(0.2, 3.4, 1),
#'                                logERelevance=rep(NA, 3), alpha=0.05)
updateSaviCrossing <- function(crossing, nTotal, logE, logERelevance=NULL,
                               alpha=NULL, alphaRelevance=NULL) {
  if (length(logE)==0)
    return(crossing)

  crossing[["maxLogE"]] <- max(crossing[["maxLogE"]], logE, na.rm=TRUE)

  if (!is.null(alpha) && is.na(crossing[["nFirstE"]])) {
    firstIndex <- which(logE >= log(1/alpha))[1]

    if (!is.na(firstIndex))
      crossing[["nFirstE"]] <- nTotal[firstIndex]
  }

  if (!is.null(logERelevance) && !all(is.na(logERelevance))) {
    crossing[["minLogERelevance"]] <- min(crossing[["minLogERelevance"]],
                                          logERelevance, na.rm=TRUE)

    if (!is.null(alphaRelevance) && is.na(crossing[["nFirstRelevance"]])) {
      firstIndex <- which(logERelevance <= log(alphaRelevance))[1]

      if (!is.na(firstIndex))
        crossing[["nFirstRelevance"]] <- nTotal[firstIndex]
    }
  }

  return(crossing)
}

#' Helper function: The state of a z-test from its data
#'
#' @inheritParams cleanZOrTData
#' @param paths the paths of the analysis, see \code{\link{saviPaths}}, or
#' \code{NULL}.
#' @param logE,logERelevance the log e-value and log e-relevance value of the
#' full data.
#' @param designObj a 'saviDesign' object of the z-test.
#'
#' @returns a 'saviState' object.
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample")
#' safestats:::constructZStateFromData(c(0.4, 1.3, 0.8), testType="oneSample",
#'                                     logE=1, designObj=designObj)
constructZStateFromData <- function(x, y=NULL, testType, paths=NULL, logE,
                                    logERelevance=NULL, designObj) {
  cleaned <- cleanZOrTData(x, y, testType)

  state <- constructSaviState("Z-Test", testType)
  state <- addSaviStateData(state, list(cleaned[["x"]], cleaned[["y"]]))

  nTotal <- sum(computeSaviStateSummary(state)[["n"]])

  if (is.data.frame(paths) && nrow(paths) > 0) {
    someN <- if (testType=="twoSample") paths[["n1"]]+paths[["n2"]] else
      paths[["n1"]]

    state[["crossing"]] <- updateSaviCrossing(
      state[["crossing"]], "nTotal"=someN, "logE"=paths[["logE"]],
      "logERelevance"=paths[["logERelevance"]], "alpha"=designObj[["alpha"]],
      "alphaRelevance"=designObj[["relevanceTestSim"]][["alpha"]])
  }

  state[["crossing"]] <- updateSaviCrossing(
    state[["crossing"]], "nTotal"=nTotal, "logE"=logE,
    "logERelevance"=logERelevance, "alpha"=designObj[["alpha"]],
    "alphaRelevance"=designObj[["relevanceTestSim"]][["alpha"]])

  return(state)
}

#' Helper function: The state of a z-test from a 'saviTest' object without
#' state
#'
#' For objects made before the state was stored. The z-test only needs the
#' sample sizes and the means, which the object has. The sums of squares are
#' not available, and set to \code{NA}.
#'
#' @param object a 'saviTest' object of the z-test.
#'
#' @returns a 'saviState' object.
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample")
#' res <- saviZTest(c(0.4, 1.3, 0.8), designObj=designObj)
#' res$state <- NULL
#' safestats:::reconstructZState(res)$crossMat
reconstructZState <- function(object) {
  testType <- object[["testType"]]
  n <- unname(object[["n"]])
  estimate <- unname(object[["estimate"]])

  if (is.null(n) || is.null(estimate) || anyNA(n) || anyNA(estimate))
    saviStop("The object has no state, and no sample sizes and means to ",
             "construct it from.")

  state <- constructSaviState("Z-Test", testType)
  state[["centre"]] <- c("outcome"=0)

  nGroups <- dim(state[["crossMat"]])[3]

  for (k in seq_len(nGroups)) {
    state[["crossMat"]][1, 1, k] <- n[k]
    state[["crossMat"]][1, 2, k] <- state[["crossMat"]][2, 1, k] <- n[k]*estimate[k]
    state[["crossMat"]][2, 2, k] <- NA_real_
  }

  state[["nBatches"]] <- 1L

  paths <- saviPaths(object)
  someN <- if (!is.data.frame(paths)) NULL else
    if (testType=="twoSample") paths[["n1"]]+paths[["n2"]] else paths[["n1"]]

  state[["crossing"]] <- updateSaviCrossing(
    state[["crossing"]],
    "nTotal"=c(someN, sum(n[seq_len(nGroups)])),
    "logE"=c(paths[["logE"]], log(object[["eValue"]])),
    "logERelevance"=c(paths[["logERelevance"]],
                      if (is.null(object[["eRelevance"]])) NA else
                        log(object[["eRelevance"]])),
    "alpha"=object[["designObj"]][["alpha"]],
    "alphaRelevance"=object[["designObj"]][["relevanceTestSim"]][["alpha"]])

  return(state)
}

#' Updates a savi test with new data
#'
#' Continues the analysis of a 'saviTest' object with a new batch of data.
#' Only the new observations are needed: the object keeps the sums of the
#' earlier data in its state, see \code{\link{constructSaviState}}. The
#' result is the same as the analysis of all data at once.
#'
#' Available for the z-test, the t-test, and the one-way analysis of
#' variance and covariance, see \code{\link{saviZTest}},
#' \code{\link{saviTTest}}, \code{\link{saviAnovaOne}} and
#' \code{\link{saviAncovaOne}}. The settings of the first call (for the
#' t-test nuMin, varEqual, tDensity and wantCi; for the anova and ancova the
#' formula, the groups and sigma) hold for all updates.
#'
#' @section Logrank test:
#' Survival data are not added as new rows: at a later moment earlier
#' participants have had events or are censored later, and new participants
#' have entered. Hence, \code{update(object, data=currentData)} takes the
#' data as they are now. The analysis only processes the event times after
#' the last one it already has, and adds their terms to its sums. This needs
#' the past to be unchanged: up to the last event time of the earlier
#' analysis the data should have the same events, which is checked. In
#' particular, participants that enter later should enter after that time
#' on the time scale of the analysis, as with left truncated data
#' (\code{Surv(start, stop, status)}) in calendar time.
#'
#' @section Anova and ancova:
#' The new batch is a data frame with the variables of the formula of the
#' first call: \code{update(object, data=newRows)}. The groups, and the
#' levels of covariates that are factors, are those of the first call, thus,
#' a batch can't introduce new ones. The first call may have a data frame
#' without rows, such as \code{dat[0, ]}, as the start of an analysis.
#'
#' @section Batches:
#' Each call is one batch, and by default the data are analysed once, at the
#' end of the batch. Hence, the sequence of e-values follows the batches as
#' they are given: a batch of one observation gives an analysis after that
#' observation, a batch of fifty an analysis after those fifty.
#'
#' With \code{sequential=TRUE} the batch is also analysed after each of its
#' observations. For a two-sample test this needs the order in which the
#' observations of the two groups came in, see groupOrder.
#'
#' @section What is reported:
#' The e-value of the object is the e-value of all data so far. The record
#' \code{state$crossing} keeps the total sample size at which the e-value
#' first reached 1/alpha (nFirstE), at which the e-relevance value first fell
#' to alphaRelevance (nFirstRelevance), and the largest log e-value and the
#' smallest log e-relevance value over the analyses so far. This record is
#' for plots and exploration: the largest e-value so far is not an e-value,
#' and should not be reported as one, nor be multiplied with other e-values.
#'
#' @param object a 'saviTest' object, for instance from
#' \code{\link{saviZTest}}.
#' @param x numeric vector, the new observations of the first group. For a
#' paired test the new first measurements.
#' @param y numeric vector, the new observations of the second group, or for
#' a paired test the new second measurements. \code{NULL} (default) if there
#' are none.
#' @param data only for the anova and ancova: a data frame with the new
#' rows.
#' @param x2,y2 only for the correlation test of two groups: the new pairs
#' of the second group. For the correlation test x and y are the new pairs
#' of the first group.
#' @param sequential logical, if \code{TRUE} the batch is also analysed after
#' each of its observations. Default \code{FALSE}: one analysis, at the end
#' of the batch.
#' @param groupOrder only used for a two-sample test with
#' \code{sequential=TRUE}: the order of arrival within the batch, as in
#' \code{\link{saviZTest}}. Either "interleaved" (also the default
#' \code{NULL}), or a vector with one entry per new observation that is 1 for
#' x and 2 for y.
#' @param wantPaths logical, if \code{TRUE} (default) the analyses are added
#' to the paths of the object, see \code{\link{saviPaths}}. An object that
#' holds one analysis without paths, such as a test with
#' \code{sequential=FALSE}, then starts its paths with that analysis. If
#' \code{FALSE}
#' the paths are dropped, which keeps the object small. The state, and thus
#' the e-values, do not depend on this.
#' @param maxRoot numeric, as in \code{\link{saviZTest}}.
#' @param ... not used.
#'
#' @returns the updated 'saviTest' object.
#' @importFrom stats update
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="twoSample")
#'
#' set.seed(1)
#' x <- rnorm(60, mean=0.4)
#' y <- rnorm(60)
#'
#' # Start without data, and add the first observations
#' res <- saviZTest(designObj=designObj)
#' res <- update(res, x=x[1:3])
#' res$eValue
#'
#' # First batch, then two more
#' res <- saviZTest(x[1:20], y[1:20], designObj=designObj, sequential=FALSE)
#' res <- update(res, x=x[21:40], y=y[21:40])
#' res <- update(res, x=x[41:60], y=y[41:60])
#' res
#'
#' # The same as all data at once
#' saviZTest(x, y, designObj=designObj, sequential=FALSE)$eValue
#'
#' # One analysis per batch
#' saviPaths(res)[, c("n1", "n2", "logE")]
#'
#' # A batch may hold observations of one group only
#' res <- update(res, y=rnorm(5))
#' res$n
#'
#' # Small object: no paths
#' res <- update(res, x=rnorm(5, mean=0.4), wantPaths=FALSE)
#' res$state$crossMat
update.saviTest <- function(object, x=NULL, y=NULL, ..., data=NULL,
                            x2=NULL, y2=NULL, sequential=FALSE,
                            groupOrder=NULL, wantPaths=TRUE, maxRoot=10) {
  if (length(list(...)) > 0)
    saviStop("Unused argument(s): ", paste(names(list(...)), collapse=", "))

  testName <- object[["testName"]]

  if (testName %in% c("Logrank", "logrank"))
    return(updateSaviLogrank(object, "data"=data, "survTime"=x, "group"=y))

  if (identical(testName, "Correlation"))
    return(updateSaviCor(object, "x"=x, "y"=y, "x2"=x2, "y2"=y2,
                         "sequential"=sequential, "wantPaths"=wantPaths,
                         "maxRoot"=maxRoot))

  if (testName %in% c("Anova", "Ancova")) {
    if (!is.null(x) && is.data.frame(x) && is.null(data))
      data <- x

    return(updateSaviOneWay(object, "data"=data, "sequential"=sequential,
                            "wantPaths"=wantPaths))
  }

  if (!(testName %in% c("Z-Test", "T-Test")))
    saviStop("update() is available for the z-test, the t-test, the ",
             "correlation test, the anova, the ancova and the logrank test, ",
             "and not yet for the test \"", testName, "\".")

  isT <- testName=="T-Test"
  designObj <- object[["designObj"]]
  testType <- object[["testType"]]
  isTwoSample <- testType=="twoSample"

  state <- object[["state"]]

  if (is.null(state)) {
    if (isT)
      saviStop("The object has no state. Please run saviTTest() again with ",
               "this version of the package, after which update() can be used.")

    state <- reconstructZState(object)
  }

  # Note: The settings of the first call hold for all updates
  settings <- utils::modifyList(
    list("nuMin"=2, "tDensity"=FALSE, "wantCi"=TRUE, "varEqual"=TRUE),
    as.list(object[["analysisSettings"]]))

  # Note: For a paired test both measurements are needed, for a one-sample
  # test only x
  if (testType=="paired" && length(x) != length(y))
    saviStop("Data error: Error in complete.cases(x, y): Paired analysis requested, ",
             "but the two samples are not of the same size.")

  ## The new data ----
  #
  # Note: A given order of arrival refers to the observations as provided,
  # thus, the entries of missing observations are removed with them
  if (isTwoSample && sequential && !is.null(groupOrder) &&
      !identical(groupOrder, "interleaved")) {
    if (length(groupOrder) != length(x)+length(y))
      saviStop("groupOrder should have one entry per new observation, thus, ",
               "length(x)+length(y) = ", length(x)+length(y), " entries.")

    keepOrder <- logical(length(groupOrder))
    keepOrder[which(groupOrder==1)] <- !is.na(x)
    keepOrder[which(groupOrder==2)] <- !is.na(y)
    groupOrder <- groupOrder[keepOrder]
  }

  cleaned <- cleanZOrTData(x, y, testType)
  xNew <- cleaned[["x"]]
  yNew <- cleaned[["y"]]

  nNew1 <- length(xNew)
  nNew2 <- length(yNew)

  paths <- if (wantPaths) saviPaths(object)

  # Note: An object with data, but without paths, holds one analysis. That
  # analysis is the first row of the paths.
  nBefore <- computeSaviStateSummary(state)[["n"]]

  if (wantPaths && is.null(paths) && sum(nBefore) > 0) {
    previousConfSeq <- object[["confSeq"]]

    if (is.null(previousConfSeq) || length(previousConfSeq) != 2)
      previousConfSeq <- c(NA_real_, NA_real_)

    paths <- data.frame(
      "index"=sum(nBefore), "time"=NA_real_, "n1"=nBefore[1],
      "n2"=if (isTwoSample) nBefore[2] else NA_real_,
      "group"=if (isTwoSample) NA_integer_ else 1L,
      "logE"=log(unname(object[["eValue"]])),
      "logERelevance"=if (is.null(object[["eRelevance"]])) NA_real_ else
        log(object[["eRelevance"]]),
      "lower"=previousConfSeq[1], "upper"=previousConfSeq[2])
  }

  if (nNew1+nNew2==0) {
    object[["state"]] <- state
    return(setSaviTestPaths(object, paths))
  }

  ciValue <- object[["ciValue"]]

  if (is.null(ciValue) || isFALSE(ciValue))
    ciValue <- 1-designObj[["alpha"]]

  alpha <- designObj[["alpha"]]
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])
  alphaRelevance <- if (relevanceTest) designObj[["relevanceTestSim"]][["alpha"]]

  # The analyses at vectors of sample sizes, means and sums of squares
  computeAnalyses <- function(n1, n2, meanObs, ss1, ss2) {
    if (isT)
      computeTAnalysisPath(
        "n1"=n1, "n2"=n2, "meanObs"=meanObs, "ss1"=ss1, "ss2"=ss2,
        "designObj"=designObj, "settings"=settings,
        "paired"=testType=="paired", "ciValue"=ciValue, "maxRoot"=maxRoot)
    else
      computeZAnalysisPath(
        "n1"=n1, "n2"=n2, "meanObs"=meanObs, "designObj"=designObj,
        "ciValue"=ciValue, "maxRoot"=maxRoot)
  }

  ## The analyses within the batch ----
  #
  batchRows <- NULL
  firstCentre <- NULL

  if (sequential && nNew1+nNew2 > 1) {
    old <- computeSaviStateSummary(state)

    batchOrder <- if (isTwoSample)
      checkAndReturnGroupOrder(groupOrder, nNew1, nNew2) else rep(1L, nNew1)

    values <- numeric(nNew1+nNew2)
    values[batchOrder==1] <- xNew
    values[batchOrder==2] <- yNew

    # Note: The same centre as the state will have after the batch
    centre <- if (is.null(state[["centre"]])) values[1] else state[["centre"]][1]

    if (is.null(state[["centre"]]))
      firstCentre <- centre

    valuesCentred <- values-centre
    isFirst <- batchOrder==1

    n1Vec <- old[["n"]][1]+cumsum(isFirst)
    sum1Vec <- old[["sum"]][1]+cumsum(isFirst*valuesCentred)
    sumSq1Vec <- state[["crossMat"]][2, 2, 1]+cumsum(isFirst*valuesCentred^2)
    ss1Vec <- pmax(sumSq1Vec-sum1Vec^2/n1Vec, 0)

    if (isTwoSample) {
      isSecond <- !isFirst

      n2Vec <- old[["n"]][2]+cumsum(isSecond)
      sum2Vec <- old[["sum"]][2]+cumsum(isSecond*valuesCentred)
      sumSq2Vec <- state[["crossMat"]][2, 2, 2]+cumsum(isSecond*valuesCentred^2)
      ss2Vec <- pmax(sumSq2Vec-sum2Vec^2/n2Vec, 0)

      # Note: The centre cancels in the difference of the means
      meanObsVec <- sum1Vec/n1Vec-sum2Vec/n2Vec
    } else {
      n2Vec <- ss2Vec <- NULL
      meanObsVec <- centre+sum1Vec/n1Vec
    }

    # Note: The last analysis of the batch is added below, with the
    # functions that are also used for a single analysis
    keep <- seq_len(nNew1+nNew2-1)

    someAnalyses <- computeAnalyses(
      "n1"=n1Vec[keep], "n2"=if (isTwoSample) n2Vec[keep],
      "meanObs"=meanObsVec[keep], "ss1"=ss1Vec[keep],
      "ss2"=if (isTwoSample) ss2Vec[keep])

    batchRows <- data.frame(
      "index"=if (isTwoSample) n1Vec[keep]+n2Vec[keep] else n1Vec[keep],
      "time"=NA_real_, "n1"=n1Vec[keep],
      "n2"=if (isTwoSample) n2Vec[keep] else NA_real_,
      "group"=batchOrder[keep], someAnalyses)
  }

  ## The state and the analysis at the end of the batch ----
  #
  state <- addSaviStateData(state, list(xNew, yNew)[seq_len(1L+isTwoSample)],
                            "centre"=firstCentre)

  # Note: Keeps the sums of squares accurate. Not possible for a state that
  # is reconstructed from an object without sums of squares
  if (!anyNA(state[["crossMat"]]))
    state <- recentreSaviState(state)

  summaryNow <- computeSaviStateSummary(state)

  n1 <- summaryNow[["n"]][1]
  n2 <- if (isTwoSample) summaryNow[["n"]][2]

  isEmpty <- n1==0 || (isTwoSample && n2==0)

  if (isTwoSample) {
    estimate <- c("mean of x"=summaryNow[["mean"]][1],
                  "mean of y"=summaryNow[["mean"]][2])
    meanObs <- unname(estimate[1]-estimate[2])
    n <- c("n1"=n1, "n2"=n2)
  } else {
    meanObs <- summaryNow[["mean"]][1]
    estimate <- stats::setNames(meanObs, if (testType=="paired")
      "mean of the differences" else "mean of x")
    n <- if (testType=="paired") c("n1"=n1, "n2"=n1) else c("n1"=n1)
  }

  finalAnalysis <- if (isT)
    computeTAnalysis(
      "n1"=n1, "n2"=n2, "meanObs"=meanObs, "ss1"=summaryNow[["ss"]][1],
      "ss2"=if (isTwoSample) summaryNow[["ss"]][2], "designObj"=designObj,
      "settings"=settings, "paired"=testType=="paired", "ciValue"=ciValue,
      "maxRoot"=maxRoot)
  else
    computeZAnalysis(
      "n1"=n1, "n2"=n2, "meanObs"=meanObs, "designObj"=designObj,
      "paired"=testType=="paired", "ciValue"=ciValue, "maxRoot"=maxRoot)

  eValue <- finalAnalysis[["eValue"]]
  eRelevance <- finalAnalysis[["eRelevance"]]
  confSeq <- finalAnalysis[["confSeq"]]

  nTotal <- if (isTwoSample) n1+n2 else n1

  lastRow <- data.frame(
    "index"=nTotal, "time"=NA_real_, "n1"=n1,
    "n2"=if (isTwoSample) n2 else NA_real_,
    "group"=if (!is.null(batchRows)) batchOrder[length(batchOrder)] else
      if (isTwoSample) NA_integer_ else 1L,
    "logE"=log(unname(eValue)),
    "logERelevance"=if (relevanceTest) log(eRelevance) else NA_real_,
    "lower"=if (is.null(confSeq)) NA_real_ else confSeq[1],
    "upper"=if (is.null(confSeq)) NA_real_ else confSeq[2])

  batchRows <- rbind(batchRows, lastRow)

  state[["crossing"]] <- updateSaviCrossing(
    state[["crossing"]], "nTotal"=batchRows[["index"]],
    "logE"=batchRows[["logE"]], "logERelevance"=batchRows[["logERelevance"]],
    "alpha"=alpha, "alphaRelevance"=alphaRelevance)

  ## Running intersection of the confidence sequence ----
  #
  if (isTRUE(designObj[["runningIntersection"]]) && !is.null(confSeq)) {
    previous <- object[["confSeq"]]

    if (is.null(previous) || length(previous) != 2 || anyNA(previous))
      previous <- c(-Inf, Inf)

    tempConfSeq <- c(max(previous[1], batchRows[["lower"]], na.rm=TRUE),
                     min(previous[2], batchRows[["upper"]], na.rm=TRUE))

    if (tempConfSeq[1] >= tempConfSeq[2]) {
      warning("Possible high degree of heterogeneity ",
              "leading to an empty running intersection confidence sequence")
    } else {
      confSeq <- tempConfSeq
    }
  }

  ## Fill: Result ----
  #
  object[["statistic"]] <- finalAnalysis[["statistic"]]
  object[["n"]] <- n
  object[["estimate"]] <- estimate
  object[["meanObs"]] <- meanObs
  object[["sdObs"]] <- if (isT) finalAnalysis[["sdObs"]] else meanObs
  object[["eValue"]] <- eValue
  object[["eValueApproxError"]] <- finalAnalysis[["eValueApproxError"]]
  object[["eRelevance"]] <- eRelevance
  object[["confSeq"]] <- confSeq
  object[["ciValue"]] <- ciValue
  object[["state"]] <- state

  if (isT)
    object[["stderr"]] <- finalAnalysis[["stderr"]]

  if (wantPaths)
    paths <- rbind(paths, batchRows)

  wasTotalScale <- !is.null(object[["groupOrder"]]) && !is.null(object[["nVec"]])

  object <- setSaviTestPaths(object, paths)

  # Note: The labels of the plots depend on whether the analyses are indexed
  # by the total sample size in the order of arrival
  isTotalScale <- !is.null(object[["groupOrder"]]) && !is.null(object[["nVec"]])

  if (isTotalScale != wasTotalScale) {
    object[["labels"]] <- NULL
    object[["labels"]] <- getSaviLabels(object)
  }

  if (identical(object[["dataName"]], "no data yet"))
    object[["dataName"]] <- "data added with update()"

  return(object)
}

#' Helper function: One analysis of a z-test from its summary statistics
#'
#' @inheritParams computeZAnalysisPath
#' @param n1,n2 the sample sizes of the groups. n2 is \code{NULL} for a
#' one-sample or paired test.
#' @param meanObs the observed mean, or difference of means.
#' @param paired logical, whether the test is paired.
#'
#' @returns a list with statistic, eValue, eValueApproxError, eRelevance
#' (\code{NULL} without relevance test) and confSeq. As long as a group is
#' empty there is no evidence: the e-values are one and the confidence
#' sequence is the real line.
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample")
#' safestats:::computeZAnalysis(n1=10, meanObs=0.6, designObj=designObj)
computeZAnalysis <- function(n1, n2=NULL, meanObs, designObj, paired=FALSE,
                             ciValue=0.95, maxRoot=10) {
  isTwoSample <- !is.null(n2)
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])

  if (n1==0 || (isTwoSample && n2==0))
    return(list("statistic"=c("z"=NA_real_), "eValue"=1,
                "eRelevance"=if (relevanceTest) 1, "confSeq"=c(-Inf, Inf)))

  sigma <- designObj[["sigma"]]
  alternative <- designObj[["alternative"]]
  nEff <- if (isTwoSample) n1*n2/(n1+n2) else n1

  zStat <- sqrt(nEff)*(meanObs-designObj[["h0"]])/sigma

  tempResult <- saviZTestStat(
    "z"=zStat, "parameter"=designObj[["parameter"]], "n1"=n1, "n2"=n2,
    "sigma"=sigma, "alternative"=alternative, "paired"=paired,
    "eType"=designObj[["eType"]])

  eRelevance <- if (relevanceTest) unname(saviRelevanceZStat(
    "z"=zStat, "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
    "n1"=n1, "n2"=n2, "sigma"=sigma, "alternative"=alternative,
    "paired"=paired, "eType"="grow")[["eValue"]])

  confSeq <- computeConfidenceIntervalZ(
    "nEff"=nEff, "meanObs"=meanObs, "parameter"=designObj[["parameter"]],
    "sigma"=sigma, "ciValue"=ciValue, "alternative"="twoSided",
    "eType"=designObj[["eType"]], "maxRoot"=maxRoot)

  list("statistic"=c("z"=unname(zStat)), "eValue"=tempResult[["eValue"]],
       "eValueApproxError"=tempResult[["eValueApproxError"]],
       "eRelevance"=eRelevance, "confSeq"=confSeq)
}

#' Helper function: Effective sample size, degrees of freedom and standard
#' deviation of a t-test from sums of squares
#'
#' Vectorised: each entry is one analysis.
#'
#' @param n1,n2 numeric vectors, the sample sizes of the groups. n2 is
#' \code{NULL} for a one-sample or paired test.
#' @param ss1,ss2 numeric vectors, the sums of squares of the groups around
#' their means.
#' @param varEqual logical, \code{FALSE} for the Welch test.
#'
#' @returns a list with the numeric vectors nEff, nu and sdObs.
#' @keywords internal
#'
#' @examples
#' x <- c(1.2, 0.4, 0.9)
#' safestats:::computeTSummaryStats(n1=3, ss1=sum((x-mean(x))^2))
#' sd(x)
computeTSummaryStats <- function(n1, n2=NULL, ss1, ss2=NULL, varEqual=TRUE) {
  if (is.null(n2)) {
    nu <- n1-1
    return(list("nEff"=n1, "nu"=nu, "sdObs"=sqrt(ss1/nu)))
  }

  nEff <- n1*n2/(n1+n2)

  if (is.null(varEqual) || isTRUE(varEqual)) {
    nu <- n1+n2-2
    return(list("nEff"=nEff, "nu"=nu, "sdObs"=sqrt((ss1+ss2)/nu)))
  }

  # Welch: a group with one observation has variance zero
  varX <- ss1/(n1-1)
  varY <- ss2/(n2-1)
  varX[is.na(varX) | !is.finite(varX)] <- 0
  varY[is.na(varY) | !is.finite(varY)] <- 0

  nu <- (varX/n1+varY/n2)^2/((varX/n1)^2/(n1-1)+(varY/n2)^2/(n2-1))
  nu[is.na(nu)] <- 0

  list("nEff"=nEff, "nu"=nu, "sdObs"=sqrt((varX/n1+varY/n2)*nEff))
}

#' Helper function: One analysis of a t-test from its summary statistics
#'
#' @inheritParams computeTSummaryStats
#' @inheritParams computeZAnalysis
#' @param designObj a 'saviDesign' object of the t-test.
#' @param settings list with nuMin, tDensity, wantCi and varEqual, as in
#' \code{\link{saviTTest}}.
#'
#' @returns a list with statistic, sdObs, stderr, eValue, eValueApproxError,
#' eRelevance (\code{NULL} without relevance test) and confSeq (\code{NULL}
#' if no confidence sequence is wanted).
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.5, testType="oneSample")
#' x <- c(1.2, 0.4, 0.9, 1.5, 0.3)
#' safestats:::computeTAnalysis(n1=5, meanObs=mean(x), ss1=sum((x-mean(x))^2),
#'                              designObj=designObj)$eValue
#' saviTTest(x, designObj=designObj)$eValue
computeTAnalysis <- function(n1, n2=NULL, meanObs, ss1, ss2=NULL, designObj,
                             settings=list(), paired=FALSE, ciValue=0.95,
                             maxRoot=10) {
  settings <- utils::modifyList(
    list("nuMin"=2, "tDensity"=FALSE, "wantCi"=TRUE, "varEqual"=TRUE), settings)

  isTwoSample <- !is.null(n2)
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])
  wantCi <- isTRUE(settings[["wantCi"]])

  if (n1==0 || (isTwoSample && n2==0))
    return(list("statistic"=c("t"=0), "sdObs"=NA_real_, "stderr"=NA_real_,
                "eValue"=1, "eRelevance"=if (relevanceTest) 1,
                "confSeq"=if (wantCi) c(-Inf, Inf)))

  sumStats <- computeTSummaryStats("n1"=n1, "n2"=n2, "ss1"=ss1, "ss2"=ss2,
                                   "varEqual"=settings[["varEqual"]])
  nEff <- sumStats[["nEff"]]
  nu <- sumStats[["nu"]]
  sdObs <- sumStats[["sdObs"]]

  nuMin <- settings[["nuMin"]]
  alternative <- designObj[["alternative"]]
  h0 <- designObj[["h0"]]

  tStat <- if (nu <= nuMin || is.na(sdObs)) 0 else sqrt(nEff)*(meanObs-h0)/sdObs

  if (is.na(tStat) && isTRUE(sdObs==0) && meanObs-h0==0)
    tStat <- 0

  if (is.na(tStat))
    saviStop("Data error: Could not compute the t-statistic",
             "class"="saviComputationError")

  testResult <- suppressWarnings(saviTTestStatNEffNu(
    "t"=tStat, "nEff"=nEff, "nu"=nu, "parameter"=designObj[["parameter"]],
    "alternative"=alternative, "paired"=paired,
    "tDensity"=settings[["tDensity"]], "nuMin"=nuMin,
    "eType"=designObj[["eType"]]))

  eRelevance <- if (relevanceTest) unname(suppressWarnings(saviRelevanceTStatNEffNu(
    "t"=tStat, "nEff"=nEff, "nu"=nu,
    "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
    "alternative"=alternative, "paired"=paired, "nuMin"=nuMin))[["eValue"]])

  confSeq <- if (wantCi) computeConfidenceIntervalT(
    "meanObs"=meanObs, "sdObs"=sdObs, "nEff"=nEff, "nu"=nu,
    "parameter"=designObj[["parameter"]], "eType"=designObj[["eType"]],
    "ciValue"=ciValue, "maxRoot"=maxRoot)

  list("statistic"=c("t"=unname(tStat)), "sdObs"=sdObs,
       "stderr"=sdObs/sqrt(nEff), "eValue"=testResult[["eValue"]],
       "eValueApproxError"=testResult[["eValueApproxError"]],
       "eRelevance"=eRelevance, "confSeq"=confSeq)
}

#' Helper function: The e-values and confidence intervals of a t-test at a
#' sequence of sample sizes, means and sums of squares
#'
#' Vectorised: each entry is one analysis. As long as one of the two groups
#' is empty there is no evidence, thus, the e-values are one and the interval
#' is the real line.
#'
#' @inheritParams computeTAnalysis
#' @param n1,n2,meanObs,ss1,ss2 numeric vectors, as in
#' \code{computeTAnalysis} with one entry per analysis.
#'
#' @returns a data frame with the columns logE, logERelevance (\code{NA}
#' without relevance test), lower and upper (\code{NA} if no confidence
#' sequence is wanted).
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.5, testType="oneSample")
#' x <- c(1.2, 0.4, 0.9, 1.5, 0.3)
#' n <- seq_along(x)
#' meanObs <- cumsum(x)/n
#' safestats:::computeTAnalysisPath(n1=n, meanObs=meanObs,
#'                                  ss1=cumsum(x^2)-n*meanObs^2,
#'                                  designObj=designObj)
computeTAnalysisPath <- function(n1, n2=NULL, meanObs, ss1, ss2=NULL,
                                 designObj, settings=list(), paired=FALSE,
                                 ciValue=0.95, maxRoot=10) {
  settings <- utils::modifyList(
    list("nuMin"=2, "tDensity"=FALSE, "wantCi"=TRUE, "varEqual"=TRUE), settings)

  isTwoSample <- !is.null(n2)
  nRows <- length(n1)
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])
  wantCi <- isTRUE(settings[["wantCi"]])
  nuMin <- settings[["nuMin"]]
  alternative <- designObj[["alternative"]]

  isEmpty <- if (isTwoSample) (n1==0 | n2==0) else n1==0

  logE <- numeric(nRows)
  logERelevance <- rep(if (relevanceTest) 0 else NA_real_, nRows)
  lower <- rep(if (wantCi) -Inf else NA_real_, nRows)
  upper <- rep(if (wantCi) Inf else NA_real_, nRows)

  index <- which(!isEmpty)

  if (length(index) > 0) {
    sumStats <- computeTSummaryStats(
      "n1"=n1[index], "n2"=if (isTwoSample) n2[index], "ss1"=ss1[index],
      "ss2"=if (isTwoSample) ss2[index], "varEqual"=settings[["varEqual"]])

    nEff <- sumStats[["nEff"]]
    nu <- sumStats[["nu"]]
    sdObs <- sumStats[["sdObs"]]

    tStat <- sqrt(nEff)*(meanObs[index]-designObj[["h0"]])/sdObs

    # Note: As in computeTAnalysis(), the t-statistic is set to zero as long
    # as there are at most nuMin degrees of freedom. Without this an analysis
    # within a batch differs from the analysis of the same data at the end of
    # a batch.
    tStat[nu <= nuMin | is.na(sdObs)] <- 0
    tStat[is.na(tStat) & sdObs==0 & meanObs[index]-designObj[["h0"]]==0] <- 0

    eValues <- if (isTRUE(settings[["tDensity"]])) NULL else computeTEValuePath(
      "t"=tStat, "nEff"=nEff, "nu"=nu, "parameter"=designObj[["parameter"]],
      "alternative"=alternative, "nuMin"=nuMin, "eType"=designObj[["eType"]])

    # Note: Not every e-variable is available in vectorised form
    if (is.null(eValues))
      eValues <- vapply(seq_along(index), function(i) {
        unname(suppressWarnings(saviTTestStatNEffNu(
          "t"=tStat[i], "nEff"=nEff[i], "nu"=nu[i],
          "parameter"=designObj[["parameter"]], "alternative"=alternative,
          "paired"=paired, "tDensity"=settings[["tDensity"]], "nuMin"=nuMin,
          "eType"=designObj[["eType"]]))[["eValue"]])
      }, numeric(1))

    logE[index] <- log(eValues)

    if (relevanceTest)
      logERelevance[index] <- log(computeTRelevancePath(
        "t"=tStat, "nEff"=nEff, "nu"=nu,
        "parameter"=designObj[["relevanceTestSim"]][["parameter"]],
        "alternative"=alternative, "nuMin"=nuMin))

    if (wantCi) {
      confSeqMatrix <- computeConfidenceIntervalTPath(
        "meanObs"=meanObs[index], "sdObs"=sdObs, "nEff"=nEff, "nu"=nu,
        "parameter"=designObj[["parameter"]], "eType"=designObj[["eType"]],
        "ciValue"=ciValue, "maxRoot"=maxRoot)

      lower[index] <- confSeqMatrix[, 1]
      upper[index] <- confSeqMatrix[, 2]
    }
  }

  data.frame("logE"=logE, "logERelevance"=logERelevance,
             "lower"=lower, "upper"=upper)
}

#' Helper function: Stores the paths of a 'saviTest' object
#'
#' Sets the paths, and with them the vectors that the plots of a 'saviTest'
#' object use. \code{NULL} removes them.
#'
#' @param object a 'saviTest' object.
#' @param paths a data frame as returned by \code{\link{saviPaths}}, or
#' \code{NULL}.
#'
#' @returns the 'saviTest' object.
#' @keywords internal
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample")
#' res <- saviZTest(c(0.4, 1.3, 0.8), designObj=designObj)
#' res <- safestats:::setSaviTestPaths(res, NULL)
#' saviPaths(res)
setSaviTestPaths <- function(object, paths) {
  hasPaths <- is.data.frame(paths) && nrow(paths) > 0

  if (hasPaths)
    rownames(paths) <- NULL

  designObj <- object[["designObj"]]
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])
  isTwoSample <- identical(object[["testType"]], "twoSample")

  object[["paths"]] <- if (hasPaths) paths
  object[["eValueVec"]] <- if (hasPaths) exp(paths[["logE"]])
  object[["eRelevanceVec"]] <- if (hasPaths && relevanceTest)
    exp(paths[["logERelevance"]])
  object[["confSeqMatrix"]] <- if (hasPaths && !all(is.na(paths[["lower"]])))
    cbind(paths[["lower"]], paths[["upper"]])
  # Note: The analyses of a z- and t-test are counted by the first group,
  # those of the other tests by their index
  isCounted <- object[["testName"]] %in% c("Z-Test", "T-Test", "Correlation")

  # Analyses per batch of two samples have no order of arrival, and are
  # shown at the total sample size
  isBatchOfTwo <- hasPaths && isTwoSample && anyNA(paths[["group"]])

  object[["n1Vec"]] <- if (hasPaths)
    (if (isCounted && !isBatchOfTwo) paths[["n1"]] else paths[["index"]])
  object[["n2Vec"]] <- if (hasPaths && isTwoSample) paths[["n2"]]
  object[["nVec"]] <- if (hasPaths && isCounted) paths[["index"]]

  # Note: The order of arrival is only known if each analysis added one
  # observation
  object[["groupOrder"]] <- if (hasPaths && isTwoSample &&
                                !anyNA(paths[["group"]]) &&
                                all(diff(c(0, paths[["index"]]))==1))
    paths[["group"]]

  object[["meanObsVec"]] <- object[["sdObsVec"]] <- object[["nEffVec"]] <-
    object[["nuVec"]] <- NULL

  # Note: Analyses per batch of two samples are labelled by the total
  if (isBatchOfTwo)
    object[["labels"]] <- utils::modifyList(
      as.list(object[["labels"]]),
      computeSaviLabels(object[["testName"]], "isTotalScale"=TRUE)[
        c("sampleSize", "sampleSizeLong")])

  if (hasPaths) {
    object[["fpt"]] <- suppressWarnings(
      min(which(paths[["logE"]] >= log(1/designObj[["alpha"]]))))

    if (relevanceTest)
      object[["fptRelevance"]] <- suppressWarnings(min(which(
        paths[["logERelevance"]] <= log(designObj[["relevanceTestSim"]][["alpha"]]))))
  } else {
    object[["fpt"]] <- object[["fptRelevance"]] <- NULL
  }

  return(object)
}

# One-way analysis of variance and covariance -----

#' Helper function: The cross-product matrix of a one-way analysis from its
#' state
#'
#' The state has per group the cross-product matrix of
#' (1, covariates, outcome). This function combines them to the
#' cross-product matrix of (1, covariates, indicators of the groups 2 to K,
#' outcome), which \code{computeIpdMaAncovaEValue} uses.
#'
#' @param state a 'saviState' object of a one-way analysis.
#'
#' @returns a matrix.
#' @keywords internal
#'
#' @examples
#' state <- constructSaviState("Anova", "oneWay", groupNames=c("a", "b", "c"))
#' state <- addSaviStateData(state, list(c(1, 2), c(4), c(3, 5, 6)))
#' safestats:::computeOneWayCrossMat(state)
computeOneWayCrossMat <- function(state) {
  groupMats <- state[["crossMat"]]

  nDim <- dim(groupMats)[1]
  nGroups <- dim(groupMats)[3]
  nCovariates <- nDim-2L

  nuisanceIndex <- seq_len(1L+nCovariates)
  totalMat <- apply(groupMats, c(1, 2), sum)

  nTotalDim <- nDim+nGroups-1L
  indicatorIndex <- 1L+nCovariates+seq_len(nGroups-1L)

  result <- matrix(0, nrow=nTotalDim, ncol=nTotalDim)

  result[nuisanceIndex, nuisanceIndex] <- totalMat[nuisanceIndex, nuisanceIndex]
  result[nuisanceIndex, nTotalDim] <- result[nTotalDim, nuisanceIndex] <-
    totalMat[nuisanceIndex, nDim]
  result[nTotalDim, nTotalDim] <- totalMat[nDim, nDim]

  for (k in seq_len(nGroups-1L)) {
    j <- indicatorIndex[k]

    # Note: The indicator of a group times a row sums the rows of that group
    result[nuisanceIndex, j] <- result[j, nuisanceIndex] <-
      groupMats[nuisanceIndex, 1L, k+1L]
    result[j, j] <- groupMats[1L, 1L, k+1L]
    result[j, nTotalDim] <- result[nTotalDim, j] <- groupMats[1L, nDim, k+1L]
  }

  return(result)
}

#' Helper function: Updates a one-way analysis with checked data
#'
#' The numerical part of \code{\link{update.saviTest}} for the anova and
#' ancova. The first call of \code{\link{saviAnovaOne}} and
#' \code{\link{saviAncovaOne}} is this update of an analysis without data.
#'
#' @param object a 'saviTest' object of the anova or ancova.
#' @param response numeric vector, the new outcomes.
#' @param groupIndex integer vector, the group of each new outcome as index
#' of the groups of the state.
#' @param covariateMatrix numeric matrix with one row per new outcome and
#' one column per covariate, without constant.
#' @param sequential,wantPaths as in \code{\link{update.saviTest}}.
#'
#' @returns the updated 'saviTest' object.
#' @keywords internal
#'
#' @examples
#' dat <- data.frame(y=c(1.2, 0.4, 2.1, 1.9, 3.2, 2.8, 1.1, 2.5, 3.9),
#'                   g=factor(rep(c("a", "b", "c"), times=3)))
#' designObj <- designSaviAnova(deltaMin=0.5, K=3)
#' res <- saviAnovaOne(y ~ g, data=dat[1:6, ], designObj=designObj)
#' res <- safestats:::updateSaviOneWayNumeric(
#'   res, response=dat$y[7:9], groupIndex=1:3,
#'   covariateMatrix=matrix(0, nrow=3, ncol=0))
#' res$eValue
#' saviAnovaOne(y ~ g, data=dat, designObj=designObj)$eValue
updateSaviOneWayNumeric <- function(object, response, groupIndex,
                                    covariateMatrix, sequential=FALSE,
                                    wantPaths=TRUE) {
  state <- object[["state"]]
  designObj <- object[["designObj"]]
  testName <- object[["testName"]]

  nNew <- length(response)
  nGroups <- dim(state[["crossMat"]])[3]
  nCovariates <- ncol(covariateMatrix)
  sigma <- object[["sigma"]]
  g <- designObj[["parameter"]]

  paths <- if (wantPaths) saviPaths(object)
  nBefore <- sum(computeSaviStateSummary(state)[["n"]])

  # Note: An object with data, but without paths, holds one analysis. That
  # analysis is the first row of the paths.
  if (wantPaths && is.null(paths) && nBefore > 0) {
    previousLogE <- object[["logEValue"]]

    if (is.null(previousLogE))
      previousLogE <- log(unname(object[["eValue"]]))

    paths <- data.frame(
      "index"=nBefore, "time"=NA_real_, "n1"=NA_real_, "n2"=NA_real_,
      "group"=NA_integer_, "logE"=unname(previousLogE),
      "logERelevance"=NA_real_, "lower"=NA_real_, "upper"=NA_real_)
  }

  if (nNew==0)
    return(setSaviTestPaths(object, paths))

  newRows <- cbind(covariateMatrix, response)
  firstCentre <- if (is.null(state[["centre"]])) newRows[1, ]

  ## The analyses within the batch ----
  #
  batchRows <- NULL

  if (sequential && nNew > 1) {
    centre <- if (is.null(firstCentre)) state[["centre"]] else firstCentre

    # Note: Each observation adds one row to the cross-products of
    # (1, covariates, group indicators, outcome)
    labelMatrix <- outer(groupIndex, seq_len(nGroups)[-1], "==")+0
    rowMatrix <- cbind(1, sweep(newRows[, seq_len(nCovariates), drop=FALSE],
                                2L, centre[seq_len(nCovariates)]),
                       labelMatrix, response-centre[nCovariates+1L])

    crossMat <- computeOneWayCrossMat(state)
    keep <- seq_len(nNew-1L)
    logEVec <- numeric(nNew-1L)

    for (i in keep) {
      crossMat <- crossMat+tcrossprod(rowMatrix[i, ])

      logEVec[i] <- suppressWarnings(computeIpdMaAncovaEValue(
        "crossMat"=crossMat, "nCovariates"=nCovariates, "parameter"=g,
        "sigma"=sigma)[["logEValue"]])
    }

    batchRows <- data.frame(
      "index"=nBefore+keep, "time"=NA_real_, "n1"=NA_real_, "n2"=NA_real_,
      "group"=groupIndex[keep], "logE"=logEVec, "logERelevance"=NA_real_,
      "lower"=NA_real_, "upper"=NA_real_)
  }

  ## The state and the analysis at the end of the batch ----
  #
  groupData <- lapply(seq_len(nGroups), function(k) {
    newRows[groupIndex==k, , drop=FALSE]
  })

  state <- addSaviStateData(state, groupData, "centre"=firstCentre)
  state <- recentreSaviState(state)

  finalAnalysis <- suppressWarnings(computeIpdMaAncovaEValue(
    "crossMat"=computeOneWayCrossMat(state), "nCovariates"=nCovariates,
    "parameter"=g, "sigma"=sigma))

  summaryNow <- computeSaviStateSummary(state)
  groupNames <- dimnames(state[["crossMat"]])[[3]]

  if (testName=="Anova") {
    estimate <- summaryNow[["mean"]]
    names(estimate) <- paste("mean in group", groupNames)
  } else {
    estimate <- finalAnalysis[["adjustedDifference"]]

    if (is.null(estimate))
      estimate <- rep(NA_real_, nGroups-1L)

    names(estimate) <- paste("adjusted mean difference", groupNames[-1L],
                             "minus", groupNames[1L])
  }

  nTotal <- sum(summaryNow[["n"]])

  batchRows <- rbind(batchRows, data.frame(
    "index"=nTotal, "time"=NA_real_, "n1"=NA_real_, "n2"=NA_real_,
    "group"=if (sequential) groupIndex[nNew] else NA_integer_,
    "logE"=finalAnalysis[["logEValue"]], "logERelevance"=NA_real_,
    "lower"=NA_real_, "upper"=NA_real_))

  state[["crossing"]] <- updateSaviCrossing(
    state[["crossing"]], "nTotal"=batchRows[["index"]],
    "logE"=batchRows[["logE"]], "alpha"=designObj[["alpha"]])

  ## Fill: Result ----
  #
  object[["n"]] <- stats::setNames(summaryNow[["n"]],
                                   paste0("n", seq_len(nGroups)))
  object[["eValue"]] <- finalAnalysis[["eValue"]]
  object[["logEValue"]] <- finalAnalysis[["logEValue"]]
  object[["estimate"]] <- estimate
  object[["state"]] <- state

  if (wantPaths)
    paths <- rbind(paths, batchRows)

  object <- setSaviTestPaths(object, paths)

  if (identical(object[["dataName"]], "no data yet"))
    object[["dataName"]] <- "data added with update()"

  return(object)
}

#' Helper function: Updates a one-way analysis with a data frame
#'
#' Builds the outcome, the groups and the covariates of the new rows with
#' the formula of the first call, and passes them to
#' \code{updateSaviOneWayNumeric}.
#'
#' @param object a 'saviTest' object of the anova or ancova.
#' @param data a data frame with the new rows.
#' @param sequential,wantPaths as in \code{\link{update.saviTest}}.
#'
#' @returns the updated 'saviTest' object.
#' @keywords internal
#'
#' @examples
#' dat <- data.frame(y=c(1.2, 0.4, 2.1, 1.9, 3.2, 2.8, 1.1, 2.5, 3.9),
#'                   g=factor(rep(c("a", "b", "c"), times=3)))
#' designObj <- designSaviAnova(deltaMin=0.5, K=3)
#' res <- saviAnovaOne(y ~ g, data=dat[1:6, ], designObj=designObj)
#' safestats:::updateSaviOneWay(res, data=dat[7:9, ])$eValue
updateSaviOneWay <- function(object, data, sequential=FALSE, wantPaths=TRUE) {
  settings <- object[["analysisSettings"]]

  if (is.null(object[["state"]]) || is.null(settings[["formula"]]))
    saviStop("The object has no state. Please run savi", object[["testName"]],
             "One() again with this version of the package, after which ",
             "update() can be used.")

  if (is.null(data))
    saviStop("For the anova and ancova the new rows are given as a data ",
             "frame: update(object, data=newRows).")

  data <- as.data.frame(data)

  modelFrame <- tryCatch(
    stats::model.frame(settings[["formula"]], "data"=data,
                       "xlev"=settings[["xlevels"]]),
    error=function(e) {
      saviStop("The new rows don't fit the formula of the first call: ",
               conditionMessage(e))
    })

  response <- as.numeric(stats::model.response(modelFrame))
  groupValues <- modelFrame[[settings[["group"]]]]
  groupIndex <- match(as.character(groupValues), settings[["groupLevels"]])

  if (anyNA(groupIndex))
    saviStop("The new rows have groups that the analysis does not have: ",
             paste(unique(as.character(groupValues)[is.na(groupIndex)]),
                   collapse=", "), ".")

  covariateLabels <- settings[["covariateLabels"]]

  covariateMatrix <- if (length(covariateLabels) > 0L && nrow(modelFrame) > 0L) {
    stats::model.matrix(stats::reformulate(covariateLabels, intercept=TRUE),
                        data=modelFrame)[, -1L, drop=FALSE]
  } else {
    matrix(0, nrow=nrow(modelFrame), ncol=length(settings[["covariateColumns"]]))
  }

  if (ncol(covariateMatrix) != length(settings[["covariateColumns"]]))
    saviStop("The covariates of the new rows don't match those of the first ",
             "call: ", paste(settings[["covariateColumns"]], collapse=", "), ".")

  updateSaviOneWayNumeric(object, "response"=response, "groupIndex"=groupIndex,
                          "covariateMatrix"=covariateMatrix,
                          "sequential"=sequential, "wantPaths"=wantPaths)
}

#' Correlation analysis from a state
#'
#' The z-test on the Fisher z-transform of a correlation, or of the
#' difference of the correlations of two groups, computed from a state with
#' the two variables x and y. This is the analysis that
#' \code{\link{saviIpdMa}} runs per site for correlations.
#'
#' @param state a 'saviState' object with two variables, and one or two
#' groups.
#' @param designObj a 'saviDesign' object of the z-test, see
#' \code{\link{designSaviZ}}, with the effect size on the Fisher z-scale.
#' @param nEffMin numeric > 0, the e-values are 1 as long as the effective
#' sample size is smaller than nEffMin. Default 2.
#'
#' @returns a list with n, the correlation(s) r, the effective sample size
#' nEff, the z-statistic, eValue and eRelevance (\code{NULL} without
#' relevance test). The e-values are 1 as long as a
#' group has fewer than 4 observations.
#' @export
#'
#' @examples
#' set.seed(1)
#' x <- rnorm(40)
#' y <- 0.5*x+rnorm(40)
#'
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="oneSample")
#'
#' state <- constructSaviState("Correlation", "oneSample", variables=c("x", "y"))
#' state <- addSaviStateData(state, list(cbind(x, y)[1:15, ]))
#' state <- addSaviStateData(state, list(cbind(x, y)[16:40, ]))
#'
#' computeCorrelationAnalysis(state, designObj)
#' cor(x, y)
computeCorrelationAnalysis <- function(state, designObj, nEffMin=2) {
  crossMat <- state[["crossMat"]]

  if (dim(crossMat)[1] != 3L)
    saviStop("The state should have the two variables x and y.")

  nGroups <- dim(crossMat)[3]
  relevanceTest <- isTRUE(designObj[["relevanceTest"]])

  # Note: n, and the sums, sums of squares and sum of products of x and y
  toSiteStats <- function(someMat) {
    c(someMat[1, 1], someMat[1, 2], someMat[2, 2], someMat[1, 3],
      someMat[3, 3], someMat[2, 3])
  }

  siteStats <- c(toSiteStats(crossMat[, , 1]),
                 if (nGroups==2L) toSiteStats(crossMat[, , 2]) else rep(0, 6))

  n <- crossMat[1, 1, ]
  r <- vapply(seq_len(nGroups), function(k) {
    if (n[k] < 2) NA_real_ else
      suppressWarnings(computeCorFromSums(toSiteStats(crossMat[, , k])))
  }, numeric(1))

  tempRes <- computeIpdMaSiteEValues(
    "siteStats"=siteStats, "designObj"=designObj, "analysisType"="correlation",
    "testType"=if (nGroups==2L) "twoSample" else "oneSample",
    "relevanceTest"=relevanceTest, "nEffMin"=nEffMin)

  if (is.null(tempRes))
    tempRes <- list("eValue"=1, "eRelevance"=if (relevanceTest) 1)

  # Note: The z-statistic on Fisher's scale, with n - 3 as sample size
  nNow <- n-3
  nEff <- if (nGroups==2L) nNow[1]*nNow[2]/(nNow[1]+nNow[2]) else nNow[1]
  hasData <- all(n >= 4) && !anyNA(r)
  zStat <- if (hasData)
    sqrt(nEff)*(atanh(r[1])-if (nGroups==2L) atanh(r[2]) else 0) else NA_real_

  list("n"=unname(n), "r"=r, "nEff"=if (all(n >= 4)) unname(nEff) else 0,
       "statistic"=unname(zStat), "eValue"=tempRes[["eValue"]],
       "eRelevance"=tempRes[["eRelevance"]])
}

# The sites of saviIpdMa as states -----

#' The state of a site of an individual participant data meta-analysis
#'
#' \code{\link{saviIpdMa}} keeps the sums of all sites in one matrix, which
#' keeps the analysis and its simulations fast. This function gives the sums
#' of one site as a 'saviState' object, the form that the tests use, see
#' \code{\link{constructSaviState}}. \code{convertSaviStateToSiteStats} goes
#' the other way.
#'
#' Available for the t-test, the z-test and correlations. The sites of an
#' analysis of (co)variance keep one cross-product matrix for all groups
#' together, from which the matrices per group can't be recovered.
#'
#' @param object a 'saviIpdMa' object.
#' @param site character string or integer, the site.
#'
#' @returns a 'saviState' object.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(c(40, 50), 0.5, nSites=2)
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=1e-6)
#'
#' state <- getSaviIpdMaSiteState(res, 1)
#' computeSaviStateSummary(state)
#'
#' # The e-value of the site from its state
#' summaryStats <- computeSaviStateSummary(state)
#' safestats:::computeTAnalysis(
#'   n1=summaryStats$n[1], n2=summaryStats$n[2],
#'   meanObs=summaryStats$mean[1]-summaryStats$mean[2],
#'   ss1=summaryStats$ss[1], ss2=summaryStats$ss[2], designObj=designObj,
#'   settings=list(nuMin=3))$eValue
#' exp(res$logEValues[1])
getSaviIpdMaSiteState <- function(object, site) {
  if (!inherits(object, "saviIpdMa") || is.null(object[["state"]]))
    saviStop("object should be a 'saviIpdMa' object of this version of the ",
             "package.")

  state <- object[["state"]]
  settings <- object[["settings"]]
  analysisType <- settings[["analysisType"]]

  if (analysisType=="ancova")
    saviStop("The sites of an analysis of (co)variance keep one cross-product ",
             "matrix for all groups together, see object$state$crossList.")

  siteIndex <- if (is.character(site)) match(site, state[["sites"]]) else
    as.integer(site)

  if (length(siteIndex) != 1 || is.na(siteIndex) || siteIndex < 1 ||
      siteIndex > length(state[["sites"]]))
    saviStop("site should be one of the sites of the analysis: ",
             paste(state[["sites"]], collapse=", "), ".")

  hasTwoGroups <- settings[["testType"]]=="twoSample" ||
    !is.null(state[["strataLevels"]])

  convertSiteStatsToSaviState(
    "siteStats"=state[["statsMat"]][siteIndex, ],
    "centreX"=state[["centreX"]][siteIndex],
    "centreY"=state[["centreY"]][siteIndex],
    "testName"=switch(analysisType, "t"="T-Test", "z"="Z-Test",
                      "correlation"="Correlation"),
    "testType"=if (hasTwoGroups) "twoSample" else
      if (settings[["testType"]]=="paired") "paired" else "oneSample",
    "isCorrelation"=analysisType=="correlation")
}

#' @describeIn getSaviIpdMaSiteState From the sums of a site to a state.
#'
#' @param siteStats numeric vector of length 12: per group the number of
#' observations, and the sums, sums of squares and sum of products of the
#' centred variables, as in a row of \code{object$state$statsMat}.
#' @param centreX,centreY the values at which the variables are centred.
#' @param testName,testType the name and the type of the test of the state.
#' @param isCorrelation logical, whether the state has the two variables x
#' and y.
#' @export
convertSiteStatsToSaviState <- function(siteStats, centreX=0, centreY=NA,
                                        testName="T-Test",
                                        testType=c("oneSample", "paired", "twoSample"),
                                        isCorrelation=FALSE) {
  testType <- match.arg(testType)
  siteStats <- unname(siteStats)

  if (length(siteStats) != 12)
    saviStop("siteStats should have 12 entries.")

  result <- constructSaviState(
    testName, testType,
    "variables"=if (isCorrelation) c("x", "y") else "outcome")

  toMatrix <- function(someStats) {
    if (!isCorrelation)
      return(matrix(c(someStats[1], someStats[2], someStats[2], someStats[3]),
                    nrow=2))

    matrix(c(someStats[1], someStats[2], someStats[4],
             someStats[2], someStats[3], someStats[6],
             someStats[4], someStats[6], someStats[5]), nrow=3)
  }

  result[["crossMat"]][, , 1] <- toMatrix(siteStats[1:6])

  if (testType=="twoSample")
    result[["crossMat"]][, , 2] <- toMatrix(siteStats[7:12])

  if (sum(result[["crossMat"]][1, 1, ]) > 0) {
    result[["centre"]] <- stats::setNames(
      if (isCorrelation) c(centreX, centreY) else centreX,
      result[["variables"]])
    result[["nBatches"]] <- 1L
  }

  return(result)
}

#' @describeIn getSaviIpdMaSiteState From a state to the sums of a site: a
#' list with siteStats, centreX and centreY.
#'
#' @param state a 'saviState' object with the outcome, or the variables x
#' and y, and one or two groups.
#' @export
convertSaviStateToSiteStats <- function(state) {
  crossMat <- state[["crossMat"]]
  nDim <- dim(crossMat)[1]

  if (!(nDim %in% 2:3) || dim(crossMat)[3] > 2)
    saviStop("The state should have one or two variables, and one or two groups.")

  fromMatrix <- function(someMat) {
    if (nDim==2)
      return(c(someMat[1, 1], someMat[1, 2], someMat[2, 2], 0, 0, 0))

    c(someMat[1, 1], someMat[1, 2], someMat[2, 2], someMat[1, 3],
      someMat[3, 3], someMat[2, 3])
  }

  siteStats <- c(fromMatrix(crossMat[, , 1]),
                 if (dim(crossMat)[3]==2) fromMatrix(crossMat[, , 2]) else rep(0, 6))
  names(siteStats) <- c("n1", "sx1", "sxx1", "sy1", "syy1", "sxy1",
                        "n2", "sx2", "sxx2", "sy2", "syy2", "sxy2")

  centre <- state[["centre"]]

  list("siteStats"=siteStats,
       "centreX"=if (is.null(centre)) NA_real_ else unname(centre[1]),
       "centreY"=if (nDim==3 && !is.null(centre)) unname(centre[2]) else NA_real_)
}
