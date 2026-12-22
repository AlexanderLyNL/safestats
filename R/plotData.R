# What the plots show, computed apart from how it is drawn -----

#' What a plot of a 'saviDesign' object shows, as data
#'
#' Computes everything that \code{\link{plot.saviDesign}} and
#' \code{\link{ggplotSaviDesign}} draw, without drawing: the histogram of the
#' stopping times, the simulated sample paths that are shown with their
#' outcome, the thresholds, the quantiles of the stopping times and the
#' percentages of the legend. Both plot functions draw from this result, and
#' other front ends (such as a JASP module) can use it to make their own
#' figure.
#'
#' @inheritParams plot.saviDesign
#' @param plotSetup optional, the result of
#' \code{\link{computeSaviDesignPlotSetup}} if already computed.
#'
#' @return \code{NULL} if the design has no simulations to plot, or if
#' numSamplePaths is negative. Otherwise a list with the element \code{type}.
#'
#' For \code{type="histogram"} (numSamplePaths = 0): \code{histData} (data
#' frame with xmin, xmax and density per bin), \code{stopHist} (the histogram
#' object), \code{breaksArgument}, and \code{lastIndex}, \code{lastBottom}
#' and \code{lastTop}, which describe the part of the last bin that consists
#' of experiments that did not stop.
#'
#' For \code{type="paths"}: \code{histRects} (data frame with xmin, xmax,
#' ymin, ymax and outcome of the stacked histogram above the threshold),
#' \code{pathData} (data frame with n, logEvidence, path and outcome),
#' \code{endPointData} (data frame with n, logEvidence, path and outcome of
#' the paths that crossed a threshold), \code{alphaFactor} (the opacity of
#' the paths per outcome), \code{counts} (number of experiments per outcome),
#' \code{legendOutcomes} and \code{legendLabels}, \code{thresholds},
#' \code{wantQuantiles}, \code{quants}, \code{quantileNames} and
#' \code{quantFut}, \code{ylim}, \code{histScale}, \code{textHeightQuant} and
#' \code{breaks}. The outcome of an experiment is "alt" (null rejected),
#' "fut" (relevance rejected) or "not" (not stopped).
#'
#' In both cases the list also contains \code{setup}, the result of
#' \code{\link{computeSaviDesignPlotSetup}}, and \code{labels}.
#' @export
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.7, power=0.8, nSim=30, seed=1,
#'                          pb=FALSE)
#' plotData <- computeSaviDesignPlotData(designObj)
#' plotData$counts
#' head(plotData$pathData)
computeSaviDesignPlotData <- function(
    x, numSamplePaths=100, breaks=NULL, maxNBins=40, ylim=NULL,
    wantQuantiles=NULL, wantNotStoppedHist=FALSE,
    wantNotStoppedSamplePaths=TRUE, histFewestAtTop=TRUE,
    wantStepLines=FALSE, plotSetup=NULL) {
  if (is.null(plotSetup))
    plotSetup <- computeSaviDesignPlotSetup(x)

  if (is.null(plotSetup) || numSamplePaths < 0)
    return(NULL)

  x <- plotSetup[["x"]]
  alpha <- plotSetup[["alpha"]]
  nPlanBatch <- plotSetup[["nPlanBatch"]]
  breakVector <- plotSetup[["breakVector"]]
  stoppingTimes <- plotSetup[["stoppingTimes"]]

  result <- list("setup"=plotSetup, "labels"=getSaviLabels(x))

  ## Histogram of the stopping times only -----
  if (numSamplePaths==0) {
    maxStoppingTimes <- max(stoppingTimes)
    minStoppingTimes <- min(stoppingTimes)

    if (is.null(breaks)) {
      breaks <- if (maxStoppingTimes-minStoppingTimes+1 > maxNBins)
        maxNBins
      else
        (minStoppingTimes-1):nPlanBatch
    }

    stopHist <- graphics::hist(stoppingTimes, breaks=breaks, plot=FALSE)
    histBreaks <- stopHist[["breaks"]]
    lastIndex <- length(stopHist[["counts"]])

    # The last bin: the experiments that did reject are at the bottom
    if (maxStoppingTimes-minStoppingTimes > maxNBins) {
      firstPassageTimes <- stoppingTimes[!breakVector]
      fptHist <- graphics::hist(firstPassageTimes, breaks=histBreaks,
                                plot=FALSE)
      lastBottom <- fptHist[["density"]][lastIndex]
    } else {
      rejectedAtNBatch <- stopHist[["counts"]][lastIndex]-sum(breakVector)
      totalCount <- sum(stopHist[["counts"]])
      lastBottom <- rejectedAtNBatch/totalCount
    }

    result[["type"]] <- "histogram"
    result[["breaksArgument"]] <- breaks
    result[["stopHist"]] <- stopHist
    result[["histData"]] <- data.frame(
      "xmin"=histBreaks[-(lastIndex+1)], "xmax"=histBreaks[-1],
      "density"=stopHist[["density"]])
    result[["lastIndex"]] <- lastIndex
    result[["lastBottom"]] <- lastBottom
    result[["lastTop"]] <- stopHist[["density"]][lastIndex]
    return(result)
  }

  ## Sample paths with the histogram on top -----
  alphaRelevance <- NULL
  relevanceTestSim <- x[["relevanceTestSim"]]
  relevanceTest <- isTRUE(x[["relevanceTest"]])

  fptAll <- stoppingTimes

  indexStopAlt <- Matrix::which(breakVector==0)
  indexStopFut <- Matrix::which(breakVector==-1)
  indexStopNot <- Matrix::which(breakVector==1)

  nAlt <- length(indexStopAlt)
  nFut <- length(indexStopFut)
  nNotStopped <- length(indexStopNot)
  nAll <- length(stoppingTimes)

  fptAlt <- stoppingTimes[indexStopAlt]
  fptNot <- stoppingTimes[indexStopNot]
  fptFut <- NULL

  if (relevanceTest) {
    fptFut <- as.integer(relevanceTestSim[["stoppingTimes"]][indexStopFut])
    alphaRelevance <- relevanceTestSim[["alpha"]]
    fptAll[indexStopFut] <- fptFut
  }

  breaksMin <- min(fptAll)
  nMax <- min(nPlanBatch, max(fptAll))

  if (is.null(breaks)) {
    breaks <- if (nMax-breaksMin+1 > maxNBins) {
      seq(breaksMin-1, nMax, length=maxNBins)
    } else {
      (breaksMin-1):nMax
    }
  }

  emptyHist <- list(counts=rep(0, length=length(breaks)-1))

  histAlt <- if (nAlt > 0)
    graphics::hist(fptAlt, plot=FALSE, breaks=breaks) else emptyHist
  histFut <- if (relevanceTest && nFut > 0)
    graphics::hist(fptFut, plot=FALSE, breaks=breaks) else emptyHist
  histNot <- if (isTRUE(wantNotStoppedHist) && nNotStopped > 0)
    graphics::hist(fptNot, plot=FALSE, breaks=breaks) else emptyHist

  nHistTotal <- sum(histAlt[["counts"]], histFut[["counts"]],
                    histNot[["counts"]])

  if (!is.null(histAlt[["breaks"]]))
    breaks <- histAlt[["breaks"]]

  yMaxHist <- max(histAlt[["counts"]], histFut[["counts"]])/nHistTotal

  yMin <- -1*log(3/(2*alpha))

  if (relevanceTest)
    yMin <- min(c(yMin, -1*log(3/(2*alphaRelevance))))

  if (is.null(ylim))
    ylim <- c(yMin, 2.75*log(1/alpha))

  # The histogram is drawn above the threshold 1/alpha, scaled to the room
  histScale <- 0.8*(ylim[2]+log(alpha))/yMaxHist
  textHeightQuant <- (ylim[2]+log(alpha))+log(1/alpha)

  outcomes <- c("alt", "fut", "not")

  histOrder <- if (nAlt >= nFut) c(2, 1, 3) else 1:3

  if (histFewestAtTop)
    histOrder <- if (nAlt >= nFut) 1:3 else c(2, 1, 3)

  countMat <- rbind(histAlt[["counts"]], histFut[["counts"]],
                    histNot[["counts"]])[histOrder, , drop=FALSE]
  cumsumCountMat <- apply(countMat, 2, cumsum)
  heightLowerMat <- rbind(0, cumsumCountMat[-3, , drop=FALSE])/nHistTotal
  heightUpperMat <- cumsumCountMat/nHistTotal

  histRects <- vector("list", 3)

  for (i in 1:3) {
    tempIndex <- which(countMat[i, ]!=0)

    if (length(tempIndex)==0)
      next()

    histRects[[i]] <- data.frame(
      "xmin"=breaks[tempIndex]+0.5,
      "xmax"=breaks[tempIndex+1]+0.5,
      "ymin"=histScale*heightLowerMat[i, tempIndex] + log(1/alpha),
      "ymax"=histScale*heightUpperMat[i, tempIndex] + log(1/alpha),
      "outcome"=outcomes[histOrder[i]])
  }

  histRects <- do.call(rbind, histRects)

  ### Which paths are shown -----
  stoppedPaths <- x[["samplePaths"]]

  if (relevanceTest)
    stoppedPaths[indexStopFut, ] <-
      relevanceTestSim[["samplePaths"]][indexStopFut, ]

  # Note: The outcomes are shown in proportion to how often they occur.
  # ceil() rounds off representation error first, e.g., 29.000000000000004
  nLinesNot <- if (isFALSE(wantNotStoppedSamplePaths)) 0 else
    min(ceil(nNotStopped/nAll*numSamplePaths), nNotStopped)

  if (nAlt >= nFut) {
    nLinesFut <- min(ceil(nFut/nAll*numSamplePaths), nFut)
    nLinesAlt <- max(min(numSamplePaths-nLinesFut-nLinesNot, nAlt), 0)
  } else {
    nLinesAlt <- min(ceil(nAlt/nAll*numSamplePaths), nAlt)
    nLinesFut <- max(min(numSamplePaths-nLinesAlt-nLinesNot, nFut), 0)
  }

  linesOrder <- order(c(nAlt, nFut, nNotStopped), decreasing=TRUE)
  nLinesToPlot <- c(nLinesAlt, nLinesFut, nLinesNot)[linesOrder]
  lastPoints <- c(1/alpha, if (relevanceTest) alphaRelevance else NA,
                  NA)[linesOrder]
  lineIndexes <- list(indexStopAlt, indexStopFut, indexStopNot)[linesOrder]

  alphaFactor <- stats::setNames(rep(1, 3), outcomes)
  pathData <- list()
  endPointData <- list()

  for (i in 1:3) {
    someNLinesToPlot <- nLinesToPlot[i]

    if (someNLinesToPlot==0)
      next()

    someLastPoint <- lastPoints[i]
    someIndexSet <- lineIndexes[[i]]
    someOutcome <- outcomes[linesOrder[i]]

    # The more paths of an outcome, the more transparent each of them
    alphaFactor[someOutcome] <- max(1-someNLinesToPlot/sum(nLinesToPlot), 0.25)

    for (j in 1:someNLinesToPlot) {
      stoppedTime <- fptAll[someIndexSet[j]]
      evidenceLine <- stoppedPaths[someIndexSet[j], 1:stoppedTime]

      # A path that stopped ends exactly at its threshold
      if (!is.na(someLastPoint))
        evidenceLine[stoppedTime] <- someLastPoint

      if (isTRUE(wantStepLines)) {
        xLine <- c(0, rep(1:stoppedTime, each=2))
        yLine <- c(0, 0, rep(log(evidenceLine), each=2))
        yLine <- yLine[-length(yLine)]
      } else {
        xLine <- 0:stoppedTime
        yLine <- c(0, log(evidenceLine))
      }

      pathId <- length(pathData)+1
      pathData[[pathId]] <- data.frame("n"=xLine, "logEvidence"=yLine,
                                       "path"=pathId, "outcome"=someOutcome)

      if (!is.na(someLastPoint))
        endPointData[[pathId]] <- data.frame(
          "n"=stoppedTime, "logEvidence"=log(someLastPoint), "path"=pathId,
          "outcome"=someOutcome)
    }
  }

  pathData <- do.call(rbind, pathData)
  endPointData <- do.call(rbind, endPointData)

  ### Quantiles of the stopping times -----
  quants <- quantileNames <- quantFut <- NULL

  if (is.null(wantQuantiles) && !is.null(x[["power"]]))
    wantQuantiles <- x[["power"]]

  if (!is.null(wantQuantiles) && !isFALSE(wantQuantiles)) {
    badQuantileIndeces <- which(wantQuantiles > nAlt/nAll)

    if (length(badQuantileIndeces) >= 1) {
      warning(paste0("The requested quantile(s) ", wantQuantiles[badQuantileIndeces], " cannot be displayed. Max power in this simulation run: ", nAlt/nAll))
      wantQuantiles <- wantQuantiles[-badQuantileIndeces]
    }

    quants <- unname(round(stats::quantile(stoppingTimes, wantQuantiles), 2))
    quantileNames <- round(wantQuantiles*100, 2)

    if (relevanceTest)
      quantFut <- vapply(
        quants, function(q) round(sum(fptFut <= q)/nAll*100, 2), numeric(1))
  }

  if (relevanceTest) {
    legendOutcomes <- outcomes
    legendLabels <- c(
      paste0("Alternative: ", round(nAlt/nAll*100, 1), "%"),
      paste0("Inferior effect: ", round(nFut/nAll*100, 1), "%"),
      paste0("No decision: ", round(nNotStopped/nAll*100, 1), "%"))
  } else {
    legendOutcomes <- c("alt", "not")
    legendLabels <- c(
      paste0("Alternative: ", round(nAlt/nAll*100, 1), "%"),
      paste0("No rejection: ", round(nNotStopped/nAll*100, 1), "%"))
  }

  result[["type"]] <- "paths"
  result[["relevanceTest"]] <- relevanceTest
  result[["alphaRelevance"]] <- alphaRelevance
  result[["thresholds"]] <- c(
    "relevance"=if (relevanceTest) log(alphaRelevance) else NA,
    "one"=0, "effect"=log(1/alpha))
  result[["counts"]] <- c("alt"=nAlt, "fut"=nFut, "not"=nNotStopped,
                          "all"=nAll)
  result[["breaks"]] <- breaks
  result[["ylim"]] <- ylim
  result[["histScale"]] <- histScale
  result[["textHeightQuant"]] <- textHeightQuant
  result[["histRects"]] <- histRects
  result[["pathData"]] <- pathData
  result[["endPointData"]] <- endPointData
  result[["alphaFactor"]] <- alphaFactor
  result[["legendOutcomes"]] <- legendOutcomes
  result[["legendLabels"]] <- legendLabels
  result[["wantQuantiles"]] <- wantQuantiles
  result[["quants"]] <- quants
  result[["quantileNames"]] <- quantileNames
  result[["quantFut"]] <- quantFut

  return(result)
}

#' What a plot of a 'saviTest' object shows, as data
#'
#' Computes everything that \code{\link{plot.saviTest}} and
#' \code{\link{ggplotSaviTest}} draw, without drawing: the e-values (and
#' e-relevance values) or the confidence sequence against the index of the
#' analysis, the thresholds, the default scale and limits, and which of the
#' two paths led to a conclusion. Both plot functions draw from this result.
#'
#' @inheritParams plot.saviTest
#' @param plotType either "eValue" (the paths of the e-values), "confSeq"
#' (the confidence sequence), or "setup" (only what the two have in common).
#'
#' @return \code{NULL}, with a warning, if there is nothing to plot.
#' Otherwise a list with \code{type}, \code{xVec} (the index of the analyses:
#' n1, or n1 + n2 if the order of arrival was followed), \code{eValueVec},
#' \code{eRelevanceVec}, \code{relevanceTest}, \code{alpha},
#' \code{alphaRelevance}, \code{isTotalScale}, \code{wantAllocation},
#' \code{groupOrder}, \code{runningIntersection} and \code{labels}.
#'
#' For "confSeq" also \code{lowerLine} and \code{upperLine} (finite, with the
#' running intersection applied if asked for), \code{minBound},
#' \code{maxBound}, \code{maxX}, \code{h0} and \code{isLogrank}.
#'
#' For "eValue" the vectors are without the analyses with an infinite
#' e-value, and there are also \code{minEValue}, \code{maxEValue},
#' \code{logScaleDefault}, \code{minY} (for a log scale), \code{maxY},
#' \code{maxX}, and the logicals \code{crossedE}, \code{crossedRelevance},
#' \code{subdueE} and \code{subdueRelevance}: a path is subdued (drawn thin
#' and dashed) if only the other one crossed its threshold.
#' @export
#'
#' @examples
#' set.seed(1)
#' res <- saviTTest(rnorm(20, mean=0.5), rnorm(25), deltaMin=0.5)
#' plotData <- computeSaviTestPlotData(res)
#' plotData$crossedE
computeSaviTestPlotData <- function(
    x, plotType=c("eValue", "confSeq", "setup"), wantRelevance=NULL,
    runningIntersection=NULL, wantAllocation=NULL) {
  plotType <- match.arg(plotType)

  eValueVec <- x[["eValueVec"]]
  eRelevanceVec <- x[["eRelevanceVec"]]

  n1Vec <- x[["n1Vec"]]

  # Note: Two-sample tests that follow the order of arrival are indexed by
  # the total number of observations, objects of earlier versions by n1
  groupOrder <- x[["groupOrder"]]
  isTotalScale <- !is.null(groupOrder) && !is.null(x[["nVec"]])

  if (isTotalScale)
    n1Vec <- x[["nVec"]]

  if (is.null(wantAllocation))
    wantAllocation <- isTotalScale

  wantAllocation <- isTRUE(wantAllocation) && isTotalScale

  designObj <- x[["designObj"]]

  if (is.null(runningIntersection)) {
    runningIntersection <- designObj[["runningIntersection"]]

    if (is.null(runningIntersection))
      runningIntersection <- FALSE
  }

  relevanceTest <- FALSE
  alphaRelevance <- NULL

  if ((is.null(wantRelevance) || isTRUE(wantRelevance)) && isTRUE(designObj[["relevanceTest"]]) && !is.null(eRelevanceVec)) {
    relevanceTest <- TRUE
    alphaRelevance <- designObj[["relevanceTestSim"]][["alpha"]]
  }

  if (is.null(n1Vec) || is.null(eValueVec)) {
    warning("Can't plot. No sequential analysis.")
    return(NULL)
  }

  alpha <- designObj[["alpha"]]

  result <- list(
    "type"=plotType, "xVec"=n1Vec, "eValueVec"=eValueVec,
    "eRelevanceVec"=eRelevanceVec, "relevanceTest"=relevanceTest,
    "alpha"=alpha, "alphaRelevance"=alphaRelevance,
    "isTotalScale"=isTotalScale, "wantAllocation"=wantAllocation,
    "groupOrder"=groupOrder, "runningIntersection"=runningIntersection,
    "labels"=getSaviLabels(x))

  if (plotType=="setup")
    return(result)

  ## Confidence sequence -----
  if (plotType=="confSeq") {
    confSeqMatrix <- x[["confSeqMatrix"]]

    if (is.null(confSeqMatrix)) {
      warning("Can't plot. No confidence sequence available for this test.")
      return(NULL)
    }

    upperLine <- confSeqMatrix[, 2]
    lowerLine <- confSeqMatrix[, 1]

    # Note: The hazard ratio is shown on a log scale, which can't show a
    # lower bound of zero
    isLogrank <- identical(x[["testName"]], "Logrank")

    if (isLogrank) {
      positiveLower <- lowerLine[is.finite(lowerLine) & lowerLine > 0]

      if (length(positiveLower) > 0)
        lowerLine[!is.na(lowerLine) & lowerLine <= 0] <- min(positiveLower)/2
    }

    upperLineFinite <- upperLine[is.finite(upperLine)]
    lowerLineFinite <- lowerLine[is.finite(lowerLine)]

    maxBound <- max(upperLineFinite, na.rm=TRUE)
    minBound <- min(lowerLineFinite, na.rm=TRUE)

    # Infinite bounds are drawn beyond the limits of the plot
    if (maxBound > 0)
      upperLine[is.infinite(upperLine)] <- 2*maxBound
    else if (maxBound <= 0)
      upperLine[is.infinite(upperLine)] <- 1/2*maxBound

    if (minBound > 0)
      lowerLine[is.infinite(lowerLine)] <- 1/2*minBound
    else if (minBound <= 0)
      lowerLine[is.infinite(lowerLine)] <- 2*minBound

    if (runningIntersection) {
      upperLine <- makeRunningIntersection(upperLine)
      lowerLine <- makeRunningIntersection(lowerLine, upper=FALSE)
    }

    result[["lowerLine"]] <- lowerLine
    result[["upperLine"]] <- upperLine
    result[["minBound"]] <- minBound
    result[["maxBound"]] <- maxBound
    result[["maxX"]] <- max(n1Vec, na.rm=TRUE)
    result[["h0"]] <- designObj[["h0"]]
    result[["isLogrank"]] <- isLogrank
    return(result)
  }

  ## E-values -----
  nInfinite <- sum(is.infinite(eValueVec))

  if (relevanceTest)
    nInfinite <- nInfinite+sum(is.infinite(eRelevanceVec))

  if (nInfinite >= 1) {
    warning("Overflow: E-values infinite, removed for plotting")
    finiteIndex <- which(is.finite(eValueVec))

    if (relevanceTest) {
      finiteIndex <- intersect(finiteIndex, which(is.finite(eRelevanceVec)))
      eRelevanceVec <- eRelevanceVec[finiteIndex]
    }

    eValueVec <- eValueVec[finiteIndex]
    n1Vec <- n1Vec[finiteIndex]
  }

  maxEValue <- max(eValueVec, na.rm=TRUE)
  minEValue <- min(eValueVec, na.rm=TRUE)

  if (relevanceTest) {
    maxEValue <- max(eRelevanceVec, maxEValue, na.rm=TRUE)
    minEValue <- min(eRelevanceVec, minEValue, na.rm=TRUE)
  }

  if (minEValue <= .Machine[["double.xmin"]])
    minEValue <- 1e-300

  if (maxEValue >= .Machine[["double.xmax"]])
    maxEValue <- 1e300

  # A log scale if the e-values span much more than the threshold, or if the
  # evidence is mainly against the alternative
  rangeEValue <- maxEValue-minEValue
  logScaleDefault <- if (rangeEValue/(1/alpha-1) > 5) TRUE else FALSE

  if (abs(log(minEValue)) > abs(log(maxEValue)))
    logScaleDefault <- TRUE

  minY <- minEValue

  if (relevanceTest)
    minY <- min(minY, alphaRelevance)

  crossedE <- any(eValueVec >= 1/alpha, na.rm=TRUE)
  crossedRelevance <- relevanceTest &&
    any(eRelevanceVec <= alphaRelevance, na.rm=TRUE)

  result[["xVec"]] <- n1Vec
  result[["eValueVec"]] <- eValueVec
  result[["eRelevanceVec"]] <- eRelevanceVec
  result[["minEValue"]] <- minEValue
  result[["maxEValue"]] <- maxEValue
  result[["logScaleDefault"]] <- logScaleDefault
  result[["minY"]] <- minY
  result[["maxY"]] <- ceil(max(maxEValue, 1/alpha))
  result[["maxX"]] <- n1Vec[length(n1Vec)]
  result[["crossedE"]] <- crossedE
  result[["crossedRelevance"]] <- crossedRelevance
  result[["subdueE"]] <- crossedRelevance && !crossedE
  result[["subdueRelevance"]] <- relevanceTest && crossedE && !crossedRelevance

  return(result)
}
