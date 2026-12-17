# Shared plotting code of the savi meta-analyses
#
# plot.saviIpdMa() and plot.saviMa() (which also plots objects of class
# "saviNma") describe what is to be shown as a list of panels, and
# plotSaviMetaPanels() draws them. Hence, the look of these plots is defined
# in one place: the drawing code below and the style of saviMetaPlotStyle().

#' Style of the Plots of the Savi Meta-Analyses
#'
#' Sets the style shared by \code{\link{plot.saviIpdMa}()} and
#' \code{\link{plot.saviMa}()}, which also plots the result of
#' \code{\link{saviNma}()}. The style can be given to a single plot with its
#' argument \code{style}, or set for all these plots at once with
#' \code{options(safestats.plotStyle=saviPlotStyle(...))}.
#'
#' \code{saviPlotStyle()} is the same function under a general name: the
#' style is shared by the plots of the meta-analyses and by the plots of
#' 'saviTest' and 'saviDesign' objects, of which it sets the colours. The
#' option \code{safestats.metaPlotStyle} is still honoured.
#'
#' In these plots the colour of a path shows its outcome: a path that does
#' not reach its threshold has the continue colour, an e-value that reaches
#' its threshold the over colour, and an e-relevance value that falls to its
#' threshold the under colour.
#'
#' @param overColour colour of the e-values of the units (sites or studies)
#' that reach their threshold, and of the region in which the null is
#' rejected.
#' @param overColourBorder colour of a meta e-value that reaches its
#' threshold, and of the squares that mark where an e-value does so.
#' @param underColour colour of the e-relevance values of the units that fall
#' to their threshold, and of the region of no relevance.
#' @param underColourBorder colour of a meta e-relevance value that falls to
#' its threshold, and of the squares that mark where this happens.
#' @param continueColour colour of the units that do not reach their
#' threshold.
#' @param continueColourBorder colour of a meta path that does not reach its
#' threshold.
#' @param gridColour colour of the horizontal grid lines.
#' @param nullColour colour of the dashed line at e-value 1.
#' @param unitThresholdColour colour of the dotted threshold of the units.
#' @param labelColour colour of the names of the units that do not reach
#' their threshold.
#' @param regionAlpha numeric between 0 and 1, the opacity of the shaded
#' region in which the meta-analysis leads to a conclusion.
#' @param metaLwdFactor numeric, the line width of the meta path relative to
#' \code{lwd}.
#' @param unitLwdFactor numeric, the line width of the units that do not
#' reach their threshold relative to \code{lwd}.
#' @param metaPointCexFactor,unitPointCexFactor numerics, the sizes of the
#' squares of the meta path and of the units.
#' @param labelCexFactor numeric, the size of the names of the units relative
#' to that of the legend.
#' @param maxUnitsAsLines integer, with more units than this their paths are
#' summarised by a band, and only the units that reach their threshold are
#' shown as lines with their names.
#'
#' @return a list of class 'saviMetaPlotStyle'.
#' @export
#'
#' @examples
#' # Grey instead of green for the paths that do not reach a threshold
#' someStyle <- saviMetaPlotStyle(continueColour="grey70",
#'                                continueColourBorder="grey30")
#'
#' set.seed(1)
#' dat <- generateIpdData(100, 1, nSites=3)
#' designObj <- designSaviT(0.7, relevanceTest=TRUE, testType="twoSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.02)
#' plot(res, style=someStyle)
#'
#' # For all plots of meta-analyses in this session
#' oldOptions <- options(safestats.metaPlotStyle=someStyle)
#' plot(res)
#' options(oldOptions)
saviMetaPlotStyle <- function(
    overColour="#8FC6E3", overColourBorder="#1F78B4E6",
    underColour="#E7A72199", underColourBorder="#BD8E17FF",
    continueColour="#8CA252E6", continueColourBorder="#637939E6",
    gridColour="grey93", nullColour="darkgrey",
    unitThresholdColour="grey40", labelColour="grey35",
    regionAlpha=0.25, metaLwdFactor=2, unitLwdFactor=0.6,
    metaPointCexFactor=1.6, unitPointCexFactor=1.1,
    labelCexFactor=0.65, maxUnitsAsLines=12L) {

  result <- list(
    "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder,
    "gridColour"=gridColour, "nullColour"=nullColour,
    "unitThresholdColour"=unitThresholdColour, "labelColour"=labelColour,
    "regionAlpha"=regionAlpha, "metaLwdFactor"=metaLwdFactor,
    "unitLwdFactor"=unitLwdFactor,
    "metaPointCexFactor"=metaPointCexFactor,
    "unitPointCexFactor"=unitPointCexFactor,
    "labelCexFactor"=labelCexFactor, "maxUnitsAsLines"=maxUnitsAsLines)

  class(result) <- "saviMetaPlotStyle"
  return(result)
}

#' @rdname saviMetaPlotStyle
#' @param ... for \code{saviPlotStyle()}: the arguments of
#' \code{saviMetaPlotStyle()}.
#' @export
saviPlotStyle <- function(...) {
  saviMetaPlotStyle(...)
}

#' Helper function: the style of a plot of a savi meta-analysis
#'
#' The style given to the plot, otherwise that of
#' \code{getOption("safestats.metaPlotStyle")}, otherwise the default of
#' \code{\link{saviMetaPlotStyle}()}. Colours given directly to the plot
#' function take precedence.
#'
#' @param style a list as returned by \code{\link{saviMetaPlotStyle}()}, or
#' \code{NULL}.
#' @param ... named items that replace those of the style, items that are
#' \code{NULL} are ignored.
#'
#' @return a list of class 'saviMetaPlotStyle'.
#' @keywords internal
resolveSaviMetaPlotStyle <- function(style=NULL, ...) {
  result <- saviMetaPlotStyle()

  for (someStyle in list(getOption("safestats.metaPlotStyle"),
                         getOption("safestats.plotStyle"), style)) {
    if (is.null(someStyle))
      next()

    if (!is.list(someStyle))
      saviStop("style should be a list as returned by saviMetaPlotStyle()")

    knownNames <- intersect(names(someStyle), names(result))
    result[knownNames] <- someStyle[knownNames]
  }

  overrides <- Filter(Negate(is.null), list(...))
  result[names(overrides)] <- overrides

  return(result)
}

#' Helper function: the log argument of the plots of the savi meta-analyses
#'
#' @param log a character string as in \code{\link[graphics]{plot.default}()}.
#'
#' @return a list with the logicals logX and logY.
#' @keywords internal
checkSaviMetaPlotLog <- function(log) {
  if (!is.character(log) || length(log) != 1L ||
      !(log %in% c("", "x", "y", "xy", "yx")))
    saviStop('log should be one of "", "x", "y", "xy" or "yx", as in plot.default()')

  list("logX"=grepl("x", log, fixed=TRUE), "logY"=grepl("y", log, fixed=TRUE))
}

#' Helper function: log e-values to e-values within the range of the machine
#'
#' @param logValues numeric vector of log e-values.
#'
#' @return numeric vector of e-values between 1e-300 and 1e300.
#' @keywords internal
logEToPlotValue <- function(logValues) {
  exp(pmin(pmax(logValues, log(1e-300)), log(1e300)))
}

#' Helper function: draws the panels of a plot of a savi meta-analysis
#'
#' Draws one panel per item of \code{panels}, below each other. A panel shows
#' the path of a meta e-value, or of a meta e-relevance value, with its
#' threshold, and the units (sites or studies) that it combines.
#'
#' @inheritParams plot.saviIpdMa
#' @param panels a list of panels. A panel is a list with the items
#' \describe{
#'   \item{metaX, metaY}{the path of the meta-analysis as e-values: after
#'   the i-th value of metaX participants it equals the i-th value of metaY.
#'   It is drawn as a step function that starts at 1.}
#'   \item{units}{a list with per unit a list with the items name, x and y.
#'   With unitType "paths" x and y are a path as for the meta-analysis, with
#'   "points" a single point.}
#'   \item{unitType}{"paths" or "points".}
#'   \item{metaThreshold, unitThreshold}{the thresholds as e-values.
#'   unitThreshold can be \code{NULL}.}
#'   \item{upper}{logical, \code{TRUE} if a conclusion follows from reaching
#'   the threshold from below (e-value), \code{FALSE} if from above
#'   (e-relevance value).}
#'   \item{metaValue}{the final value shown in the legend.}
#'   \item{ylab, metaName, thresholdName, conclusionLabel, unitWord}{character
#'   strings for the axis, the legend, and the labels of the thresholds.}
#' }
#' @param xEnd numeric, the horizontal position at which the paths end.
#' @param unitDisplay "auto", "lines", "band" or "none": how units of type
#' "paths" are shown.
#' @param afterPanels either \code{NULL} or a function without arguments
#' that is called after the last panel is drawn, to add to that panel.
#' @param wantUnitThresholds,wantUnitLabels as wantSiteThresholds and
#' wantSiteLabels of \code{\link{plot.saviIpdMa}()}.
#' @param verticalLines numeric vector, positions of light vertical lines, or
#' \code{NULL}.
#' @param topLabels a list with the items at, labels and rotate, for names
#' above the first panel, or \code{NULL}.
#'
#' @return Returns nothing just plots
#' @keywords internal
plotSaviMetaPanels <- function(
    panels, xEnd, log="y", main=NULL, xlab=NULL, ylab=NULL,
    xlim=NULL, ylim=NULL, lwd=2, cex=1.3, pch=15, style=NULL,
    unitDisplay=c("auto", "lines", "band", "none"),
    wantUnitThresholds=TRUE, wantUnitLabels=NULL, wantRegions=TRUE,
    wantLegend=TRUE, legendCexFactor=0.85,
    verticalLines=NULL, topLabels=NULL, afterPanels=NULL, ...) {

  unitDisplay <- match.arg(unitDisplay)
  style <- resolveSaviMetaPlotStyle(style)

  logFlags <- checkSaviMetaPlotLog(log)
  logX <- logFlags[["logX"]]
  logY <- logFlags[["logY"]]

  nPanels <- length(panels)

  if (nPanels==0)
    return(invisible(NULL))

  ## Helpers ----
  #
  # The scale on which distances on the vertical axis are measured
  toAxisScale <- function(values) if (logY) log10(values) else values
  fromAxisScale <- function(values) if (logY) 10^values else values

  # Three significant digits, large and small values in scientific notation
  someFormat <- function(value) {
    format(signif(value, 3), scientific=abs(value) >= 1e5 || abs(value) < 1e-4,
           drop0trailing=TRUE)
  }

  # Step functions: a path starts at 1 and stays at its value until the next
  # update, and until xEnd. On a logarithmic horizontal axis, which has no
  # zero, a path starts at its first update.
  #
  stepCoordinates <- function(someX, someY) {
    lastValue <- someY[length(someY)]

    if (logX)
      list("x"=c(someX, xEnd), "y"=c(someY, lastValue))
    else
      list("x"=c(0, someX, xEnd), "y"=c(1, someY, lastValue))
  }

  drawSteps <- function(someX, someY, ...) {
    someCoordinates <- stepCoordinates(someX, someY)
    graphics::lines(someCoordinates[["x"]], someCoordinates[["y"]],
                    type="s", ...)
  }

  # The value of a step path at the positions someGrid
  stepValuesAt <- function(someX, someY, someGrid) {
    stats::approx(x=someX, y=someY, xout=someGrid, method="constant",
                  yleft=1, rule=2, f=0, ties="ordered")[["y"]]
  }

  ## One panel ----
  #
  drawPanel <- function(panel, isFirst, isLast) {
    upper <- isTRUE(panel[["upper"]])
    units <- panel[["units"]]
    nUnits <- length(units)
    unitType <- if (is.null(panel[["unitType"]])) "paths" else panel[["unitType"]]
    unitWord <- if (is.null(panel[["unitWord"]])) "unit" else panel[["unitWord"]]

    metaX <- panel[["metaX"]]
    metaY <- panel[["metaY"]]
    metaThreshold <- panel[["metaThreshold"]]
    unitThreshold <- panel[["unitThreshold"]]

    hitColour <- if (upper) style[["overColour"]] else style[["underColour"]]
    hitColourBorder <- if (upper) style[["overColourBorder"]] else
      style[["underColourBorder"]]

    # Note: Only reaching the threshold on its own side counts: upwards for
    # the e-value, downwards for the e-relevance value
    #
    hasReached <- function(values, threshold) {
      result <- if (upper) values >= threshold else values <= threshold
      result[is.na(result)] <- FALSE
      return(result)
    }

    ### How the units are shown ----
    someDisplay <- unitDisplay

    if (nUnits==0)
      someDisplay <- "none"

    if (someDisplay=="auto") {
      someDisplay <- if (unitType=="paths" && nUnits > style[["maxUnitsAsLines"]])
        "band" else "lines"
    }

    if (unitType=="points" && someDisplay=="band")
      someDisplay <- "lines"

    wantUnits <- someDisplay != "none"

    unitReached <- rep(FALSE, nUnits)
    unitFirstReached <- rep(NA_integer_, nUnits)
    unitEndValues <- rep(NA_real_, nUnits)

    if (wantUnits) {
      for (i in seq_len(nUnits)) {
        someY <- units[[i]][["y"]]

        if (length(someY)==0 || all(is.na(someY)))
          next()

        unitEndValues[i] <- someY[length(someY)]

        if (!is.null(unitThreshold)) {
          reachedIndex <- which(hasReached(someY, unitThreshold))

          if (length(reachedIndex) > 0) {
            unitReached[i] <- TRUE
            unitFirstReached[i] <- reachedIndex[1]
          }
        }
      }
    }

    hasData <- !is.na(unitEndValues)

    # Note: With a band only the units that reach their threshold are named.
    # The same holds by default if there are many units.
    #
    wantNames <- if (!wantUnits || unitType=="points") rep(FALSE, nUnits)
    else if (isFALSE(wantUnitLabels)) rep(FALSE, nUnits)
    else if (someDisplay=="band") unitReached
    else if (isTRUE(wantUnitLabels) || nUnits <= style[["maxUnitsAsLines"]]) hasData
    else unitReached

    wantUnitThresholdLine <- wantUnits && isTRUE(wantUnitThresholds) &&
      !is.null(unitThreshold) &&
      !isTRUE(all.equal(unitThreshold, metaThreshold))

    ### Limits ----
    xStart <- if (logX) 1 else 0

    somePanelXlim <- xlim

    if (is.null(somePanelXlim)) {
      # Note: Room for the names of the units on the right
      someXEnd <- if (!any(wantNames)) xEnd
      else if (logX) max(xEnd, 2)^1.18
      else 1.18*xEnd

      somePanelXlim <- c(xStart, someXEnd)
    }

    somePanelYlim <- ylim

    if (is.null(somePanelYlim)) {
      allValues <- c(1, metaThreshold, metaY,
                     if (wantUnits) unlist(lapply(units, "[[", "y")),
                     if (wantUnitThresholdLine) unitThreshold)
      allValues <- allValues[is.finite(allValues)]

      if (logY)
        allValues <- allValues[allValues > 0]

      someRange <- range(toAxisScale(allValues))
      someRange <- someRange + c(-1, 1)*0.08*diff(someRange)

      # Note: e-values are drawn up to 1e300 (see logEToPlotValue); the
      # margin should not take the limits beyond what a double can hold
      if (logY)
        someRange <- pmin(pmax(someRange, -307), 307)

      somePanelYlim <- fromAxisScale(someRange)
    }

    graphics::plot(NULL, xlim=somePanelXlim, ylim=somePanelYlim, log=log,
                   xlab="", ylab="", cex.lab=cex, cex.axis=cex, las=1,
                   main="", xaxt="n", yaxt="n", bty="n", ...)

    usr <- graphics::par("usr")
    xUsr <- if (logX) 10^usr[1:2] else usr[1:2]
    yUsr <- if (logY) 10^usr[3:4] else usr[3:4]

    ### Axes ----
    xTicks <- graphics::axTicks(side=1)
    xTicks <- xTicks[xTicks <= xEnd]
    graphics::axis(side=1, at=xTicks, cex.axis=cex)

    # Note: The axis line runs until the end of the paths, with a tick there,
    # also if the last labelled tick lies before it
    xAxisStart <- if (length(xTicks) > 0) min(xTicks[1], max(xUsr[1], xStart)) else
      max(xUsr[1], xStart)
    graphics::axis(side=1, at=c(xAxisStart, xEnd), labels=FALSE)

    if (logY) {
      # Ticks at powers of ten, at most about seven of them
      lowPower <- ceiling(usr[3])
      highPower <- floor(usr[4])
      powerStep <- max(1, ceiling((highPower-lowPower)/6))

      # Note: Always a tick at 1, the e-value without evidence
      powers <- unique(c(rev(seq(0, lowPower, by=-powerStep)),
                         seq(0, highPower, by=powerStep)))
      powers <- powers[powers >= lowPower & powers <= highPower]

      if (length(powers) < 2)
        powers <- lowPower:highPower

      yTicks <- 10^powers
      yLabels <- parse(text=paste0("10^", powers))
      yLabels[powers==0] <- expression(1)
    } else {
      yTicks <- graphics::axTicks(side=2)
      yLabels <- TRUE
    }

    graphics::axis(side=2, at=yTicks, labels=yLabels, las=1, cex.axis=cex)

    # Note: The axis line covers the whole panel, as paths can run beyond the
    # outer ticks
    graphics::axis(side=2, at=yUsr, labels=FALSE, lwd.ticks=0)

    graphics::segments(x0=xUsr[1], x1=xEnd, y0=yTicks,
                       col=style[["gridColour"]])

    if (!is.null(verticalLines))
      graphics::segments(x0=verticalLines, y0=yUsr[1], y1=yUsr[2],
                         col=style[["gridColour"]])

    graphics::mtext(if (is.null(ylab)) panel[["ylab"]] else ylab,
                    side=2, line=4, las=0, cex=cex, adj=0.5)

    if (isLast)
      graphics::mtext(if (is.null(xlab)) "Number of participants" else xlab,
                      side=1, line=2.5, las=1, cex=cex)

    ### Names above the first panel, title and legend ----
    #
    # Note: Reaching the threshold at any time counts, hence, the conclusion
    # of the legend is based on the path, not only on the last value.
    #
    metaReachedIndex <- which(hasReached(metaY, metaThreshold))
    metaReached <- length(metaReachedIndex) > 0

    textLine <- 0.3

    if (isFirst && !is.null(topLabels)) {
      rotate <- isTRUE(topLabels[["rotate"]])
      topCex <- 0.75*cex

      graphics::axis(3, at=topLabels[["at"]], labels=topLabels[["labels"]],
                     las=if (rotate) 2 else 1, cex.axis=topCex, tick=FALSE,
                     line=-0.8)

      # Margin lines taken by the names
      linesPerInch <- graphics::par("mar")[3]/graphics::par("mai")[3]

      textLine <- if (rotate) {
        max(graphics::strwidth(topLabels[["labels"]], units="inches",
                               cex=topCex))*linesPerInch + 0.6
      } else {
        1.4
      }
    }

    if (isTRUE(wantLegend)) {
      legendText <- paste0(
        panel[["metaName"]], ": ", someFormat(panel[["metaValue"]]), ". ",
        if (metaReached) paste0("Threshold reached: ", panel[["conclusionLabel"]])
        else "Threshold not reached: no conclusion")

      graphics::mtext(legendText, side=3, line=textLine, adj=0, las=1,
                      cex=cex*legendCexFactor,
                      col=if (metaReached) hitColourBorder else
                        style[["continueColourBorder"]])

      textLine <- textLine + 1.3
    }

    if (isFirst && !is.null(main) && nzchar(main))
      graphics::mtext(main, side=3, line=textLine, adj=0.5, las=1,
                      cex=cex*1.1, font=2)

    ### Region of the conclusion and thresholds ----
    if (isTRUE(wantRegions)) {
      graphics::rect(xleft=xUsr[1], xright=xEnd,
                     ybottom=if (upper) metaThreshold else yUsr[1],
                     ytop=if (upper) yUsr[2] else metaThreshold,
                     col=grDevices::adjustcolor(hitColour,
                                                alpha.f=style[["regionAlpha"]]),
                     border=NA)
    }

    xLine <- c(xUsr[1], xEnd)

    # No evidence: e-value 1
    graphics::lines(x=xLine, y=c(1, 1), col=style[["nullColour"]], lwd=lwd,
                    lty=2)

    graphics::lines(x=xLine, y=c(metaThreshold, metaThreshold))

    # Note: The labels are on the side of the threshold away from 1
    labelAdj <- if (upper) c(0, -0.5) else c(0, 1.5)
    thresholdCex <- cex*legendCexFactor*0.8

    graphics::text(x=xUsr[1], y=metaThreshold, adj=labelAdj,
                   labels=paste0(" ", panel[["conclusionLabel"]], ": ",
                                 panel[["thresholdName"]], " = ",
                                 someFormat(metaThreshold)),
                   cex=thresholdCex)

    if (wantUnitThresholdLine) {
      graphics::lines(x=xLine, y=c(unitThreshold, unitThreshold), lty=3,
                      col=style[["unitThresholdColour"]])
      graphics::text(x=xUsr[1], y=unitThreshold, adj=labelAdj,
                     labels=paste0(" ", unitWord, ": ", someFormat(unitThreshold)),
                     col=style[["unitThresholdColour"]], cex=thresholdCex)
    }

    ### Units ----
    #
    # Note: A unit that reaches its threshold is highlighted: in the colour
    # of the conclusion, with a square at the first time it reaches the
    # threshold, as in plot.saviDesign(), and with its name in bold.
    #
    plainColour <- grDevices::adjustcolor(
      style[["continueColour"]], alpha.f=max(1-nUnits/100, 0.25)*0.7)

    bandLabel <- NULL

    if (wantUnits && unitType=="paths") {
      plainUnits <- which(hasData & !unitReached)

      if (someDisplay=="band" && length(plainUnits) > 0) {
        # The band runs from the smallest to the largest value of the units
        # that do not reach their threshold
        someGrid <- sort(unique(unlist(lapply(units[plainUnits], "[[", "x"))))
        bandLow <- rep(Inf, length(someGrid))
        bandHigh <- rep(-Inf, length(someGrid))

        for (i in plainUnits) {
          someValues <- stepValuesAt(units[[i]][["x"]], units[[i]][["y"]],
                                     someGrid)
          bandLow <- pmin(bandLow, someValues)
          bandHigh <- pmax(bandHigh, someValues)
        }

        lowSteps <- stepCoordinates(someGrid, bandLow)
        highSteps <- stepCoordinates(someGrid, bandHigh)

        # Step functions as polygons: horizontal first, then vertical
        toStairs <- function(someCoordinates) {
          n <- length(someCoordinates[["x"]])
          list("x"=rep(someCoordinates[["x"]], each=2)[-1],
               "y"=rep(someCoordinates[["y"]], each=2)[-2*n])
        }

        lowStairs <- toStairs(lowSteps)
        highStairs <- toStairs(highSteps)

        graphics::polygon(
          x=c(lowStairs[["x"]], rev(highStairs[["x"]])),
          y=c(lowStairs[["y"]], rev(highStairs[["y"]])),
          col=grDevices::adjustcolor(style[["continueColour"]], alpha.f=0.3),
          border=grDevices::adjustcolor(style[["continueColour"]], alpha.f=0.6),
          lwd=style[["unitLwdFactor"]]*lwd)

        bandLabel <- list(
          "y"=sqrt(bandLow[length(bandLow)]*bandHigh[length(bandHigh)]),
          "label"=paste0(length(plainUnits), " ", unitWord, "s"))

        if (!logY)
          bandLabel[["y"]] <- (bandLow[length(bandLow)]+bandHigh[length(bandHigh)])/2
      } else {
        for (i in plainUnits)
          drawSteps(units[[i]][["x"]], units[[i]][["y"]], col=plainColour,
                    lwd=style[["unitLwdFactor"]]*lwd)
      }

      # The highlighted units are drawn on top of the others
      for (i in which(unitReached))
        drawSteps(units[[i]][["x"]], units[[i]][["y"]], col=hitColour, lwd=lwd)
    }

    ### Meta path ----
    if (length(metaY) > 0) {
      drawSteps(metaX, metaY,
                col=if (metaReached) hitColourBorder else
                  style[["continueColourBorder"]],
                lwd=style[["metaLwdFactor"]]*lwd)

      if (metaReached)
        graphics::points(metaX[metaReachedIndex[1]], metaY[metaReachedIndex[1]],
                         col=hitColourBorder, pch=pch, lwd=lwd,
                         cex=style[["metaPointCexFactor"]])
    }

    ### Squares of the units ----
    #
    # Note: Drawn last, such that they are not hidden by the meta path
    #
    if (wantUnits && unitType=="points") {
      for (i in which(hasData))
        graphics::points(units[[i]][["x"]], units[[i]][["y"]], pch=pch,
                         lwd=lwd,
                         cex=style[["unitPointCexFactor"]],
                         col=if (unitReached[i]) hitColourBorder else
                           style[["continueColour"]])
    } else if (wantUnits) {
      for (i in which(unitReached))
        graphics::points(units[[i]][["x"]][unitFirstReached[i]],
                         units[[i]][["y"]][unitFirstReached[i]],
                         col=hitColourBorder, pch=pch, lwd=lwd,
                         cex=style[["unitPointCexFactor"]])
    }

    ### Names of the units ----
    labelCex <- cex*legendCexFactor*style[["labelCexFactor"]]

    labelValues <- unitEndValues[wantNames]
    labelTexts <- vapply(units[wantNames], function(unit) as.character(unit[["name"]]),
                         character(1))
    labelColours <- ifelse(unitReached[wantNames], hitColourBorder,
                           style[["labelColour"]])
    labelFonts <- ifelse(unitReached[wantNames], 2, 1)

    if (!is.null(bandLabel) && any(wantNames)) {
      labelValues <- c(labelValues, bandLabel[["y"]])
      labelTexts <- c(labelTexts, bandLabel[["label"]])
      labelColours <- c(labelColours, style[["labelColour"]])
      labelFonts <- c(labelFonts, 3)
    }

    if (length(labelValues) > 0) {
      # Note: The names are spread vertically such that they do not overlap
      labelOrder <- order(labelValues)
      endPositions <- pmin(pmax(toAxisScale(labelValues[labelOrder]), usr[3]),
                           usr[4])
      labelPositions <- endPositions

      # Note: strheight is in user coordinates, on a log axis in log10 units
      minGap <- 1.2*graphics::strheight("M", cex=labelCex)

      for (k in seq_along(labelPositions)[-1]) {
        if (labelPositions[k] - labelPositions[k-1] < minGap)
          labelPositions[k] <- labelPositions[k-1] + minGap
      }

      # Keep the names within the panel
      overshoot <- labelPositions[length(labelPositions)] - usr[4]

      if (overshoot > 0)
        labelPositions <- pmax(labelPositions - overshoot,
                               usr[3] + (seq_along(labelPositions)-1)*minGap)

      # A short line from the end of the path to the name
      xLabel <- if (logX) xEnd*(xUsr[2]/xEnd)^0.25 else
        xEnd + 0.25*(xUsr[2]-xEnd)

      graphics::segments(x0=xEnd, y0=fromAxisScale(endPositions),
                         x1=xLabel, y1=fromAxisScale(labelPositions),
                         col="grey75")

      graphics::text(x=xLabel, y=fromAxisScale(labelPositions),
                     labels=paste0(" ", labelTexts[labelOrder]), adj=c(0, 0.5),
                     cex=labelCex, col=labelColours[labelOrder],
                     font=labelFonts[labelOrder])
    }

    return(invisible(NULL))
  }

  ## Plot ----
  #
  oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes()

  if (nPanels > 1) {
    oldMfrow <- graphics::par(mfrow=c(nPanels, 1))
    on.exit(graphics::par(oldMfrow), add=TRUE)

    # Note: Less white space between the panels
    someMar <- graphics::par("mar")
    someMar[1] <- 4.1
    someMar[3] <- max(someMar[3]-1.5, 2.6)
    someMar[4] <- 2.1
    oldMar <- graphics::par(mar=someMar)
    on.exit(graphics::par(oldMar), add=TRUE)
  }

  # Note: Room at the top for the legend, the names above the first panel,
  # and the title
  neededTop <- 0.6 + (if (isTRUE(wantLegend)) 1.3 else 0) +
    (if (!is.null(topLabels)) 1.1 else 0) +
    (if (!is.null(main) && nzchar(main)) 1.6 else 0)

  if (graphics::par("mar")[3] < neededTop) {
    someMar <- graphics::par("mar")
    someMar[3] <- neededTop
    oldMarTop <- graphics::par(mar=someMar)
    on.exit(graphics::par(oldMarTop), add=TRUE)
  }

  # Note: Room at the top for rotated names above the first panel
  if (!is.null(topLabels) && isTRUE(topLabels[["rotate"]])) {
    labelWidth <- max(graphics::strwidth(topLabels[["labels"]], units="inches",
                                         cex=0.75*cex))
    someMai <- graphics::par("mai")
    someMai[3] <- max(someMai[3], labelWidth + 0.75)
    oldMai <- graphics::par(mai=someMai)
    on.exit(graphics::par(oldMai), add=TRUE)
  }

  for (i in seq_len(nPanels))
    drawPanel(panels[[i]], isFirst=i==1, isLast=i==nPanels)

  # Note: Additions to the last panel, such as the order of arrival
  if (is.function(afterPanels))
    afterPanels()

  return(invisible(NULL))
}
