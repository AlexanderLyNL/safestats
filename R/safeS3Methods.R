# S3 helpers ---------
#
#' Gets the Label of the Test
#'
#' Helper function that outputs the name of the analysis.
#'
#' @inheritParams designSaviZ
#' @param testType A character string. For the t-tests: "oneSample", "paired", "twoSample".
#' @param testName The name of the analysis that is performed such as "Z-Test",
#' and "Test of Two Proportions".
#'
#' @return Returns a character string with the name of the analysis.
getNameTestType <- function(testType, testName, relevanceTest=FALSE) {

  if (isFALSE(relevanceTest)) {
    testTypeChar <- switch(testType,
                           "oneSample"="One Sample",
                           "paired"="Paired Sample",
                           "twoSample"="Two Sample",
                           "oneWay"="One-Way",
                           "gLogrank"="Gaussian",
                           "eLogrank"="Exact",
                           "logrank"="",
                           "2x2" = "Test of ")
    analysisName <- paste("Savi", testTypeChar, testName)
    return(analysisName)
  } else if (relevanceTest) {
    testTypeChar <- switch(testType,
                           "oneSample"="One Sample",
                           "paired"="Paired Sample",
                           "twoSample"="Two Sample",
                           "oneWay"="One-Way",
                           "gLogrank"="Gaussian",
                           "eLogrank"="Exact",
                           "logrank"="",
                           "2x2" = "Test of ")
    analysisName <- paste("Savi", testTypeChar, "e-Relevance", testName)
    return(analysisName)
  }

  # return(paste(nameChar, testName))
}

#' Construct a savi design object to be set in the design function
#'
#' @inheritParams getNameTestType
#'
#' @return a savi design object
#' @export
#'
#' @examples
#' obj <- constructSaviDesignObj("Z-Test")
constructSaviDesignObj <- function(testName) {
  result <- list(
    "parameter"=NULL, "esMin"=NULL, "alpha"=NULL,
    "alternative"=NULL, "h0"=NULL, "pilot"=FALSE,
    "eType"=NULL, "testType"=NULL, "testName"=NULL,
    "nPlanBatch"=NULL, "esTrue"=NULL,
    "nPlan"=NULL, "nPlanTwoSe"=NULL, "bootObjN1Plan"=NULL,
    "nMean"=NULL, "nMeanTwoSe"=NULL, "bootObjN1Mean"=NULL,
    "power"=NULL, "powerTwoSe"=NULL, "bootObjBeta"=NULL,
    "logImpliedTarget"=NULL, "logImpliedTargetTwoSe"=NULL,
    "bootObjLogImpliedTarget"=NULL,
    "beta"=NULL, "betaTwoSe"=NULL,
    "relevanceTestSim"=NULL, "varEqual"=NULL,
    "samplePaths"=NULL, "breakVector"=NULL, "designScenario"=NULL,
    "call"=NULL, "timeStamp"=Sys.time(), "note"=NULL)

  testSpecificList <- list()

  if (testName=="Z-Test") {
    testSpecificList <- list("sigma"=NULL, "kappa"=NULL, "ratio"=NULL, "testName"=testName)
  } else if (testName=="T-Test") {
    testSpecificList <- list("ratio"=NULL, "testName"=testName)
  } else if (testName=="Logrank") {
    testSpecificList <- list("exact"=NULL)
  } else if (testName=="Two Proportions") {
    testSpecificList <- list(
      "betaParameter"=NULL,
      "gaussParameter"=NULL,
      "relevanceTest"=FALSE,
      "runningIntersection"=FALSE,
      "testName"=testName)
  }

  result <- utils::modifyList(result, testSpecificList)
  class(result) <- "saviDesign"
  return(result)
}


#' Construct a savi test object to be set in the savi testing function
#'
#' @inheritParams getNameTestType
#'
#' @return a savi test object
#' @export
#'
#' @examples
#' obj <- constructSaviTestObj("Z-Test")
constructSaviTestObj <- function(testName) {
  result <- list(
    "statistic"=NULL, "n"=NULL, "eValue"=NULL,
    "confSeq"=NULL, "estimate"=NULL, "ciValue"=FALSE,
    "dataName"=NULL, "alternative"=NULL,
    "testType"=NULL, "designObj"=NULL, "h0"=NULL,
    "eValueVec"=NULL, "confSeqMatrix"=NULL,
    "eValueApproxError"=NULL, "call"=NULL, "note"=NULL)

  testSpecificList <- list()

  if (testName=="Z-Test") {
    testSpecificList <- list("sigma"=NULL, "testName"=testName)
  } else if (testName=="T-Test") {
    testSpecificList <- list("stderr"=NULL, "testName"=testName)
  } else if (testName=="Logrank") {
    testSpecificList <- list("sumStats"=NULL, "testName"=testName)
  } else if (testName=="Two Proportions") {
    testSpecificList <- list("betaPrior"=NULL, "testName"=testName)
  }

  result <- utils::modifyList(result, testSpecificList)
  class(result) <- "saviTest"
  return(result)
}
#' Gets the Label of the Alternative Hypothesis
#'
#' Helper function that outputs the alternative hypothesis of the analysis.
#'
#' @param alternative A character string. "twoSided", "greater", "less".
#' @param testType A character string either "oneSample", "paired", "twoSample", "gLogrank", or "eLogrank".
#' @param h0 the value of the null hypothesis
#' @param testName the name of the test, for instance "Correlation".
#' Default \code{NULL}.
#' @return Returns a character string with the name of the analysis.
getNameAlternative <- function(alternative=c("twoSided", "greater", "less"), testType, h0=0,
                               testName=NULL) {
  alternative <- match.arg(alternative)

  if (identical(testName, "Correlation")) {
    trueMeanStatement <- if (testType=="twoSample")
      "true difference in correlations ('x, y' minus 'x2, y2') on Fisher's z-scale is"
    else
      "true correlation is"
  } else if (testType == "oneSample") {
    trueMeanStatement <- "true mean"
  } else if (testType %in% c("twoSample", "paired")
             && names(h0)!="mu") {
    trueMeanStatement <- paste0("\n", names(h0), " is")
  } else if (testType %in% c("paired", "twoSample")) {
    trueMeanStatement <- "true difference in means ('x' minus 'y') is"
  } else if (testType == "oneWay") {
    trueMeanStatement <- "at least one pairwise difference in (adjusted) means is"
  } else if (testType == "2x2") {
    trueMeanStatement <- "true difference between proportions in group a and b is"
  } else if (testType %in% c("gLogrank", "eLogrank", "logrank")) {
    trueMeanStatement <- "true hazard ratio is"
  }

  nameChar <- paste(trueMeanStatement, switch(alternative,
                                              "twoSided"= paste("not equal to", h0),
                                              "greater"= paste("greater than", h0),
                                              "less"= paste("less than", h0))
  )
  return(nameChar)
}

#' Print Method for Savi Test Objects
#'
#' Printing objects of class 'saviTest' modelled after \code{\link[stats]{print.htest}()}.
#'
#' @param x a saviTest object.
#' @param digits number of significant digits to be used.
#' @param prefix string, passed to strwrap for displaying the method components.
#' @param runningIntersection logical, if \code{TRUE} then report the minimum
#' of the upper confidence sequence across time, and the maximum of the lower
#' confidence sequence across time
#' @param ... further arguments to be passed to or from methods.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' saviTTest(rnorm(19))
print.saviTest <- function(x, digits = getOption("digits"), prefix = "\t",
                           runningIntersection=NULL, ...) {
  designObj <- x[["designObj"]]

  if (is.null(designObj)) {
    print.default(x)
    return()
  }

  if (is.null(runningIntersection)) {
    runningIntersection <- designObj[["runningIntersection"]]

    if (is.null(runningIntersection))
      runningIntersection <- FALSE
  }


  if (!is.null(x[["testType"]]) && x[["testType"]] != designObj[["testType"]])
    designObj[["testType"]] <- x[["testType"]]

  testType <- designObj[["testType"]]

  analysisName <- getNameTestType("testType"=testType,
                                  "testName"=designObj[["testName"]])
  alternativeName <- getNameAlternative("alternative"=designObj[["alternative"]],
                                        "testType"=testType, "h0"=designObj[["h0"]],
                                        "testName"=designObj[["testName"]])

  cat("\n")
  cat(strwrap(analysisName, prefix = prefix), sep = "\n")
  cat("\n")
  cat("data:  ", x[["dataName"]], ". ", sep="")

  nObs <- x[["n"]]

  if (!is.null(nObs)) {
    out <- character()
    out <- c(out, paste(names(nObs), "=", format(nObs, digits = max(1L, digits - 2L))))
    cat(paste(out, collapse = ", "), sep="\n")
  }

  estimate <- x[["estimate"]]

  # Note: The one-way analyses show the mean differences with their
  # marginal confidence sequences, see saviContrasts()
  contrasts <- if (isTRUE(x[["testName"]] %in% c("Anova", "Ancova")) &&
                   !is.null(x[["state"]]) && sum(x[["n"]]) > 0)
    tryOrFailWithNA(saviContrasts(x))

  hasContrasts <- inherits(contrasts, "saviContrasts")

  if (!is.null(estimate) && !(hasContrasts && identical(x[["testName"]], "Ancova"))) {
    out <- character()
    out <- c(out, paste(names(estimate), "=", format(estimate, digits = max(1L, digits - 2L))))
    cat(paste0("estimates: ", paste(out, collapse = ", "), sep="\n"))
  }

  if (hasContrasts) {
    cat("\n")
    print(contrasts, digits=max(3L, digits - 3L))
  }

  ciValue <- x[["ciValue"]]
  confSeq <- x[["confSeq"]]

  if (!is.null(confSeq) && !is.null(ciValue)) {
    if (runningIntersection && !is.null(x[["confSeqMatrix"]])) {
      confSeq <- c(max(x[["confSeqMatrix"]][, 1]),
                   min(x[["confSeqMatrix"]][, 2]))
    }

    cat(format(100*(ciValue)), " percent confidence sequence:\n",
        " ", paste(format(confSeq, digits = digits),
                   collapse = " "), "\n", sep = "")
  }
  cat("\n")

  # if (!is.null(ciValue) && !is.null(confSeq)) {
  #   out <- character()
  #   out <- c(out, paste(names(estimate), "=", format(estimate, digits = max(1L, digits - 2L))))
  #   cat(paste0("estimates: ", paste(out, collapse = ", "), sep="\n"))
  # }
  # cat("\n")

  statValue <- x[["statistic"]]
  parameter <- designObj[["parameter"]]
  eValue <- x[["eValue"]]
  eValueApproxError <- x[["eValueApproxError"]]

  alphaString <- format(designObj[["alpha"]], digits = max(1L, digits - 2L))
  eValueString <- format(eValue, digits = max(1L, digits - 2L))
  eThresholdString <- format(1/designObj[["alpha"]], digits = max(1L, digits - 2L))

  out <- character()

  if (!is.null(statValue))
    out <- c(out, paste(names(statValue), "=", format(statValue, digits = max(1L, digits - 2L))))

  # A 2x2 grow design holds no parameter: its esMin is shown instead.
  if (!is.null(parameter))
    out <- c(out, paste(names(parameter), "=", format(parameter, digits = max(1L, digits - 2L))))

  if (!is.null(designObj[["eType"]]))
    out <- c(out, paste("type", "=", designObj[["eType"]]))

  cat(paste0("test: ", paste(out, collapse = ", "), sep="\n"))
  cat("e-value =", eValueString, ">= 1/alpha =", eThresholdString, ":",
      eValue > 1/designObj[["alpha"]])
  cat("\n")
  if (!is.null(eValueApproxError))
    cat("e-value: approx. error = ",
        format(eValueApproxError/eValue*100, digits = max(1L, digits - 2L)),
        "%. ", sep="")
  cat("\n")
  cat("alternative hypothesis:", alternativeName, "\n")

  # if (!is.null(x$conf.int)) {
  #   cat(format(100 * attr(x$conf.int, "conf.level")), " percent confidence interval:\n",
  #       " ", paste(format(x$conf.int[1:2], digits = digits),
  #                  collapse = " "), "\n", sep = "")
  # }

  cat("\n")

  cat("design: ")

  if (designObj[["pilot"]]) {
    cat("the pilot test is based on an exploratory alpha =", alphaString)
    cat("\n")
  } else {
    cat("the test was designed with alpha =", alphaString)
    cat("\n")

    nPlan <- designObj[["nPlan"]]

    if (!is.null(nPlan)) {
      # The 2x2 nPlan is a list; per-block sizes print as their mean.
      if (is.list(nPlan)) {
        isVector <- lengths(nPlan) > 1L
        nPlan[isVector] <- lapply(nPlan[isVector], mean)
        names(nPlan)[isVector] <- paste("mean", names(nPlan)[isVector])
        nPlan <- unlist(nPlan)
      }
      out <- paste(names(nPlan), "=", sapply(nPlan, format, digits = max(1L, digits - 2L)))
      cat(paste0("for experiments with ", paste(out, collapse = ", "), sep="\n"))
    }

    betaValue <- designObj[["beta"]]

    if (!is.null(betaValue)) {
      betaString <- format(designObj[["beta"]], digits = max(1L, digits - 2L))
      powerString <- format(1-designObj[["beta"]], digits = max(1L, digits - 2L))

      cat("to guarantee a power = ", powerString,
          " (beta = ", betaString, ")", sep="")
      cat("\n")
    }

    esMin <- designObj[["esMin"]]

    if (!is.null(esMin)) {
      # Note: The design of a correlation test is on Fisher's z-scale, and
      # shown as the correlation
      if (identical(designObj[["testName"]], "Correlation")) {
        esMin <- tanh(esMin)
        names(esMin) <- "correlation"
      }

      out <- paste0("minimal relevant ", names(esMin), " = ", format(esMin, digits = max(1L, digits - 2L)),
                    " (", designObj[["alternative"]], ")")
      cat("for", out, "\n")
    }

    # TODO(Alexander): Add this note?
    # nDiff <- nPlan - nObs
    # moreNIndex <- which(nDiff > 0)
    #
    # if (length(moreNIndex) > 0) {
    #   nDiffNames <- paste(names(nPlan), "-", names(nObs))
    #   out <- paste(nDiffNames[moreNIndex], "=", nDiff[moreNIndex])
    #   cat(paste0("Note: ", paste(out, collapse = ", "), ".", sep="\n"))
    # }
  }
}


#' Print Method for Savi Test Objects
#'
#' Printing objects of class 'saviTest' modelled after \code{\link[stats]{print.power.htest}()}.
#'
#' @inheritParams print.saviTest
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' designSaviZ(meanDiffMin=0.5)
#' designSaviT(deltaMin=0.5)
#' designSaviLogrank(hrMin=0.7)
print.saviDesign <- function(x, digits = getOption("digits"), prefix = "\t", ...) {
  designObj <- x

  # A 2x2 grow design holds no parameter: its esMin is shown instead.
  if (is.null(designObj[["parameter"]]) && !identical(designObj[["testType"]], "2x2")) {
    print.default(x)
    return()
  }

  testName <- designObj[["testName"]]
  testType <- designObj[["testType"]]

  # Note: A one-way design has K groups, and is printed in terms of the
  # total sample size
  if (identical(testType, "oneWay"))
    return(invisible(printSaviOneWayDesign(x, "digits"=digits, "prefix"=prefix)))

  note <- designObj[["note"]]

  tempName <- getNameTestType("testType"=testType, "testName"=testName)

  # extraChar <- if (relevanceTest) " + e-Relevance Test" else ""

  analysisName <- paste0(tempName, " Design")

  cat("\n")
  cat(strwrap(analysisName, prefix = prefix), sep = "\n")
  cat("\n")

  displayList <- list()

  designObj[["decision rule"]] <- 1/designObj[["alpha"]]

  for (item in c("nPlan", "nEvents", "nMean", "esMin", "alternative",
                 "alternativeRestriction", "power", "beta",
                 "eType", "parameter", "alpha",
                 "decision rule",
                 "logImpliedTarget")) {
    itemValue <- designObj[[item]]
    itemValueString <- format(itemValue, digits=digits)

    if (!is.null(itemValue)) {
      if (item %in% c("nPlan", "nMean")) {
        itemNeem <- paste0(item, "TwoSe")

        itemTwoSe <- designObj[[itemNeem]]

        # The 2x2 nPlan is a list; per-block sizes print as their mean.
        if (is.list(itemValue)) {
          isVector <- lengths(itemValue) > 1L
          itemValue[isVector] <- lapply(itemValue[isVector], mean)
          names(itemValue)[isVector] <- paste("mean", names(itemValue)[isVector])
          itemValue <- unlist(itemValue)
        }

        if (!is.null(itemTwoSe)) {
          # An NA standard error prints that element plainly: the 2x2 nPlan
          # holds na, nb, nBlocksPlan and only the last one is simulated.
          hasSe <- !is.na(itemTwoSe)
          itemValueString <- sapply(itemValue, format, digits=digits)
          itemValueString[hasSe] <- paste0(itemValueString[hasSe], "\U00B1",
                                           sapply(itemTwoSe[hasSe], format, digits=digits))
          tempNeem <- names(itemValue)
          tempNeem[hasSe] <- paste0(tempNeem[hasSe], "\U00B1", "2se")
          displayList[[paste(tempNeem, collapse=", ")]] <- paste(itemValueString, collapse=", ")
        } else {
          tempNeem <- names(itemValue)
          displayList[[paste(tempNeem, collapse=", ")]] <-
            paste(sapply(itemValue, format, digits=digits), collapse=", ")
        }
      } else if (item=="power") {
        powerTwoSe <- designObj[["powerTwoSe"]]
        itemValueString <- format(itemValue, digits=digits)

        if (!is.null(powerTwoSe)) {
          displayList[[paste0("power", "\U00B1", "2se")]] <-
            paste0(itemValueString, "\U00B1",format(powerTwoSe, digits=digits))
        } else {
          displayList[["power"]] <- itemValueString
        }
      } else if (item=="beta") {
        betaTwoSe <- designObj[["betaTwoSe"]]
        itemValueString <- format(1-itemValue, digits=digits)

        if (!is.null(betaTwoSe)) {
          displayList[[paste0("power: (1 - beta)", "\U00B1", "2se")]] <-
            paste0(itemValueString, "\U00B1",format(betaTwoSe, digits=digits))
        } else {
          displayList[["power: 1 - beta"]] <- itemValueString
        }
      } else if (item=="parameter") {
        displayList[[paste("parameter:", names(designObj[["parameter"]]))]] <- itemValueString
      } else if (item=="decision rule") {
        displayList[["Reject H_0: e-value >= 1/alpha"]] <- itemValueString
      } else if (item == "eType") {
        displayList[["e-variable type"]] <- itemValueString
      } else if (item=="logImpliedTarget") {
        tempNeem <- "log(implied target)"
        logImpliedTargetTwoSe <- designObj[["logImpliedTargetTwoSe"]]

        if (!is.null(logImpliedTargetTwoSe)) {
          tempNeem <- paste0(tempNeem, "\U00B1", "2se")
          itemValueString <- paste0(itemValueString, "\U00B1",
                                    format(logImpliedTargetTwoSe, digits=digits))
        }

        displayList[[tempNeem]] <- itemValueString
      } else if (item=="esMin") {
        if (identical(testName, "Correlation"))
          displayList[["minimal correlation"]] <- format(tanh(itemValue), digits=digits)
        else
          displayList[[paste("minimal", names(itemValue))]] <- itemValueString
      } else if (item == "alternativeRestriction") {
        displayList[["alternative restriction"]] <- itemValueString
      } else {
        displayList[[item]] <- itemValueString
      }
    }
  }

  cat(paste(format(names(displayList), width = 20L, justify = "right"),
            format(displayList, digits = digits), sep = " = "), sep = "\n")

  # Here done with standard
  relevanceTest <- if (!is.null(x[["relevanceTestSim"]])) TRUE else FALSE

  if (relevanceTest){
    tempName <- getNameTestType("testType"=testType, "testName"=testName, "relevanceTest"=relevanceTest)
    analysisName <- paste0(tempName, " Design")

    cat("\n")
    cat(strwrap(analysisName, prefix = prefix), sep = "\n")
    cat("\n")

    displayList <- list()

    relevanceObj <- designObj[["relevanceTestSim"]]

    relevanceObj[["Reject H_R"]] <- relevanceObj[["alpha"]]

    for (item in c("parameter", "alpha",
                   "Reject H_R")) {
      itemValue <- relevanceObj[[item]]
      itemValueString <- format(itemValue, digits=digits)

      if (!is.null(itemValue)) {
        if (item=="parameter") {
          displayList[["relevance effect size"]] <- itemValueString
        } else if (item=="alpha") {
          displayList[["alphaR"]] <- itemValueString
        } else if (item=="Reject H_R") {
          displayList[["Reject H_R: e-relevance <= alphaR"]] <- itemValueString
        }
      }
    }

    cat(paste(format(names(displayList), width = 20L, justify = "right"),
              format(displayList, digits = digits), sep = " = "), sep = "\n")
  }

  someTime <- designObj[["timeStamp"]]

  if (!is.null(someTime)) {
    cat("\n")
    cat(paste("Timestamp:", format(someTime, usetz = TRUE)))
  }

  if (!is.null(note)) {
    cat("\n")
    nNotes <- length(note)
    if (nNotes == 1) {
      cat("\n", "Note: ", note, "\n", sep = "")
    } else {
      for (i in 1:nNotes) {
        cat("\n", "Note ", i, ": ", note[i], "\n", sep = "")
      }
    }
  }
  # cat("\n")
}


#' Helper function: What the plots of a design need from the design object
#'
#' Derives, for the base and the ggplot2 plot of a 'saviDesign' object alike,
#' the horizontal scale, the stopping time and the outcome of each simulated
#' experiment. For two-sample designs that were simulated with an analysis
#' after each observation these are in terms of the total sample size, for
#' objects of earlier versions in terms of n1.
#'
#' @param x an object of class 'saviDesign'.
#'
#' @return \code{NULL} if the design has no simulations to plot (only the
#' design scenarios "1a" and "2" have). Otherwise a list with the (possibly
#' adjusted) object x, designScenario, alpha, nPlan and nPlanBatch on the
#' scale of the plot, allocation, isTotalScale, and per simulated experiment
#' the stoppingTimes and the breakVector: 0 if the null was rejected, -1 if
#' relevance was rejected, and 1 if the experiment did not stop.
#' @export
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.7, power=0.8, nSim=30, seed=1,
#'                          pb=FALSE)
#' plotSetup <- computeSaviDesignPlotSetup(designObj)
#' table(as.numeric(plotSetup$breakVector))
computeSaviDesignPlotSetup <- function(x) {
  designScenario <- x[["designScenario"]]

  if (is.null(designScenario) || !(designScenario %in% c("1a", "2")))
    return(NULL)

  alpha <- x[["alpha"]]
  nPlan <- x[["nPlan"]][1]

  # Note: Two-sample designs that were simulated with an analysis after each
  # observation carry an allocation. Their sample paths and stopping times
  # are in terms of the total sample size n1+n2. Objects without it, such as
  # those made with earlier versions, are plotted against n1 as before.
  #
  allocation <- x[["allocation"]]
  isTotalScale <- !is.null(allocation)

  if (isTotalScale) {
    nPlan <- sum(x[["nPlan"]])

    if (!is.null(x[["relevanceTestSim"]]))
      x[["relevanceTestSim"]][["stoppingTimes"]] <-
        allocation[["relevanceStoppingTimes"]]
  }

  if (designScenario=="1a") {
    nPlanBatch <- x[["nPlanBatch"]][1]
    breakVector <- x[["breakVector"]]
    stoppingTimes <- x[["bootObjN1Plan"]][["data"]]

    if (isTotalScale) {
      nPlanBatch <- length(allocation[["groupOrder"]])
      stoppingTimes <- allocation[["stoppingTimes"]]
    }
  }

  if (designScenario=="2") {

    if (is.null(x[["nPlanBatch"]]))
      x[["nPlanBatch"]] <- nPlan

    nPlanBatch <- x[["nPlanBatch"]]
    samplePaths <- x[["samplePaths"]]

    if (isTotalScale)
      nPlanBatch <- dim(samplePaths)[2]
    mIter <- dim(samplePaths)[1]

    firstPassageTimes <- breakVector <- integer(mIter)

    for (j in 1:mIter) {
      firstPassageTimes[j] <- suppressWarnings(
        min(which(samplePaths[j, ] >= 1/alpha))
      )
    }

    stoppingTimes <- firstPassageTimes
    stoppingTimes[is.infinite(firstPassageTimes)] <- nPlanBatch
    breakVector[is.infinite(firstPassageTimes)] <- 1
    breakVector[Matrix::which(x[["breakVector"]]==-1)] <- -1
  }

  result <- list("x"=x, "designScenario"=designScenario, "alpha"=alpha,
                 "nPlan"=nPlan, "allocation"=allocation,
                 "isTotalScale"=isTotalScale, "nPlanBatch"=nPlanBatch,
                 "breakVector"=breakVector, "stoppingTimes"=stoppingTimes)
  return(result)
}

#' Plots the saviDesign object for designs with sample paths
#'
#' @param x designObj
#' @param main character string for the title of plot
#' @param xlab character string for the x-axis
#' @param ylab character string for the y-axis
#' @param xlim vector of length 2 specifying the
#' range of the x-axis
#' @param ylim vector of length 2 specifying the
#' range of the y-axis
#' @param numSamplePaths integer, number of sample paths to plot
#' @param maxNBins integer, maximum number of bins of the histogram
#' @param wantStepLines logical, if TRUE, then plot the sample paths
#' as step functions (realistic).
#' @param wantQuantiles a vector of numerics between zero and one
#' representing the quantile levels
#' @param border the color of the border around the bars.
#' The default is to use blue
#' @param breaks Break points of the histogram see \code{\link[graphics]{hist}()}
#' @param lwd The line width, a positive number, defaulting to 2.
#' @param pch An integer specifying a symbol.
#' @param histInnerColour A colour to be used to fill the bars.
#' @param col colour of the lines
#' @param colQuant colour of the quantiles
#' @param cex size of the labels and the quantile text
#' @param histFewestAtTop logical, if TRUE, then fewest counts
#' (of against the null or against minimal efficacy) at the top
#' of the histogram
#' @param density the density of shading lines, in lines per inch.
#' The default value of NULL means that no shading lines are drawn.
#' Non-positive values of density also inhibit the drawing of shading lines.
#' @param style either \code{NULL} or a list as returned by
#' \code{\link{saviPlotStyle}}, the shared style of the savi plots, which
#' sets the colours below unless they are given. The style can also be set
#' for all plots with \code{options(safestats.plotStyle=saviPlotStyle(...))}.
#' @param overColour colour of an e-value sequence that cross the
#' upper boundary of 1/alpha
#' @param overColourBorder colour for the border of a rectangle in the histogram
#' corresponding to e-values that cross the upper boundary of 1/alpha
#' @param continueColour colour for lines of e-values that did not (yet) cross
#' a threshold
#' @param continueColourBorder colour for the border of a rectangle in the histogram
#' corresponding to e-values that did not (yet) cross a threshold
#' @param underColour colour of an e-value sequence that cross the
#' lower boundary of alphaRelevance
#' @param underColourBorder colour for the border of a rectangle in the histogram
#' corresponding to e-values that cross the lower boundary of alphaRelevance
#' @param wantNotStoppedHist logical, if \code{TRUE} then show histogram
#' of not stopped paths
#' @param wantNotStoppedSamplePaths logical, if \code{TRUE} then show stopped
#' sample paths of e-values
#' @param wantLegend logical, if \code{TRUE} then show information of the
#' percentage of stopped sample paths
#' @param legendAdjRelevance vector of 3 numerics that allow for the adjustment of
#' the percentages shown at the bottom of the plot, when relevance testing is on
#' @param legendAdj vector of 2 numerics that allow for the adjustment of
#' the percentages shown at the bottom of the plot
#' @param legendCexFactor numeric, additional factor to control the text size of
#' the additional information such as the percentages at the bottom of the plot
#' @param wantTitle logical, if \code{TRUE} then add title
#' @param yLabPAdj numeric to adjust the position of the y-axis label
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Nothing it only plots
#' @export
#'
#'
plot.saviDesign <- function(x, main=NULL, xlab=NULL, ylab=NULL,
                            xlim=NULL, ylim=NULL, maxNBins=40,
                            numSamplePaths=100, wantStepLines=FALSE,
                            wantQuantiles=NULL,
                            breaks=NULL, lwd=2, pch=15,
                            colQuant="#AA0000",
                            overColour=NULL,
                            overColourBorder=NULL,
                            underColour=NULL,
                            underColourBorder=NULL,
                            continueColour=NULL,
                            continueColourBorder=NULL,
                            style=NULL,
                            histInnerColour=col,
                            col=overColour,
                            border=overColourBorder,
                            cex=1.3, yLabPAdj=-1,
                            wantNotStoppedHist=FALSE,
                            wantNotStoppedSamplePaths=TRUE,
                            wantLegend=TRUE,
                            legendAdjRelevance=c(-0.1, 0.5, 1),
                            legendAdj=c(0.2, 0.8),
                            legendCexFactor=0.85,
                            histFewestAtTop=FALSE,
                            density=NULL, wantTitle=TRUE, ...) {
  # Note: The colours follow the shared style of the savi plots, see
  # saviPlotStyle(), unless they are given
  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  overColour <- style[["overColour"]]
  overColourBorder <- style[["overColourBorder"]]
  underColour <- style[["underColour"]]
  underColourBorder <- style[["underColourBorder"]]
  continueColour <- style[["continueColour"]]
  continueColourBorder <- style[["continueColourBorder"]]


  # Note: What the plot needs from the design object is derived in one
  # place, for the base and the ggplot2 version alike
  plotSetup <- computeSaviDesignPlotSetup(x)

  if (is.null(plotSetup))
    return()

  x <- plotSetup[["x"]]
  designScenario <- plotSetup[["designScenario"]]
  alpha <- plotSetup[["alpha"]]
  nPlan <- plotSetup[["nPlan"]]
  allocation <- plotSetup[["allocation"]]
  isTotalScale <- plotSetup[["isTotalScale"]]
  nPlanBatch <- plotSetup[["nPlanBatch"]]
  breakVector <- plotSetup[["breakVector"]]
  stoppingTimes <- plotSetup[["stoppingTimes"]]

  # Note: What is shown is computed apart from how it is drawn, and shared
  # with the ggplot2 version of this plot
  plotData <- computeSaviDesignPlotData(
    x, "numSamplePaths"=numSamplePaths, "breaks"=breaks,
    "maxNBins"=maxNBins, "ylim"=ylim, "wantQuantiles"=wantQuantiles,
    "wantNotStoppedHist"=wantNotStoppedHist,
    "wantNotStoppedSamplePaths"=wantNotStoppedSamplePaths,
    "histFewestAtTop"=histFewestAtTop, "wantStepLines"=wantStepLines,
    "plotSetup"=plotSetup)


  if (numSamplePaths==0) {
    oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes()

    breaks <- plotData[["breaksArgument"]]

    stopHist <- graphics::hist(
      stoppingTimes, freq=FALSE,
      breaks=breaks,
      col=histInnerColour,
      border=border, lwd=lwd, xaxt="n", yaxt="n",
      xlab="", ylab="", main=main)

    if (is.null(xlab))
      xlab <- "Stopping times"

    graphics::axis(side = 2)
    graphics::axis(side = 1)
    graphics::axis(side = 1, at=c(0, 2*nPlanBatch))

    if (is.null(ylab))
      ylab <- "Density"

    graphics::mtext(ylab, side = 2, line = 4, las = 0, cex = cex, adj=0.5)
    graphics::mtext(xlab, side = 1, line = 2.5, las = 1, cex = cex)

    # The part of the last bin of experiments that did not stop
    lastIndex <- plotData[["lastIndex"]]

    graphics::rect(xleft=stopHist[["breaks"]][lastIndex], ybottom=plotData[["lastBottom"]],
         xright=stopHist[["breaks"]][lastIndex+1],
         ytop=plotData[["lastTop"]],
         col=col, border=border)

    graphics::lines(c(nPlan, nPlan), c(0, max(stopHist[["counts"]])), lwd=lwd, lty=2)
  }

  alphaRelevance <- NULL
  relevanceTestSim <- x[["relevanceTestSim"]]
  histRelevance <- NULL
  relevanceTest <- x[["relevanceTest"]]

  if (numSamplePaths > 0) {
    relevanceTest <- plotData[["relevanceTest"]]
    alphaRelevance <- plotData[["alphaRelevance"]]

    nAlt <- plotData[["counts"]][["alt"]]
    nFut <- plotData[["counts"]][["fut"]]
    nNotStopped <- plotData[["counts"]][["not"]]
    nAll <- plotData[["counts"]][["all"]]

    ylim <- plotData[["ylim"]]
    textHeightQuant <- plotData[["textHeightQuant"]]

    if (is.null(xlim))
      xlim <- c(0, nPlanBatch)

    # Draw canvas ----
    #
    oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes()

    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = "",
         cex.lab = cex, cex.axis = cex, las = 1, main=main,
         xaxt = "n", yaxt = "n", bty = "n", type = "p", pch = pch,
         bg = "grey", ...)

    graphics::lines(x=c(0, 1.5*nPlanBatch), y=c(0, 0), col="darkgrey", lwd=lwd, lty=2)

    graphics::lines(x=c(0, 1.5*nPlanBatch), y=log(c(1/alpha, 1/alpha)))

    if (relevanceTest)
      graphics::lines(x=c(0, 1.5*nPlanBatch), y=log(c(alphaRelevance, alphaRelevance)))

    if (relevanceTest) {
      yLabs <- c(1e-24, alphaRelevance, "1", 1/alpha)
      criticalP <- log(c(1e-24, alphaRelevance, 1, 1/alpha))
    } else {
      yLabs <- c(1e-24, alpha, "1", 1/alpha)
      criticalP <- log(c(1e-24, alpha, 1, 1/alpha))
    }

    graphics::axis(side = 2, at = criticalP, tick = TRUE, las = 2,
                   cex.axis = cex, labels = yLabs)
    graphics::axis(side = 1)
    graphics::axis(side = 1, at=c(0, 2*xlim[2]))

    if (is.null(ylab))
      ylab <- "Evidence"

    graphics::mtext(ylab, side = 2, line = 2.5, las = 0, cex = cex, adj=0.25, padj=yLabPAdj)

    if (is.null(xlab))
      xlab <- getSaviLabels(x)[["sampleSizeLong"]]

    graphics::mtext(xlab, side = 1, line = 2.5, las = 1, cex = cex)

    # Draw hist -----
    #
    outcomes <- c("alt", "fut", "not")
    lineColours <- stats::setNames(c(col, underColour, continueColour),
                                   outcomes)
    borderColours <- stats::setNames(
      c(border, underColourBorder, continueColourBorder), outcomes)

    # The histogram of the stopping times, stacked by outcome
    histRects <- plotData[["histRects"]]

    for (i in seq_len(NROW(histRects))) {
      someOutcome <- histRects[["outcome"]][i]

      graphics::rect(histRects[["xmin"]][i], histRects[["ymin"]][i],
           histRects[["xmax"]][i], histRects[["ymax"]][i],
           col = unname(lineColours[someOutcome]),
           border = unname(borderColours[someOutcome]), lwd=2,
           angle = 45, density = density, lty = NULL)
    }

    # The sample paths, with a mark where a threshold was crossed
    pathData <- plotData[["pathData"]]
    endPointData <- plotData[["endPointData"]]

    for (pathId in unique(pathData[["path"]])) {
      somePath <- pathData[pathData[["path"]]==pathId, ]
      someOutcome <- somePath[["outcome"]][1]

      graphics::lines(somePath[["n"]], somePath[["logEvidence"]],
                      col=grDevices::adjustcolor(
                        unname(lineColours[someOutcome]),
                        alpha.f=plotData[["alphaFactor"]][[someOutcome]]),
                      lwd=lwd, lty=1)

      someEnd <- endPointData[endPointData[["path"]]==pathId, ]

      if (NROW(someEnd)==1)
        graphics::points(someEnd[["n"]], someEnd[["logEvidence"]],
               col=unname(borderColours[someOutcome]), pch=pch, lwd=lwd)
    }

    wantQuantiles <- plotData[["wantQuantiles"]]

    if (!is.null(wantQuantiles) && !isFALSE(wantQuantiles)) {
      graphics::mtext("Quantiles [%]", side=2, col=colQuant, cex=cex, adj=0.5, at=textHeightQuant)

      quants <- plotData[["quants"]]
      quantileNames <- plotData[["quantileNames"]]
      quantFut <- plotData[["quantFut"]]

      for (i in seq_along(quants)) {
        if (relevanceTest) {
          graphics::text(quantileNames[i], x=quants[i], y=textHeightQuant,
               col=overColourBorder, cex=legendCexFactor*cex, pos=2)
          graphics::text("+", x=quants[i],
               y=textHeightQuant, col=colQuant, cex=cex)
          graphics::text(quantFut[i], x=quants[i], y=textHeightQuant, col=underColourBorder, cex=legendCexFactor*cex, pos=4)
        } else {
          graphics::text(quantileNames[i], x=quants[i],
               y=textHeightQuant, col=overColourBorder, cex=cex)
        }

        graphics::segments(x0=quants[i], y0=-0.9*log(1/alpha), y1=0.95*textHeightQuant, col=colQuant)
        graphics::text(quants[i], x=quants[i], y=-log(1/alpha), col=colQuant, cex=cex)
      }
    }

    if (wantTitle)
      graphics::mtext(if (!is.null(x[["plotSubtitle"]])) x[["plotSubtitle"]] else
        paste0("True ", names(x[["esMin"]]), " = ", round(x[["esTrue"]], 3)),
            col=colQuant, side=3, line = 1, las = 1,
            cex = cex*legendCexFactor, adj=0)

    if (wantLegend) {

      if (relevanceTest) {
        graphics::mtext(paste0("Alternative: ",
                               round(nAlt/nAll*100, 1), "%"),
              col=border, side=1, line = 4, las = 1,
              cex = cex*legendCexFactor, adj=legendAdjRelevance[1])

        graphics::mtext(paste0("Inferior effect: ",
                               round(nFut/nAll*100, 1), "%"),
              col=underColourBorder, side=1, line = 4, las = 1,
              cex = cex*legendCexFactor, adj=legendAdjRelevance[2])

        graphics::mtext(paste0("No decision: ",
                               round(nNotStopped/nAll*100, 1), "%"),
              col=continueColourBorder, side=1, line = 4, las = 1,
              cex = cex*legendCexFactor, adj=legendAdjRelevance[3])
      } else {
        graphics::mtext(paste0("Alternative: ",
                               round(nAlt/nAll*100, 1), "%"),
              col=border, side=1, line = 4, las = 1,
              cex = cex*legendCexFactor, adj=legendAdj[1])
        graphics::mtext(paste0("No rejection: ",
                               round(nNotStopped/nAll*100, 1), "%"),
              col=continueColourBorder, side=1, line = 4, las = 1,
              cex = cex*legendCexFactor, adj=legendAdj[2])
      }



      # legend("topleft",
      #        legend=c(paste("Alternative: ", round(nAlt/nAll*100, 1), "%"),
      #                 paste("Futility: ", round(nFut/nAll*100, 1), "%"),
      #                 paste("Continued: ", round(nNotStopped/nAll*100, 1)), "%"),
      #        col=c(col, underColour, continueColour),
      #        lty=1, cex=cex, lwd=lwd, box.lty=box.lty, xpd=TRUE)
    }
  }
}





#' Plots the saviTest object for sequential analyses
#'
#' If a relevance test was run, both the e-value and the e-relevance value
#' are shown. If one of the two reaches its threshold (1/alpha and
#' alphaRelevance, respectively) and the other never does, the one that
#' does not is drawn dashed and thinner. If neither or both reach their
#' threshold, both are drawn in full.
#'
#' @inheritParams plot.saviDesign
#'
#' @param fillPlot logical, if TRUE then plot the confidence
#' sequence with a background colour
#' @param switchNFill integer, if \code{is.null(fillPlot)}, then
#' fill if the number of samples is smaller than switchNFill
#' @param logScale logical, if TRUE then plot on the logscale
#' @param switchNLog integer, if \code{is.null(logScale)}, then
#' plot on the log scale if the number of samples is larger
#' than switchNLog
#' @param wantConfSeqPlot logical, if \code{TRUE} then plot the
#' confidence sequence instead of the e-value progression
#' @param add logical, default \code{FALSE} so a new plot is made.
#' If \code{TRUE} and \code{wantConfSeqPlot==FALSE} then adds the e-value
#' progression line to an existing plot. If TRUE and
#' \code{wantConfSeqPlot==TRUE} then adds another anytime-valid confidence
#' sequence.
#' @param h0Colour Colour to indicate the null hypothesis.
#' @param col The colour for filling the anytime-valid confidence interval.
#' @param border The colour to draw the border.
#' @param density the density of shading lines, in lines per inch.
#' The default value of \code{NULL} means that no shading lines are drawn.
#' A zero value of density means no shading nor filling whereas
#' negative values and \code{NA} suppress shading (and so allow colour filling).
#' @param angle the slope of shading lines, given as an angle in degrees
#' (anti-clockwise).
#' @param fillOddEven logical controlling the polygon shading mode: see
#' \code{\link[graphics]{polygon}()} for details. Default \code{FALSE}.
#' @param runningIntersection logical, if \code{TRUE} then plot the running
#' minimum of the upper confidence sequence across time, and the running
#' maximum of the lower confidence sequence across time
#' @param wantRelevance logical, if \code{FALSE}, then don't show the
#' e-values for relevanceTest. Default \code{wantRelevance==NULL}, if
#' \code{designObj[["relevanceTest"]]==TRUE} then relevance e-values tests are shown
#' automatically.
#' @param wantAllocation logical, whether to show for a two-sample test which
#' group each observation came from, see \code{\link{drawAllocationRug}}.
#' Default \code{NULL}: shown if the object holds the order of arrival
#' (\code{groupOrder}), thus, for two-sample tests that were analysed after
#' each observation. Set to \code{FALSE} to turn it off. Objects made with
#' earlier versions do not hold the order of arrival, and are plotted against
#' n1 as before.
#' @param type either "joint" (default), the e-values and, if there is a
#' relevance test, the e-relevance values in one plot; "split", the two in
#' separate panels above each other; or "eValue" or "eRelevance" for one of
#' these panels. The panels are drawn in the style of
#' \code{\link{plot.saviIpdMa}}, see \code{\link{plotSaviTestPanels}}.
#' Ignored for the plot of the confidence sequence, and by the ggplot2
#' version.
#' @param log for the panels of \code{type} "split", "eValue" and
#' "eRelevance": as in base plot, "y" (default) for a log vertical axis, "x",
#' "xy" or "". The joint plot uses \code{logScale}.
#' @param style either \code{NULL} or a list as returned by
#' \code{\link{saviPlotStyle}}, the shared style of the savi plots. The
#' colour arguments, if given, overrule the style. The style can also be set
#' for all plots with \code{options(safestats.plotStyle=saviPlotStyle(...))}.
#' @param xaxt default NULL. If "n" then suppresses plotting of the x-axis.
#' @param yaxt default NULL. If "n" then suppresses plotting of the y-axis.
#'
#' @return Returns nothing just plots
#' @export
#'
plot.saviTest <- function(x, main=NULL, xlab=NULL, ylab=NULL,
                          xlim=NULL, ylim=NULL, lwd=3, cex=1.3,
                          fillPlot=NULL, switchNFill=1e4,
                          logScale=NULL, switchNLog=30,
                          h0Colour="darkgrey",
                          overColour=NULL,
                          overColourBorder=NULL,
                          underColour=NULL,
                          underColourBorder=NULL,
                          continueColour=NULL,
                          continueColourBorder=NULL,
                          style=NULL,
                          col=overColour,
                          border=overColourBorder,
                          wantConfSeqPlot=FALSE, add=FALSE,
                          density=NULL, angle=45,
                          xaxt=NULL, yaxt=NULL,
                          fillOddEven=FALSE, runningIntersection=NULL,
                          wantRelevance=NULL, wantAllocation=NULL,
                          type=c("joint", "split", "eValue", "eRelevance"),
                          log=NULL, ...) {
  # Note: The colours follow the shared style of the savi plots, see
  # saviPlotStyle(), unless they are given
  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  overColour <- style[["overColour"]]
  overColourBorder <- style[["overColourBorder"]]
  underColour <- style[["underColour"]]
  underColourBorder <- style[["underColourBorder"]]
  continueColour <- style[["continueColour"]]
  continueColourBorder <- style[["continueColourBorder"]]

  type <- match.arg(type)

  # Note: What is shown is computed apart from how it is drawn, and shared
  # with ggplotSaviTest()
  plotData <- computeSaviTestPlotData(
    x, "plotType"=if (isTRUE(wantConfSeqPlot)) "confSeq" else
      if (type != "joint") "setup" else "eValue",
    "wantRelevance"=wantRelevance,
    "runningIntersection"=runningIntersection,
    "wantAllocation"=wantAllocation)

  if (is.null(plotData))
    return(invisible(NULL))

  n1Vec <- plotData[["xVec"]]
  eValueVec <- plotData[["eValueVec"]]
  eRelevanceVec <- plotData[["eRelevanceVec"]]
  groupOrder <- plotData[["groupOrder"]]
  isTotalScale <- plotData[["isTotalScale"]]
  wantAllocation <- plotData[["wantAllocation"]]
  runningIntersection <- plotData[["runningIntersection"]]
  relevanceTest <- plotData[["relevanceTest"]]
  alphaRelevance <- plotData[["alphaRelevance"]]
  designObj <- x[["designObj"]]




  if (is.null(xlab)) {
    xlab <- getSaviLabels(x)[["sampleSize"]]
  }



  if (type != "joint" && !isTRUE(wantConfSeqPlot)) {
    plotSaviTestPanels(
      x, "type"=type, "xVec"=n1Vec, "main"=main, "xlab"=xlab, "ylab"=ylab,
      "xlim"=xlim, "ylim"=ylim, "log"=if (is.null(log)) "y" else log,
      "lwd"=lwd, "cex"=cex, "style"=style,
      "wantRelevance"=relevanceTest,
      "wantAllocation"=wantAllocation && !isTRUE(add), ...)

    return(invisible(NULL))
  }

  if (isTRUE(wantConfSeqPlot)) {
    h0 <- plotData[["h0"]]
    upperLine <- plotData[["upperLine"]]
    lowerLine <- plotData[["lowerLine"]]
    isLogrank <- plotData[["isLogrank"]]
    maxBound <- plotData[["maxBound"]]
    minBound <- plotData[["minBound"]]
    maxX <- plotData[["maxX"]]

    if (is.null(fillPlot))
      fillPlot <- if (maxX <= switchNFill) TRUE else FALSE

    if (base::isFALSE(add)) {
      oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes();

      if (is.null(logScale))
        logScale <- if (maxX > switchNLog) TRUE else FALSE

      if (is.null(xlim))
        xlim <- c(0.9, maxX)

      if (isTRUE(logScale)) {
        logPlot <- "x"

        if (xlim[1]==0) xlim[1] <- 0.9

      } else {
        logPlot <- ""
      }

      # Note: A hazard ratio is shown on the log scale
      if (isLogrank)
        logPlot <- paste0(logPlot, "y")

      if (is.null(ylim))
        ylim <- c(minBound, maxBound)

      plot(NULL, xlim=xlim, ylim=ylim,
           type="l", xlab = "", ylab = "", cex.lab = cex,
           cex.axis = cex, xaxt="n", yaxt="n", bty="n", log=logPlot)

      if (is.null(xaxt) || xaxt!="n") graphics::axis(1)
      if (is.null(yaxt) || yaxt!="n") graphics::axis(2)

      if (is.null(ylab))
        ylab <- getSaviLabels(x)[["estimate"]]

      graphics::mtext(ylab, side = 2, line = 4,
                      las = 0, cex = cex, adj=0.5)
      graphics::mtext(xlab, side = 1, line = 2.5,
                      las = 1, cex = cex)
    }

    if (is.null(fillPlot))
      fillPlot <- if (maxX <= switchNFill) TRUE else FALSE



    if (fillPlot) {
      graphics::polygon(c(n1Vec, rev(n1Vec)),
              c(upperLine, rev(lowerLine)),
              col=col, border=border, lwd=lwd,
              density = density, angle=angle,
              fillOddEven=fillOddEven)
    } else {
      graphics::lines(n1Vec, upperLine, col=border, lwd=lwd)
      graphics::lines(n1Vec, lowerLine, col=border, lwd=lwd)
    }

    graphics::lines(c(1, maxX), c(h0, h0), lwd=lwd, lty=2, col=h0Colour)
  }

  # e-value plot
  if (!isTRUE(wantConfSeqPlot)) {
    alpha <- designObj[["alpha"]]
    oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes();

    maxEValue <- plotData[["maxEValue"]]
    minEValue <- plotData[["minEValue"]]

    if (!isTRUE(add)) {
      if (is.null(logScale))
        logScale <- plotData[["logScaleDefault"]]

      logPlot <- if (isTRUE(logScale)) "y" else ""

      maxY <- plotData[["maxY"]]
      minY <- if (isFALSE(logScale)) 0 else plotData[["minY"]]
      maxX <- plotData[["maxX"]]

      # Note: Analyses per batch start at zero, where there is no evidence
      if (is.null(xlim))
        xlim <- c(if (isSaviBatchPath(n1Vec)) 0 else min(n1Vec), maxX)

      if (is.null(ylim))
        ylim <- c(minY, maxY)

      plot(NULL, xlim=xlim, ylim=ylim,
           type="l", xlab = "", ylab = "", cex.lab = cex,
           cex.axis = cex, xaxt="n", yaxt="n", bty="n", log=logPlot)

      threshLine <- c(1/alpha, 1/alpha)
      unitLine <- c(1, 1)

      graphics::lines(c(1, maxX), threshLine, lwd=lwd, lty=2, col="grey40")

      if (maxY/threshLine[1] < 10)
        graphics::lines(c(1, maxX), unitLine, lwd=lwd, lty=3, col="grey60")

      if (relevanceTest)
        graphics::lines(c(1, maxX), c(alphaRelevance, alphaRelevance),
              lwd=lwd, lty=2, col="grey40")

      if (is.null(xaxt) || xaxt!="n") graphics::axis(1)
      if (is.null(yaxt) || yaxt!="n") graphics::axis(2)

      if (is.null(ylab))
        ylab <- "e-value"

      graphics::mtext(ylab, side = 2,
                      line = 4, las = 0, cex = cex, adj=0.5)
      graphics::mtext(xlab, side = 1,
                      line = 2.5, las = 1, cex = cex)
    }

    # Note: A path that never reaches its threshold is drawn dashed and
    # thinner if the other one does reach its threshold. If neither does, or
    # both do, both are drawn in full.
    #
    subdueE <- plotData[["subdueE"]]
    subdueRelevance <- plotData[["subdueRelevance"]]

    # Note: Analyses per batch are drawn as steps, as in the plots of the
    # meta-analyses: the e-value stays where it is until the end of the next
    # batch. Before the first batch there is no evidence, thus, it is one.
    isBatched <- isSaviBatchPath(n1Vec)
    xLine <- if (isBatched) c(0, n1Vec) else n1Vec

    graphics::lines(xLine, if (isBatched) c(1, eValueVec) else eValueVec,
                    col=overColour, type=if (isBatched) "s" else "l",
                    lwd=if (subdueE) lwd/2 else lwd,
                    lty=if (subdueE) 2 else 1)

    if (relevanceTest)
      graphics::lines(xLine, if (isBatched) c(1, eRelevanceVec) else eRelevanceVec,
                      col=underColour, type=if (isBatched) "s" else "l",
                      lwd=if (subdueRelevance) lwd/2 else lwd,
                      lty=if (subdueRelevance) 2 else 1)

    if (isBatched && !isTRUE(add))
      drawBatchBlocks(n1Vec)
  }

  if (wantAllocation && !isTRUE(add))
    drawAllocationRug(x[["nVec"]], groupOrder, cex=cex)
}

#' Helper function: Are the analyses of a path per batch?
#'
#' @param xVec numeric vector, the sample sizes of the analyses.
#'
#' @returns \code{TRUE} if at least one analysis added more than one
#' observation, as with \code{\link{update.saviTest}} per batch.
#' @keywords internal
#'
#' @examples
#' safestats:::isSaviBatchPath(1:10)
#' safestats:::isSaviBatchPath(c(20, 40, 45))
isSaviBatchPath <- function(xVec) {
  length(xVec) > 0 && !anyNA(xVec) && any(diff(c(0, xVec)) > 1)
}

#' Helper function: Draws the batches as blocks at the bottom of a plot
#'
#' One block per batch, from the sample size before the batch to the one
#' after it, in alternating shades. This replaces the tick marks of single
#' observations for analyses per batch.
#'
#' @param xVec numeric vector, the sample sizes at the ends of the batches.
#' @param height numeric, the height of the blocks as fraction of the plot
#' region. Default 0.025.
#'
#' @returns nothing, called for its side effect.
#' @keywords internal
#'
#' @examples
#' plot(c(0, 100), c(0, 1), type="n")
#' safestats:::drawBatchBlocks(c(20, 45, 100))
drawBatchBlocks <- function(xVec, height=0.025) {
  xLeft <- c(0, xVec[-length(xVec)])
  isBatch <- xVec > xLeft

  if (!any(isBatch))
    return(invisible(NULL))

  yRange <- graphics::grconvertY(c(0, height), from="npc", to="user")

  graphics::rect(xLeft[isBatch], yRange[1], xVec[isBatch], yRange[2],
                 col=rep(c("grey35", "grey70"), length.out=sum(isBatch)),
                 border="white", lwd=0.5, xpd=FALSE)

  invisible(NULL)
}

#' Helper function: Plots a savi test with the panels of the meta-analyses
#'
#' Draws the e-values and the e-relevance values of a 'saviTest' object in
#' separate panels, in the style of \code{\link{plot.saviIpdMa}}: step
#' functions on a log axis, the region in which the threshold is reached
#' shaded, a square at the first crossing, and coloured by outcome. Called by
#' \code{\link{plot.saviTest}} with \code{type} "split", "eValue" or
#' "eRelevance".
#'
#' @inheritParams plot.saviTest
#' @inheritParams plotSaviMetaPanels
#' @param xVec numeric vector, the sample sizes on the horizontal axis.
#' @param wantRelevance logical, whether the object has e-relevance values
#' that should be shown.
#' @param wantAllocation logical, whether to show the order of arrival.
#'
#' @return Returns nothing, called for its side effect.
#' @export
#'
#' @examples
#' designObj <- designSaviT(deltaMin=0.5, relevanceTest=TRUE,
#'                          alphaRelevance=0.05, testType="oneSample")
#' set.seed(1)
#' result <- saviTTest(rnorm(60, 0.4), designObj=designObj)
#' plot(result, type="split")
plotSaviTestPanels <- function(x, type=c("split", "eValue", "eRelevance"),
                               xVec, main=NULL, xlab=NULL, ylab=NULL,
                               xlim=NULL, ylim=NULL, log="y", lwd=3, cex=1.3,
                               style=NULL, wantRelevance=FALSE,
                               wantAllocation=FALSE, ...) {
  type <- match.arg(type)
  designObj <- x[["designObj"]]

  if (type=="eRelevance" && !wantRelevance) {
    warning("Can't plot. No e-relevance values available.")
    return(invisible(NULL))
  }

  toPlotValue <- function(values) logEToPlotValue(log(values))
  panels <- list()

  if (type %in% c("split", "eValue")) {
    panels[["eValue"]] <- list(
      "metaX"=xVec, "metaY"=toPlotValue(x[["eValueVec"]]), "units"=list(),
      "metaThreshold"=1/designObj[["alpha"]], "unitThreshold"=NULL,
      "upper"=TRUE, "metaValue"=unname(x[["eValue"]]),
      "ylab"=if (is.null(ylab)) "e-value" else ylab, "metaName"="e-value",
      "thresholdName"="1/alpha", "conclusionLabel"="reject the null")
  }

  if (type %in% c("split", "eRelevance") && wantRelevance) {
    panels[["eRelevance"]] <- list(
      "metaX"=xVec, "metaY"=toPlotValue(x[["eRelevanceVec"]]),
      "units"=list(),
      "metaThreshold"=designObj[["relevanceTestSim"]][["alpha"]],
      "unitThreshold"=NULL, "upper"=FALSE,
      "metaValue"=unname(x[["eRelevance"]]),
      "ylab"=if (is.null(ylab) || type=="split") "e-relevance" else ylab,
      "metaName"="e-relevance", "thresholdName"="alphaRelevance",
      "conclusionLabel"="not relevant")
  }

  afterPanels <- NULL

  if (isTRUE(wantAllocation))
    afterPanels <- function()
      drawAllocationRug(x[["nVec"]], x[["groupOrder"]], cex=cex,
                        keyLine=3)

  # Note: The path of the engine is twice as wide as lwd
  plotSaviMetaPanels(
    panels, "xEnd"=max(xVec, na.rm=TRUE), "log"=log, "main"=main,
    "xlab"=xlab, "xlim"=xlim, "ylim"=ylim, "lwd"=lwd/2, "cex"=cex,
    "style"=style, "unitDisplay"="none", "afterPanels"=afterPanels, ...)

  return(invisible(NULL))
}

#' Helper function: Shows the order of arrival of two groups in a plot
#'
#' Adds to an existing plot of a two-sample savi test which group each
#' observation came from. Up to maxTicks observations this is a rug along
#' the horizontal axis: a tick pointing into the plot for an observation of
#' the first group (x), and a tick pointing out of the plot for an
#' observation of the second group (y). For more observations the rug would
#' turn into a bar, and instead a strip of ticks is shown that is darker the
#' larger the share of the first group among the observations at that point
#' of the axis.
#'
#' The e-value is a function of the data of both groups, and cannot be split
#' into a part due to each group. The rug therefore only shows when the
#' observations of each group came in, which explains flat stretches and
#' jumps of the path.
#'
#' @param nVec integer vector, the total sample sizes at which the test was
#' run.
#' @param groupOrder integer vector with entries 1 and 2, the group of each
#' observation in the order of arrival.
#' @param maxTicks integer, the largest number of observations for which
#' the rug is drawn.
#' @param groupColours two colours, for the first and the second group.
#' @param tickSize positive numeric, the length of a tick as a fraction of
#' the height of the plot.
#' @param cex numeric, the character expansion of the plot.
#' @param wantKey logical, if \code{TRUE} (default) a one-line key is put in
#' the lower right margin.
#' @param keyLine numeric, the margin line of the key.
#'
#' @return Returns nothing, called for its side effect.
#' @export
#'
#' @examples
#' plot(1:8, cumsum(c(0, 0, 1, 0, 2, 1, 0, 1)), type="s", bty="n")
#' drawAllocationRug(1:8, c(2, 2, 1, 2, 1, 1, 2, 1))
drawAllocationRug <- function(nVec, groupOrder, maxTicks=200,
                              groupColours=c("grey25", "grey60"),
                              tickSize=0.025, cex=1, wantKey=TRUE,
                              keyLine=3.6) {
  if (is.null(nVec) || is.null(groupOrder) || length(nVec) != length(groupOrder))
    return(invisible(NULL))

  if (length(nVec) <= maxTicks) {
    suppressWarnings({
      graphics::rug(nVec[groupOrder==1], side=1, ticksize=tickSize,
                    col=groupColours[1], lwd=1.5, quiet=TRUE)
      graphics::rug(nVec[groupOrder==2], side=1, ticksize=-tickSize,
                    col=groupColours[2], lwd=1.5, quiet=TRUE)
    })

    keyText <- "Arrivals: tick up = x, tick down = y"
  } else {
    nBins <- 100
    binIndex <- cut(nVec, breaks=nBins, labels=FALSE)
    binShare <- tapply(groupOrder==1, binIndex, mean)
    binMid <- tapply(nVec, binIndex, mean)

    suppressWarnings(
      graphics::rug(binMid, side=1, ticksize=tickSize,
                    col=grDevices::grey(0.9-0.75*binShare), lwd=3,
                    quiet=TRUE)
    )

    keyText <- "Arrivals: darker = larger share of x"
  }

  if (wantKey)
    graphics::mtext(keyText, side=1, line=keyLine, adj=1, cex=0.6*cex,
                    col="grey40")

  return(invisible(NULL))
}

# ggplot2 versions -----

#' ggplot2 version of plot.saviTest
#'
#' Plots either the sequence of e-values or the confidence sequence of a
#' saviTest object using ggplot2. Returns a ggplot object, so the plot can be
#' further modified with the usual `+` syntax.
#'
#' @rdname plot.saviTest
#' @inheritParams plot.saviTest
#'
#' @param add either \code{FALSE} (default) or an existing ggplot object to which the
#' layers are added (the ggplot analogue of \code{add=TRUE} in base graphics). If
#' \code{TRUE} is passed, the last plot \code{ggplot2::last_plot()} is used.
#' @param xStart where the x-axis starts when \code{xlim} is not given.
#' Defaults to 1 on a log scale and 0 otherwise.
#'
#' @return a ggplot object.
#' @export
ggplotSaviTest <- function(x, main=NULL, xlab=NULL, ylab=NULL,
                           xlim=NULL, ylim=NULL, xStart=NULL, lwd=3, cex=1.3,
                           fillPlot=NULL, switchNFill=1e4,
                           logScale=NULL, switchNLog=30,
                           h0Colour="darkgrey",
                           overColour=NULL,
                           overColourBorder=NULL,
                           underColour=NULL,
                           underColourBorder=NULL,
                           continueColour=NULL,
                           continueColourBorder=NULL,
                           style=NULL,
                           col=overColour,
                           border=overColourBorder,
                           wantConfSeqPlot=FALSE, add=FALSE,
                           density=NULL, angle=45,
                           xaxt=NULL, yaxt=NULL,
                           fillOddEven=FALSE, runningIntersection=NULL,
                           wantRelevance=NULL, wantAllocation=NULL,
                           ...) {
  # Note: The colours follow the shared style of the savi plots, see
  # saviPlotStyle(), unless they are given
  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  overColour <- style[["overColour"]]
  overColourBorder <- style[["overColourBorder"]]
  underColour <- style[["underColour"]]
  underColourBorder <- style[["underColourBorder"]]
  continueColour <- style[["continueColour"]]
  continueColourBorder <- style[["continueColourBorder"]]

  if (!requireNamespace("ggplot2", quietly=TRUE))
    saviStop("Package 'ggplot2' is needed for this function.")

  # Note: What is shown is computed apart from how it is drawn, and shared
  # with plot.saviTest()
  plotData <- computeSaviTestPlotData(
    x, "plotType"=if (isTRUE(wantConfSeqPlot)) "confSeq" else "eValue",
    "wantRelevance"=wantRelevance,
    "runningIntersection"=runningIntersection,
    "wantAllocation"=wantAllocation)

  if (is.null(plotData))
    return(invisible(NULL))

  n1Vec <- plotData[["xVec"]]
  eValueVec <- plotData[["eValueVec"]]
  eRelevanceVec <- plotData[["eRelevanceVec"]]
  groupOrder <- plotData[["groupOrder"]]
  isTotalScale <- plotData[["isTotalScale"]]
  wantAllocation <- plotData[["wantAllocation"]]
  runningIntersection <- plotData[["runningIntersection"]]
  relevanceTest <- plotData[["relevanceTest"]]
  alphaRelevance <- plotData[["alphaRelevance"]]
  designObj <- x[["designObj"]]


  # base lwd is in units of 1/96 inch, ggplot2 linewidth in mm
  lineWidth <- lwd/ggplot2::.pt

  if (isTRUE(add))
    add <- ggplot2::last_plot()

  isNewPlot <- !inherits(add, "ggplot")



  if (is.null(xlab)) {
    xlab <- getSaviLabels(x)[["sampleSize"]]
  }

  if (isNewPlot) {
    # Mimic bty="n": no frame, and axis lines capped at the outer ticks so
    # they don't meet in a corner, as with graphics::axis()
    p <- ggplot2::ggplot() +
      ggplot2::theme_classic(base_size=11*cex) +
      ggplot2::theme(panel.border=ggplot2::element_blank(),
                     panel.background=ggplot2::element_blank(),
                     plot.background=ggplot2::element_blank(),
                     axis.title.y=ggplot2::element_text(margin=ggplot2::margin(r=10))) +
      ggplot2::guides(x=ggplot2::guide_axis(cap="both"),
                      y=ggplot2::guide_axis(cap="both"))

    if (!is.null(xaxt) && xaxt=="n")
      p <- p + ggplot2::theme(axis.text.x=ggplot2::element_blank(),
                              axis.ticks.x=ggplot2::element_blank(),
                              axis.line.x=ggplot2::element_blank())

    if (!is.null(yaxt) && yaxt=="n")
      p <- p + ggplot2::theme(axis.text.y=ggplot2::element_blank(),
                              axis.ticks.y=ggplot2::element_blank(),
                              axis.line.y=ggplot2::element_blank())

    if (!is.null(main))
      p <- p + ggplot2::ggtitle(main)
  } else {
    p <- add
  }

  if (isTRUE(wantConfSeqPlot)) {
    h0 <- plotData[["h0"]]
    upperLine <- plotData[["upperLine"]]
    lowerLine <- plotData[["lowerLine"]]
    isLogrank <- plotData[["isLogrank"]]
    maxBound <- plotData[["maxBound"]]
    minBound <- plotData[["minBound"]]
    maxX <- plotData[["maxX"]]

    if (is.null(fillPlot))
      fillPlot <- if (maxX <= switchNFill) TRUE else FALSE



    plotData <- data.frame("n1"=n1Vec, "lower"=lowerLine, "upper"=upperLine)

    if (fillPlot) {
      p <- p + ggplot2::geom_ribbon(data=plotData,
                                    ggplot2::aes(x=.data[["n1"]],
                                                 ymin=.data[["lower"]],
                                                 ymax=.data[["upper"]]),
                                    fill=col, colour=border,
                                    linewidth=lineWidth)
    } else {
      p <- p +
        ggplot2::geom_line(data=plotData,
                           ggplot2::aes(x=.data[["n1"]], y=.data[["upper"]]),
                           colour=border, linewidth=lineWidth) +
        ggplot2::geom_line(data=plotData,
                           ggplot2::aes(x=.data[["n1"]], y=.data[["lower"]]),
                           colour=border, linewidth=lineWidth)
    }

    p <- p + ggplot2::annotate("segment", x=1, xend=maxX, y=h0, yend=h0,
                               linewidth=lineWidth, linetype="dashed",
                               colour=h0Colour)

    if (isNewPlot) {
      if (is.null(logScale))
        logScale <- if (maxX > switchNLog) TRUE else FALSE

      xAxis <- makeAxisLimitsAndBreaks(xlim, defaultLim=c(NA, maxX),
                                       logScale=logScale, start=xStart)
      yAxis <- makeAxisLimitsAndBreaks(ylim, defaultLim=c(minBound, maxBound),
                                       logScale=isLogrank)

      if (isTRUE(logScale))
        p <- p + ggplot2::scale_x_log10(breaks=xAxis[["breaks"]])
      else
        p <- p + ggplot2::scale_x_continuous(breaks=xAxis[["breaks"]])

      if (isLogrank)
        p <- p + ggplot2::scale_y_log10(breaks=yAxis[["breaks"]])
      else
        p <- p + ggplot2::scale_y_continuous(breaks=yAxis[["breaks"]])

      if (is.null(ylab))
        ylab <- getSaviLabels(x)[["estimate"]]

      # coord_cartesian zooms instead of dropping data outside the limits,
      # which mimics base graphics clipping
      p <- p + ggplot2::coord_cartesian(xlim=xAxis[["limits"]],
                                        ylim=yAxis[["limits"]]) +
        ggplot2::labs(x=xlab, y=ylab)
    }

    if (wantAllocation && isNewPlot)
      p <- p + ggplot2::geom_rug(
        data=data.frame("n1"=x[["nVec"]],
                        "group"=factor(groupOrder, levels=1:2, labels=c("x", "y"))),
        ggplot2::aes(x=.data[["n1"]], colour=.data[["group"]]),
        sides="b", inherit.aes=FALSE) +
        ggplot2::scale_colour_manual(values=c("x"="grey25", "y"="grey60"),
                                     name="Arrivals")

    return(p)
  }

  # e-value plot
  alpha <- designObj[["alpha"]]

  maxEValue <- plotData[["maxEValue"]]
  minEValue <- plotData[["minEValue"]]

  if (isNewPlot) {
    if (is.null(logScale))
      logScale <- plotData[["logScaleDefault"]]

    maxY <- plotData[["maxY"]]
    minY <- if (isFALSE(logScale)) 0 else plotData[["minY"]]
    maxX <- plotData[["maxX"]]

    xAxis <- makeAxisLimitsAndBreaks(xlim, defaultLim=c(NA, maxX), start=xStart)
    yAxis <- makeAxisLimitsAndBreaks(ylim, defaultLim=c(minY, maxY),
                                     logScale=logScale)

    threshValue <- 1/alpha

    p <- p + ggplot2::annotate("segment", x=1, xend=maxX,
                               y=threshValue, yend=threshValue,
                               linewidth=lineWidth, linetype="dashed",
                               colour="grey40")

    if (maxY/threshValue < 10)
      p <- p + ggplot2::annotate("segment", x=1, xend=maxX, y=1, yend=1,
                                 linewidth=lineWidth, linetype="dotted",
                                 colour="grey60")

    if (relevanceTest)
      p <- p + ggplot2::annotate("segment", x=1, xend=maxX,
                                 y=alphaRelevance, yend=alphaRelevance,
                                 linewidth=lineWidth, linetype="dashed",
                                 colour="grey40")

    p <- p + ggplot2::scale_x_continuous(breaks=xAxis[["breaks"]])

    if (isTRUE(logScale))
      p <- p + ggplot2::scale_y_log10(breaks=yAxis[["breaks"]])
    else
      p <- p + ggplot2::scale_y_continuous(breaks=yAxis[["breaks"]])

    if (is.null(ylab))
      ylab <- "e-value"

    p <- p + ggplot2::coord_cartesian(xlim=xAxis[["limits"]],
                                      ylim=yAxis[["limits"]]) +
      ggplot2::labs(x=xlab, y=ylab)
  }

  # Note: Analyses per batch are drawn as steps, as in the base plot
  isBatched <- isSaviBatchPath(n1Vec)
  drawPath <- if (isBatched) ggplot2::geom_step else ggplot2::geom_line

  plotData <- if (isBatched)
    data.frame("n1"=c(0, n1Vec), "eValue"=c(1, eValueVec)) else
      data.frame("n1"=n1Vec, "eValue"=eValueVec)

  p <- p + drawPath(data=plotData,
                    ggplot2::aes(x=.data[["n1"]], y=.data[["eValue"]]),
                    linewidth=lineWidth, colour=overColour)

  if (relevanceTest) {
    relevanceData <- if (isBatched)
      data.frame("n1"=c(0, n1Vec), "eValue"=c(1, eRelevanceVec)) else
        data.frame("n1"=n1Vec, "eValue"=eRelevanceVec)

    p <- p + drawPath(data=relevanceData,
                      ggplot2::aes(x=.data[["n1"]], y=.data[["eValue"]]),
                      linewidth=lineWidth, colour=underColour)
  }

  if (wantAllocation && isNewPlot)
    p <- p + ggplot2::geom_rug(
      data=data.frame("n1"=x[["nVec"]],
                      "group"=factor(groupOrder, levels=1:2, labels=c("x", "y"))),
      ggplot2::aes(x=.data[["n1"]], colour=.data[["group"]]),
      sides="b", inherit.aes=FALSE) +
      ggplot2::scale_colour_manual(values=c("x"="grey25", "y"="grey60"),
                                   name="Arrivals")

  return(p)
}


#' Helper function to make axis limits and breaks for ggplot
#'
# Limits and breaks for one axis. A user-supplied lim is used as is. Otherwise
# defaultLim (first entry NA means "use start") is extended to the outermost
# breaks, so that the capped axis line covers the whole range, and the first
# break is put at start.
#'
#' @param lim vector of limits
#' @param defaultLim vector of limits
#' @param logScale logical, \code{TRUE} or \code{FALSE}
#' @param start numeric, default \code{NULL} then 0 for normal and 1 for log scale
#'
#' @returns list with limits and breaks
#' @export
#'
#' @examples
#' makeAxisLimitsAndBreaks(c(1,1))
makeAxisLimitsAndBreaks <- function(
    lim, defaultLim, logScale=FALSE, start=NULL) {

  extend <- is.null(lim)

  if (extend) {
    if (is.null(start))
      start <- if (isTRUE(logScale)) 1 else 0

    if (isTRUE(logScale) && start <= 0)
      start <- 1

    lim <- defaultLim

    if (is.na(lim[1]))
      lim[1] <- start
    else
      start <- NULL
  } else {
    start <- NULL
  }

  if (isTRUE(logScale)) {
    logLim <- log10(lim)
    lo <- if (is.null(start)) floor(logLim[1]) else logLim[1]
    hi <- ceiling(logLim[2])
    step <- max(1, ceiling((hi-lo)/6))
    breaks <- 10^seq(lo, by=step, length.out=ceiling((hi-lo)/step)+1)

    # Rather than a whole extra decade, end at the first 1, 2 or 5 times a
    # power of ten above the data, e.g. 1, 10, 100, 200 for data up to 180
    if (extend) {
      niceValues <- c(1, 2, 5, 10)*10^floor(logLim[2])
      upper <- niceValues[niceValues >= lim[2]*(1-1e-8)][1]
      breaks <- unique(c(breaks[breaks < upper], upper))
    }
  } else {
    breaks <- pretty(lim)

    if (!is.null(start))
      breaks[1] <- start
  }

  if (extend)
    lim <- range(breaks)
  else
    breaks <- breaks[breaks >= lim[1] & breaks <= lim[2]]

  list("limits"=lim, "breaks"=breaks)
}

#' ggplot2 version of plot.saviDesign
#'
#' Plots the saviDesign object for designs with sample paths using ggplot2.
#' Takes the same arguments as plot.saviDesign, but returns a ggplot object,
#' so the plot can be further modified with the usual `+` syntax.
#'
#' Differences with the base graphics version:
#' * The percentages of stopped sample paths are shown as a ggplot2 legend
#'   below the plot. Hence, \code{legendAdj} and \code{legendAdjRelevance} are ignored.
#' * The `Quantiles [\%]` label is drawn inside the plot at the top left.
#' * The "True ..." text is the subtitle, and \code{main} the title.
#' * \code{density} is ignored, as hatching is not supported by ggplot2 (see the
#'   ggpattern package), and so is \code{yLabPAdj}.
#'
#' @rdname plot.saviDesign
#'
#' @return a ggplot object, or NULL if the design has no sample paths.
#' @export
ggplotSaviDesign <- function(x, main=NULL, xlab=NULL, ylab=NULL,
                             xlim=NULL, ylim=NULL, maxNBins=40,
                             numSamplePaths=100, wantStepLines=FALSE,
                             wantQuantiles=NULL,
                             breaks=NULL, lwd=2, pch=15,
                             colQuant="#AA0000",
                             overColour=NULL,
                             overColourBorder=NULL,
                             underColour=NULL,
                             underColourBorder=NULL,
                             continueColour=NULL,
                             continueColourBorder=NULL,
                             style=NULL,
                             histInnerColour=col,
                             col=overColour,
                             border=overColourBorder,
                             cex=1.3, yLabPAdj=-1,
                             wantNotStoppedHist=FALSE,
                             wantNotStoppedSamplePaths=TRUE,
                             wantLegend=TRUE,
                             legendAdjRelevance=c(-0.1, 0.5, 1),
                             legendAdj=c(0.2, 0.8),
                             legendCexFactor=0.85,
                             histFewestAtTop=FALSE,
                             density=NULL, wantTitle=TRUE, ...) {
  # Note: The colours follow the shared style of the savi plots, see
  # saviPlotStyle(), unless they are given
  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  overColour <- style[["overColour"]]
  overColourBorder <- style[["overColourBorder"]]
  underColour <- style[["underColour"]]
  underColourBorder <- style[["underColourBorder"]]
  continueColour <- style[["continueColour"]]
  continueColourBorder <- style[["continueColourBorder"]]

  if (!requireNamespace("ggplot2", quietly=TRUE))
    saviStop("Package 'ggplot2' is needed for this function.")

  # Note: What the plot needs from the design object is derived in one
  # place, for the base and the ggplot2 version alike
  plotSetup <- computeSaviDesignPlotSetup(x)

  if (is.null(plotSetup))
    return()

  x <- plotSetup[["x"]]
  designScenario <- plotSetup[["designScenario"]]
  alpha <- plotSetup[["alpha"]]
  nPlan <- plotSetup[["nPlan"]]
  allocation <- plotSetup[["allocation"]]
  isTotalScale <- plotSetup[["isTotalScale"]]
  nPlanBatch <- plotSetup[["nPlanBatch"]]
  breakVector <- plotSetup[["breakVector"]]
  stoppingTimes <- plotSetup[["stoppingTimes"]]

  # Note: What is shown is computed apart from how it is drawn, and shared
  # with the base version of this plot
  plotData <- computeSaviDesignPlotData(
    x, "numSamplePaths"=numSamplePaths, "breaks"=breaks,
    "maxNBins"=maxNBins, "ylim"=ylim, "wantQuantiles"=wantQuantiles,
    "wantNotStoppedHist"=wantNotStoppedHist,
    "wantNotStoppedSamplePaths"=wantNotStoppedSamplePaths,
    "histFewestAtTop"=histFewestAtTop, "wantStepLines"=wantStepLines,
    "plotSetup"=plotSetup)


  # base lwd is in units of 1/96 inch, ggplot2 linewidth in mm, and base text
  # sizes are relative to the 11pt base_size of the theme
  lineWidth <- lwd/ggplot2::.pt
  thinLineWidth <- 1/ggplot2::.pt
  textSize <- 11*cex/ggplot2::.pt

  # Mimic bty="n": no frame, and axis lines that end at the outer ticks
  p <- ggplot2::ggplot() +
    ggplot2::theme_classic(base_size=11*cex) +
    ggplot2::theme(panel.border=ggplot2::element_blank(),
                   panel.background=ggplot2::element_blank(),
                   axis.title.y=ggplot2::element_text(margin=ggplot2::margin(r=10)))

  if (numSamplePaths==0) {
    stopHist <- plotData[["stopHist"]]
    histBreaks <- stopHist[["breaks"]]
    histData <- plotData[["histData"]]
    lastIndex <- plotData[["lastIndex"]]
    lastBottom <- plotData[["lastBottom"]]

    if (is.null(xlab))
      xlab <- "Stopping times"

    if (is.null(ylab))
      ylab <- "Density"

    xAxis <- makeAxisLimitsAndBreaks(xlim, defaultLim=c(NA, max(histBreaks)),
                                     start=min(0, histBreaks[1]))
    yAxis <- makeAxisLimitsAndBreaks(ylim, defaultLim=c(0, max(stopHist[["density"]])))

    p <- p +
      ggplot2::geom_rect(data=histData,
                         ggplot2::aes(xmin=.data[["xmin"]], xmax=.data[["xmax"]],
                                      ymin=0, ymax=.data[["density"]]),
                         fill=histInnerColour, colour=border,
                         linewidth=lineWidth) +
      ggplot2::annotate("rect",
                        xmin=histBreaks[lastIndex], xmax=histBreaks[lastIndex+1],
                        ymin=lastBottom, ymax=stopHist[["density"]][lastIndex],
                        fill=col, colour=border, linewidth=thinLineWidth) +
      ggplot2::annotate("segment", x=nPlan, xend=nPlan, y=0, yend=Inf,
                        linewidth=lineWidth, linetype="dashed") +
      ggplot2::scale_x_continuous(breaks=xAxis[["breaks"]]) +
      ggplot2::scale_y_continuous(breaks=yAxis[["breaks"]]) +
      ggplot2::guides(x=ggplot2::guide_axis(cap="both"),
                      y=ggplot2::guide_axis(cap="both")) +
      ggplot2::coord_cartesian(xlim=xAxis[["limits"]], ylim=yAxis[["limits"]]) +
      ggplot2::labs(title=main, x=xlab, y=ylab)

    return(p)
  }

  if (numSamplePaths < 0)
    return()

  relevanceTest <- plotData[["relevanceTest"]]
  alphaRelevance <- plotData[["alphaRelevance"]]

  nAlt <- plotData[["counts"]][["alt"]]
  nFut <- plotData[["counts"]][["fut"]]
  nNotStopped <- plotData[["counts"]][["not"]]
  nAll <- plotData[["counts"]][["all"]]

  ylim <- plotData[["ylim"]]
  textHeightQuant <- plotData[["textHeightQuant"]]

  # Reference lines ----
  #
  p <- p +
    ggplot2::annotate("segment", x=0, xend=1.5*nPlanBatch, y=0, yend=0,
                      colour="darkgrey", linewidth=lineWidth, linetype="dashed") +
    ggplot2::annotate("segment", x=0, xend=1.5*nPlanBatch,
                      y=log(1/alpha), yend=log(1/alpha), linewidth=thinLineWidth)

  if (relevanceTest)
    p <- p + ggplot2::annotate("segment", x=0, xend=1.5*nPlanBatch,
                               y=log(alphaRelevance), yend=log(alphaRelevance),
                               linewidth=thinLineWidth)

  # Draw hist -----
  #
  outcomes <- c("alt", "fut", "not")
  lineColours <- c(col, underColour, continueColour)
  borderColours <- c(border, underColourBorder, continueColourBorder)

  histRects <- plotData[["histRects"]]

  if (!is.null(histRects)) {
    histRects[["fill"]] <- lineColours[match(histRects[["outcome"]], outcomes)]
    histRects[["border"]] <-
      borderColours[match(histRects[["outcome"]], outcomes)]
  }

  if (!is.null(histRects))
    p <- p + ggplot2::geom_rect(data=histRects,
                                ggplot2::aes(xmin=.data[["xmin"]], xmax=.data[["xmax"]],
                                             ymin=.data[["ymin"]], ymax=.data[["ymax"]]),
                                fill=histRects[["fill"]], colour=histRects[["border"]],
                                linewidth=2/ggplot2::.pt)

  # Draw sample paths -----
  #
  pathData <- plotData[["pathData"]]
  endPointData <- plotData[["endPointData"]]

  pathColours <- lineColours

  for (i in 1:3) {
    someAlphaFactor <- plotData[["alphaFactor"]][[outcomes[i]]]

    if (someAlphaFactor < 1)
      pathColours[i] <- grDevices::adjustcolor(lineColours[i],
                                               alpha.f=someAlphaFactor)
  }

  if (!is.null(endPointData))
    endPointData[["border"]] <-
      borderColours[match(endPointData[["outcome"]], outcomes)]

  if (!is.null(pathData)) {
    legendOutcomes <- plotData[["legendOutcomes"]]
    legendLabels <- plotData[["legendLabels"]]

    p <- p +
      ggplot2::geom_path(data=pathData,
                         ggplot2::aes(x=.data[["n"]], y=.data[["logEvidence"]],
                                      group=.data[["path"]],
                                      colour=.data[["outcome"]]),
                         linewidth=lineWidth) +
      ggplot2::scale_colour_manual(
        values=stats::setNames(pathColours, outcomes),
        limits=outcomes, breaks=legendOutcomes, labels=legendLabels,
        name=NULL,
        guide=ggplot2::guide_legend(
          override.aes=list(colour=borderColours[match(legendOutcomes, outcomes)])))
  }

  if (!is.null(endPointData))
    p <- p + ggplot2::geom_point(data=endPointData,
                                 ggplot2::aes(x=.data[["n"]], y=.data[["logEvidence"]]),
                                 colour=endPointData[["border"]], shape=pch, size=2)

  # Quantiles -----
  #
  wantQuantiles <- plotData[["wantQuantiles"]]

  if (!is.null(wantQuantiles) && !isFALSE(wantQuantiles)) {
    p <- p + ggplot2::annotate("text", x=-Inf, y=textHeightQuant,
                               label="Quantiles [%]", hjust=0,
                               colour=colQuant, size=textSize)

    quants <- plotData[["quants"]]
    quantileNames <- plotData[["quantileNames"]]

    if (length(quants) >= 1) {
      if (relevanceTest) {
        quantFut <- plotData[["quantFut"]]

        # The spaces mimic pos=2 and pos=4 of graphics::text()
        p <- p +
          ggplot2::annotate("text", x=quants, y=textHeightQuant,
                            label=paste0(quantileNames, "  "), hjust=1,
                            colour=overColourBorder, size=legendCexFactor*textSize) +
          ggplot2::annotate("text", x=quants, y=textHeightQuant, label="+",
                            colour=colQuant, size=textSize) +
          ggplot2::annotate("text", x=quants, y=textHeightQuant,
                            label=paste0("  ", quantFut), hjust=0,
                            colour=underColourBorder, size=legendCexFactor*textSize)
      } else {
        p <- p + ggplot2::annotate("text", x=quants, y=textHeightQuant,
                                   label=quantileNames,
                                   colour=overColourBorder, size=textSize)
      }

      # TODO(Alexander): perhaps change the lower position as minimum of -log(1/alpha) and log(beta)
      #
      p <- p +
        ggplot2::annotate("segment", x=quants, xend=quants,
                          y=-0.9*log(1/alpha), yend=0.95*textHeightQuant,
                          colour=colQuant, linewidth=thinLineWidth) +
        ggplot2::annotate("text", x=quants, y=-log(1/alpha), label=quants,
                          colour=colQuant, size=textSize)
    }
  }

  # Axes and labels -----
  #
  if (is.null(xlab))
    xlab <- getSaviLabels(x)[["sampleSizeLong"]]

  if (is.null(ylab))
    ylab <- "Evidence"

  criticalE <- c(if (relevanceTest) alphaRelevance else alpha, 1, 1/alpha)

  xAxis <- makeAxisLimitsAndBreaks(xlim, defaultLim=c(NA, nPlanBatch), start=0)

  # Note: A one-way design shows the effect on the scale on which it was given
  subtitle <- if (wantTitle) {
    if (!is.null(x[["plotSubtitle"]])) x[["plotSubtitle"]] else
      paste0("True ", names(x[["esMin"]]), " = ", round(x[["esTrue"]], 3))
  }

  # The y-axis line runs from the bottom up to 1/alpha, the x-axis line from 0
  # to the right, as in the base graphics version
  p <- p +
    ggplot2::scale_x_continuous(breaks=xAxis[["breaks"]]) +
    ggplot2::scale_y_continuous(breaks=log(criticalE),
                                labels=as.character(criticalE)) +
    ggplot2::guides(x=ggplot2::guide_axis(cap="lower"),
                    y=ggplot2::guide_axis(cap="upper")) +
    ggplot2::coord_cartesian(xlim=xAxis[["limits"]], ylim=ylim) +
    ggplot2::labs(title=main, subtitle=subtitle, x=xlab, y=ylab) +
    ggplot2::theme(axis.title.y=ggplot2::element_text(hjust=0.25,
                                                      margin=ggplot2::margin(r=10)),
                   plot.subtitle=ggplot2::element_text(colour=colQuant,
                                                       size=ggplot2::rel(legendCexFactor)),
                   legend.position=if (wantLegend) "bottom" else "none",
                   legend.text=ggplot2::element_text(size=ggplot2::rel(legendCexFactor)))

  return(p)
}

#' Helper function: Formats a vector with one entry per group for printing
#'
#' With many groups only the first entries are shown.
#'
#' @param values numeric vector with one entry per group.
#' @param digits number of significant digits.
#' @param maxShown integer, the largest number of entries that is shown.
#'
#' @returns a character string.
#' @keywords internal
#'
#' @examples
#' safestats:::formatSaviGroupVector(c(52, 52, 52))
#' safestats:::formatSaviGroupVector(c(120, 60, 60, 60, 60, 60, 60, 60, 60))
formatSaviGroupVector <- function(values, digits=getOption("digits"), maxShown=6L) {
  values <- unname(values)
  K <- length(values)

  if (K > 1L && isTRUE(all.equal(values, rep(values[1L], K))))
    return(paste0(format(values[1L], digits=digits), " in each of the ", K, " groups"))

  shown <- vapply(values[seq_len(min(K, maxShown))], format, character(1), digits=digits)

  if (K > maxShown)
    return(paste0(paste(shown, collapse=", "), ", ... (", K, " groups)"))

  paste(shown, collapse=", ")
}

#' Helper function: Prints the design of a savi one-way anova or ancova
#'
#' The sample sizes of a one-way design are totals over the groups, with
#' one line for the sizes per group that stays short with many groups.
#'
#' @inheritParams print.saviDesign
#'
#' @return x, invisibly. Called for side effects.
#' @keywords internal
#'
#' @examples
#' safestats:::printSaviOneWayDesign(designSaviAnova(deltaMin=0.5, K=8))
printSaviOneWayDesign <- function(x, digits=getOption("digits"), prefix="\t", ...) {
  designObj <- x
  formatOne <- function(value) format(value, digits=digits)
  withTwoSe <- function(value, twoSe) {
    if (is.null(twoSe) || is.na(twoSe)) formatOne(value)
    else paste0(formatOne(value), "\U00B1", format(twoSe, digits=2L))
  }
  seName <- function(name, twoSe) {
    if (is.null(twoSe) || is.na(twoSe)) name else paste0(name, "\U00B1", "2se")
  }

  analysisName <- paste0(getNameTestType("testType"=designObj[["testType"]],
                                         "testName"=designObj[["testName"]]),
                         " Design")

  cat("\n")
  cat(strwrap(analysisName, prefix = prefix), sep = "\n")
  cat("\n")

  displayList <- list()
  K <- designObj[["K"]]
  nPlan <- designObj[["nPlan"]]
  scenario <- designObj[["designScenario"]]

  if (!is.null(K))
    displayList[["number of groups: K"]] <- formatOne(K)

  if (!is.null(designObj[["p"]]))
    displayList[["number of covariates: p"]] <- formatOne(designObj[["p"]])

  if (!is.null(nPlan)) {
    nPlanTotal <- designObj[["nPlanTotal"]]

    if (is.null(nPlanTotal))
      nPlanTotal <- sum(nPlan)

    twoSe <- designObj[["nPlanTwoSe"]]
    displayList[[seName("nPlan total", twoSe)]] <- withTwoSe(nPlanTotal, twoSe)
    displayList[["nPlan per group"]] <- formatSaviGroupVector(nPlan, digits)
  }

  if (!is.null(designObj[["nMean"]])) {
    twoSe <- designObj[["nMeanTwoSe"]]
    displayList[[seName("nMean total", twoSe)]] <- withTwoSe(designObj[["nMean"]], twoSe)
  }

  # Note: The minimal effect size on all scales, with first the one that
  # was given. In scenario 3.b they are implied by g.
  deltaMin <- designObj[["deltaMin"]]
  esType <- designObj[["esType"]]
  minimalName <- if (identical(scenario, "3b")) "implied" else "minimal"
  etaName <- paste0(if (!is.null(designObj[["p"]])) "partial ", "eta squared")
  effectLines <- list()

  if (length(deltaMin)==1L && (is.null(esType) || esType=="deltaMin")) {
    ruleText <- if (isTRUE(K > 2L))
      switch(designObj[["deltaMinRule"]],
             "oneGroup"=" (one group differs from the others)",
             " (any two groups, worst case)") else ""

    effectLines[[paste(minimalName, "standardised mean difference")]] <-
      paste0(formatOne(deltaMin), ruleText)
  } else if (length(deltaMin) > 1L) {
    effectLines[[paste(minimalName, "standardised differences of group 1 with the others")]] <-
      formatSaviGroupVector(deltaMin, digits)
  }

  if (!is.null(designObj[["cohensF"]])) {
    scaleLines <- list()
    scaleLines[[paste(minimalName, "Cohen's f")]] <- formatOne(designObj[["cohensF"]])
    scaleLines[[paste(minimalName, etaName)]] <- formatOne(designObj[["etaSq"]])

    if (identical(esType, "etaSq"))
      scaleLines <- rev(scaleLines)

    effectLines <- if (identical(esType, "deltaMin")) c(effectLines, scaleLines)
    else c(scaleLines, effectLines)
  }

  displayList <- c(displayList, effectLines)

  esMin <- designObj[["esMin"]]

  if (!is.null(esMin))
    displayList[[paste(minimalName, names(esMin))]] <- formatOne(unname(esMin))

  displayList[["alternative"]] <- designObj[["alternative"]]

  if (!is.null(designObj[["power"]])) {
    twoSe <- designObj[["powerTwoSe"]]

    if (identical(scenario, "2"))
      displayList[[seName("power", twoSe)]] <- withTwoSe(designObj[["power"]], twoSe)
    else
      displayList[["power: 1 - beta"]] <- formatOne(designObj[["power"]])
  }

  displayList[["e-variable type"]] <- designObj[["eType"]]
  displayList[[paste("parameter:", names(designObj[["parameter"]]))]] <-
    formatOne(unname(designObj[["parameter"]]))
  displayList[["alpha"]] <- formatOne(designObj[["alpha"]])
  displayList[["Reject H_0: e-value >= 1/alpha"]] <- formatOne(1/designObj[["alpha"]])

  if (!is.null(designObj[["logImpliedTarget"]])) {
    twoSe <- designObj[["logImpliedTargetTwoSe"]]
    displayList[[seName("log(implied target)", twoSe)]] <-
      withTwoSe(designObj[["logImpliedTarget"]], twoSe)
  }

  cat(paste(format(names(displayList), width = 20L, justify = "right"),
            unlist(displayList), sep = " = "), sep = "\n")

  someTime <- designObj[["timeStamp"]]

  if (!is.null(someTime)) {
    cat("\n")
    cat(paste("Timestamp:", format(someTime, usetz = TRUE)))
  }

  note <- designObj[["note"]]

  if (isTRUE(scenario %in% c("1a", "2", "3"))) {
    allocation <- designObj[["allocation"]]
    note <- c(note, paste0(
      "The sample sizes are totals over the groups: participants arrive one ",
      "by one and are assigned at random (allocation \"",
      allocation[["type"]], "\"), and the e-value is computed after each ",
      "of them. Based on ", designObj[["nSim"]], " simulated studies."))
  }

  if (!is.null(note)) {
    cat("\n")

    if (length(note)==1L) {
      cat("\n", "Note: ", note, "\n", sep = "")
    } else {
      for (i in seq_along(note))
        cat("\n", "Note ", i, ": ", note[i], "\n", sep = "")
    }
  }

  invisible(x)
}
