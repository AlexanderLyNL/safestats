# Labels -----

#' Helper function: Labels of a test for plots and tables
#'
#' The one place where the names of the horizontal axis, of the estimated
#' quantity and of the test statistic are defined. The labels are stored in
#' the 'saviTest' and 'saviDesign' objects (field \code{labels}), so that
#' plot functions, print functions and front ends such as JASP do not have to
#' derive them from the name of the test.
#'
#' @param testName character, the name of the test as stored in the object,
#' e.g., "T-Test", "Z-Test", "Anova", "Ancova", "Logrank", "Two Proportions".
#' @param isTotalScale logical, \code{TRUE} if a two-sample analysis is
#' indexed by the total number of observations n1 + n2 (order of arrival)
#' instead of by n1.
#' @param eType character, the type of e-variable. Only used for the two
#' proportions test, where it determines what is estimated.
#'
#' @return a list of character strings: \code{sampleSize} (short name of the
#' index of the analysis, the horizontal axis of the plot of a test),
#' \code{sampleSizeLong} (the horizontal axis of the plot of a design),
#' \code{estimate} (what the confidence sequence is for), \code{statistic}
#' (name of the test statistic) and \code{unit} (what is counted).
#' @export
#'
#' @examples
#' computeSaviLabels("T-Test", isTotalScale=TRUE)
#' computeSaviLabels("Logrank")
computeSaviLabels <- function(testName, isTotalScale=FALSE, eType=NULL) {
  if (is.null(testName) || length(testName) != 1 || is.na(testName))
    testName <- ""

  isTotalScale <- isTRUE(isTotalScale)

  result <- list("sampleSize"="n", "sampleSizeLong"="Sample size",
                 "estimate"="Estimate", "statistic"="Statistic",
                 "unit"="observations")

  if (testName %in% c("Z-Test", "T-Test")) {
    result[["sampleSize"]] <- if (isTotalScale) "n1 + n2" else "n1"
    result[["sampleSizeLong"]] <- if (isTotalScale)
      "Total sample size (n1 + n2)" else "Sample size"
    result[["estimate"]] <- "mu"
    result[["statistic"]] <- if (testName=="Z-Test") "z" else "t"
  } else if (testName=="Correlation") {
    result[["sampleSizeLong"]] <- "Number of pairs"
    result[["estimate"]] <- "rho"
    result[["statistic"]] <- "z"
    result[["unit"]] <- "pairs"
  } else if (testName %in% c("Anova", "Ancova")) {
    result[["estimate"]] <- "Group effects"
    result[["statistic"]] <- "F"
  } else if (testName %in% c("Logrank", "logrank")) {
    result[["sampleSize"]] <- "Number of events"
    result[["sampleSizeLong"]] <- "Number of events"

    # Note: Objects of earlier versions have the lower case name, and a
    # confidence sequence on the log scale
    result[["estimate"]] <- if (testName=="Logrank") "hazard ratio" else
      "log(hazard ratio)"
    result[["statistic"]] <- "z"
    result[["unit"]] <- "events"
  } else if (testName=="Two Proportions") {
    result[["sampleSize"]] <- "Number of blocks"
    result[["estimate"]] <- if (identical(eType, "eBeta")) "propDiff" else
      "logOdds"
    result[["unit"]] <- "blocks"
  }

  return(result)
}

#' Labels of a 'saviTest' or 'saviDesign' object
#'
#' Returns the labels stored in the object. For objects made with an earlier
#' version of the package, which do not store labels, the labels are derived
#' from the name of the test, so that such objects are plotted and printed as
#' before.
#'
#' @param x an object of class 'saviTest' or 'saviDesign'.
#'
#' @return a list of character strings, see \code{\link{computeSaviLabels}}.
#' @export
#'
#' @examples
#' res <- saviTTest(rnorm(20), rnorm(25), deltaMin=0.5)
#' getSaviLabels(res)$sampleSize
getSaviLabels <- function(x) {
  storedLabels <- x[["labels"]]

  isTotalScale <- if (inherits(x, "saviDesign"))
    !is.null(x[["allocation"]])
  else
    !is.null(x[["groupOrder"]]) && !is.null(x[["nVec"]])

  eType <- x[["eType"]]

  if (is.null(eType) && is.list(x[["designObj"]]))
    eType <- x[["designObj"]][["eType"]]

  result <- computeSaviLabels(x[["testName"]], "isTotalScale"=isTotalScale,
                              "eType"=eType)

  # Note: Stored labels win, which allows a user or a front end to relabel
  if (is.list(storedLabels))
    result <- utils::modifyList(result, storedLabels)

  return(result)
}

# Paths -----

#' The sequential analysis of a test as one data frame
#'
#' All sequential tests of the package (t, z, anova, ancova, logrank and two
#' proportions) record what happened at each analysis. This function returns
#' that record in one format, whatever the test, and also for objects made
#' with an earlier version of the package.
#'
#' @param x an object of class 'saviTest'.
#'
#' @return \code{NULL} if the test was not run sequentially. Otherwise a data
#' frame with one row per analysis, and the columns
#' \describe{
#'   \item{index}{the horizontal position of the analysis: the total number of
#'   observations so far (n1 + n2 for two-sample tests that follow the order
#'   of arrival), the number of events for the logrank test, and the number of
#'   blocks for the two proportions test.}
#'   \item{time}{the time of the analysis if known (logrank test), otherwise
#'   \code{NA}.}
#'   \item{n1, n2}{the number of observations in the first and the second
#'   group so far, \code{NA} if not applicable.}
#'   \item{group}{the group (1 or 2) of the observation that led to the
#'   analysis, \code{NA} if not known.}
#'   \item{logE}{the natural logarithm of the e-value.}
#'   \item{logERelevance}{the natural logarithm of the e-relevance value,
#'   \code{NA} without a relevance test.}
#'   \item{lower, upper}{the bounds of the confidence sequence, \code{NA} if
#'   not computed.}
#' }
#' @export
#'
#' @examples
#' set.seed(1)
#' res <- saviTTest(rnorm(20, mean=0.5), rnorm(25), deltaMin=0.5,
#'                  sequential=TRUE)
#' tail(saviPaths(res))
saviPaths <- function(x) {
  if (!inherits(x, "saviTest"))
    saviStop("saviPaths() needs an object of class 'saviTest'.",
             "class"="saviInputError")

  eValueVec <- x[["eValueVec"]]
  storedPaths <- x[["paths"]]

  if (is.null(eValueVec) && !is.data.frame(storedPaths))
    return(NULL)

  mIter <- if (is.data.frame(storedPaths)) nrow(storedPaths) else
    length(eValueVec)

  takeColumn <- function(name, fallback) {
    someColumn <- if (is.data.frame(storedPaths)) storedPaths[[name]]

    if (is.null(someColumn))
      someColumn <- fallback

    if (is.null(someColumn) || length(someColumn) != mIter)
      someColumn <- rep(NA, mIter)

    return(someColumn)
  }

  n1Vec <- x[["n1Vec"]]
  n2Vec <- x[["n2Vec"]]
  nVec <- x[["nVec"]]
  groupOrder <- x[["groupOrder"]]
  isTotalScale <- !is.null(groupOrder) && !is.null(nVec)

  # Note: Without order of arrival the analyses are indexed by the first
  # group (number of events, blocks or observations for the other tests)
  indexVec <- if (isTotalScale) nVec else if (!is.null(n1Vec)) n1Vec else
    seq_len(mIter)

  isCounted <- x[["testName"]] %in% c("Z-Test", "T-Test")

  confSeqMatrix <- x[["confSeqMatrix"]]
  hasConfSeq <- is.matrix(confSeqMatrix) && nrow(confSeqMatrix)==mIter &&
    ncol(confSeqMatrix) >= 2

  eRelevanceVec <- x[["eRelevanceVec"]]
  hasRelevance <- !is.null(eRelevanceVec) &&
    !isFALSE(x[["designObj"]][["relevanceTest"]])

  result <- data.frame(
    "index"=as.numeric(takeColumn("index", indexVec)),
    "time"=as.numeric(takeColumn("time", x[["timeVec"]])),
    "n1"=as.numeric(takeColumn("n1", if (isCounted) n1Vec)),
    "n2"=as.numeric(takeColumn("n2", if (isCounted) n2Vec)),
    "group"=as.integer(takeColumn(
      "group", if (isTotalScale) groupOrder else
        if (isCounted && is.null(n2Vec)) rep(1L, mIter))),
    "logE"=as.numeric(takeColumn("logE", log(eValueVec))),
    "logERelevance"=as.numeric(takeColumn(
      "logERelevance", if (hasRelevance) log(eRelevanceVec))),
    "lower"=as.numeric(takeColumn(
      "lower", if (hasConfSeq) confSeqMatrix[, 1])),
    "upper"=as.numeric(takeColumn(
      "upper", if (hasConfSeq) confSeqMatrix[, 2])))

  return(result)
}

#' Helper function: Adds what all 'saviTest' and 'saviDesign' objects share
#'
#' Called as the last step of the functions that make a 'saviTest' or a
#' 'saviDesign' object. Stores the labels, and for a sequential test the
#' record of the analyses in the common format of \code{\link{saviPaths}}.
#'
#' @param x an object of class 'saviTest' or 'saviDesign'.
#'
#' @return the object x with the fields \code{labels} and, for a sequential
#' test, \code{paths}.
completeSaviObj <- function(x) {
  x[["labels"]] <- getSaviLabels(x)

  if (inherits(x, "saviTest")) {
    paths <- saviPaths(x)

    if (!is.null(paths))
      x[["paths"]] <- paths
  }

  return(x)
}

# Conditions -----

#' Helper function: Signals an error of the package with a class
#'
#' All errors that the package raises on purpose have the class "saviError".
#' Errors about what the user provided (arguments or data) also have the
#' class "saviInputError", and errors of a computation, such as an integral
#' or a root that could not be found, the class "saviComputationError". Code
#' that calls the package, for instance a JASP module, can therefore decide
#' with \code{tryCatch} which message is meant for the user.
#'
#' @param ... pasted together to form the message, as in \code{\link{stop}}.
#' @param class character, the specific class(es) of the error, put in front
#' of "saviError".
#' @param call the call shown in the message, by default that of the function
#' that calls \code{saviStop}.
#'
#' @return does not return, signals an error.
#' @export
#'
#' @examples
#' res <- tryCatch(designSaviT(deltaMin=-1, alternative="greater"),
#'                 saviInputError=function(e) conditionMessage(e))
#' res
saviStop <- function(..., class="saviInputError", call=sys.call(-1)) {
  someCondition <- structure(
    class=unique(c(class, "saviError", "error", "condition")),
    list("message"=paste0(...), "call"=call))

  stop(someCondition)
}

#' Helper function: Checks conditions on the input
#'
#' Replacement of \code{stopifnot} for arguments: each named or unnamed
#' condition has to be \code{TRUE}, otherwise an error of class
#' "saviInputError" is signalled. The name of a condition is used as the
#' message.
#'
#' @param ... logical conditions, optionally named with the message to show.
#'
#' @return \code{invisible(TRUE)} if all conditions hold.
#'
#' @examples
#' \dontrun{
#' checkSaviInput("alpha has to be in (0, 1)"=alpha > 0 && alpha < 1)
#' }
checkSaviInput <- function(...) {
  expressions <- match.call(expand.dots=FALSE)[["..."]]
  messages <- names(expressions)

  # Note: As in stopifnot, a condition is only evaluated if the ones before
  # it hold
  for (i in seq_along(expressions)) {
    someCondition <- ...elt(i)

    if (!(is.logical(someCondition) && !anyNA(someCondition) &&
          all(someCondition))) {
      someMessage <- if (!is.null(messages) && nzchar(messages[i]))
        messages[i]
      else
        paste0(paste(deparse(expressions[[i]]), collapse=" "),
               " is not TRUE")

      saviStop(someMessage, "class"="saviInputError", "call"=sys.call(-1))
    }
  }

  return(invisible(TRUE))
}
