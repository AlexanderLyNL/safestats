# Summary-statistics meta-analysis with e-values ("scenario 1")
#
# In scenario 1 every study has finished and reports a summary. Each study
# yields one e-value, and because the studies are independent the meta
# e-value is the product of the study e-values. The order of the studies
# plays no role.
#
# Needed from the rest of the package:
#   zTest.R:   saviZTestStat(), saviRelevanceZStat()
#   tTest.R:   saviTTestStatNEffNu(), saviRelevanceTStatNEffNu()   (MD, MN)
#   helpers.R: setSafeStatsPlotOptionsAndReturnOldOnes()           (plot)
# and the package BiasedUrn for measure "OR".

#' Savi Meta-Analysis Based on Summary Statistics
#'
#' Computes an e-value and, if the design asks for it, an e-relevance value
#' for each study from its summary statistics, and multiplies these into a
#' meta e-value and a meta e-relevance value. The interface follows
#' \code{rma} and \code{escalc} from the metafor package: the argument
#' \code{measure} says what kind of summaries are given, and the summaries
#' are looked up in \code{data} first and in the calling environment second.
#'
#' @section Measures:
#' \describe{
#'   \item{"GEN"}{Generic estimates \code{yi} with known sampling variances
#'   \code{vi} (or standard errors \code{sei}), analysed with a z-test.
#'   Sample sizes \code{n1i} and \code{n2i} (two-sample design) or \code{ni}
#'   (one-sample or paired design) are optional, see below.}
#'   \item{"ZCOR"}{Correlations \code{ri} based on \code{ni} pairs, analysed
#'   with a z-test on Fisher's z-transform, \code{atanh(ri)}, which has
#'   variance \code{1/(ni-3)}.}
#'   \item{"PR"}{Counts \code{xi} out of \code{ni}, analysed with a z-test of
#'   the proportion against \code{p0}, with variance \code{p0*(1-p0)/ni}.}
#'   \item{"MD"}{Difference of two means, from \code{m1i}, \code{m2i},
#'   \code{sd1i}, \code{sd2i}, \code{n1i} and \code{n2i}, analysed with a
#'   two-sample t-test. Welch's version is used if the designObj has
#'   \code{varEqual=FALSE}.}
#'   \item{"MN"}{A single mean, from \code{mi}, \code{sdi} and \code{ni},
#'   analysed with a one-sample t-test. For a paired design these are the
#'   mean and standard deviation of the differences, and the number of
#'   pairs.}
#'   \item{"OR"}{Two-by-two tables with \code{ai} events and \code{bi}
#'   non-events in group 1, and \code{ci} events and \code{di} non-events in
#'   group 2, analysed with the conditional (Fisher) test of the odds ratio.
#'   The designObj can be made with \code{\link{designSaviMaOddsRatio}}.}
#' }
#' If \code{measure} is not given it is derived from the summaries provided.
#'
#' @section Effective sample size for "GEN":
#' The z-statistic of study i is \code{(yi-h0)/sqrt(vi)}. Unlike a p-value,
#' the e-value also depends on the effective sample size nEff, because the
#' parameter of the test (e.g., g) is on the scale of a standardised effect
#' of a single observation. nEff is \code{n1i*n2i/(n1i+n2i)} for a two-sample
#' design, and \code{ni} for a one-sample or paired design. Without sample
#' sizes nEff is \code{sigma^2/vi}, where sigma is the standard deviation of
#' the designObj. This is the sample size at which a study with standard
#' deviation sigma has sampling variance \code{vi}; for instance,
#' \code{vi=0.04} and \code{sigma=1} give nEff = 25.
#'
#' Each study e-value is valid whatever nEff is used, because the
#' z-statistic is standard normal under the null. nEff only determines how
#' much evidence a given z-statistic yields.
#'
#' Parameters on the scale of \code{yi}, that is, the relevance size and
#' the parameter phiS of eType "grow", are standardised per study with the
#' implied standard deviation \code{sqrt(vi*nEff)} rather than with the
#' sigma of the designObj. This makes them enter as \code{size/sqrt(vi)},
#' whatever the sample sizes. For the e-relevance value this is necessary:
#' it is only valid if the relevance size is expressed in the actual
#' standard error of the study.
#'
#' @param yi vector of effect estimates, or the name of such a column in
#' \code{data}.
#' @param vi vector of sampling variances of \code{yi}.
#' @param n1i,n2i vectors of sample sizes of the first and second group.
#' @param ni vector of sample sizes of one-sample or paired studies (the
#' number of pairs).
#' @param sei vector of standard errors. Used if \code{vi} is not given.
#' @param ri vector of sample correlations.
#' @param m1i,m2i vectors of means of the first and second group.
#' @param sd1i,sd2i vectors of standard deviations of the first and second
#' group.
#' @param mi,sdi vectors of means and standard deviations of one-sample
#' studies.
#' @param ai,bi,ci,di vectors with the cells of the two-by-two tables.
#' @param xi vector of counts of events out of \code{ni}.
#' @param data optional data frame that contains the variables above.
#' @param slab optional vector of study labels.
#' @param subset optional logical or numeric vector that selects studies.
#' @param measure character, one of "GEN", "ZCOR", "PR", "MD", "MN", "OR".
#' @param designObj a design object: made with \code{\link{designSaviZ}} for
#' "GEN", "ZCOR" and "PR", with \code{\link{designSaviT}} for "MD" and "MN",
#' and with \code{\link{designSaviMaOddsRatio}} for "OR".
#' @param alphaMeta numeric in (0, 1). The meta e-value is compared to
#' 1/alphaMeta.
#' @param alphaRelevanceMeta numeric in (0, 1). The meta e-relevance value is
#' compared to alphaRelevanceMeta.
#' @param p0 numeric in (0, 1), the proportion under the null for "PR".
#' @param nuMin numeric, studies with at most this many degrees of freedom
#' get t-statistic zero for "MD" and "MN", as in \code{\link{saviIpdMa}}.
#'
#' @return An object of class "saviMa", a list with
#' \describe{
#'   \item{logMetaE, logMetaERelevance}{log of the meta e-value and the meta
#'   e-relevance value.}
#'   \item{metaDecision}{1 if the meta e-value is at least 1/alphaMeta, -1 if
#'   it is not and the meta e-relevance value is at most alphaRelevanceMeta,
#'   0 otherwise.}
#'   \item{studies}{data frame with one row per study: the estimate yi, its
#'   variance vi, the test statistic, n1, n2, nEff, nSamples, pValue,
#'   eValue, eRelevance and decision; for the z-tests also impliedSigma
#'   (\code{sqrt(vi*nEff)}) and for the t-tests nu.}
#'   \item{settings}{list with the thresholds and the design parameters.}
#' }
#'
#' @export
#'
#' @examples
#' set.seed(1)
#'
#' data <- data.frame(
#'   study = c("Study 1", "Study 2", "Study 3", "Study 4", "Study 5"),
#'   yi = c(0.20, 0.50, -0.10, 0.30, 0.40),
#'   vi = c(0.04, 0.06, 0.05, 0.03, 0.04),
#'   n1i = sample(1:1000, 5),
#'   n2i = sample(1:1000, 5)
#' )
#'
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
#'                          relevanceTest=TRUE)
#'
#' res <- saviMa(yi, vi, n1i=n1i, n2i=n2i, data=data, slab=study,
#'               designObj=designObj)
#' res
#' plot(res)
#'
#' # Without sample sizes nEff = sigma^2/vi
#' saviMa(yi, vi, data=data, designObj=designObj)
#'
#' # Correlations
#' designObjCor <- designSaviZ(meanDiffMin=0.2, testType="oneSample")
#' saviMa(measure="ZCOR", ri=c(0.31, 0.12, 0.25), ni=c(40, 85, 60),
#'        designObj=designObjCor)
#'
#' # Proportions against 1/2
#' saviMa(measure="PR", xi=c(31, 48, 40), ni=c(50, 90, 61),
#'        designObj=designObjCor)
#'
#' # Mean differences with a t-test
#' designObjT <- designSaviT(deltaMin=0.5, testType="twoSample")
#' saviMa(measure="MD", m1i=c(5.1, 4.8, 5.6), m2i=c(4.6, 4.7, 4.9),
#'        sd1i=c(1.1, 0.9, 1.2), sd2i=c(1.0, 1.0, 1.1),
#'        n1i=c(20, 35, 28), n2i=c(22, 30, 28), designObj=designObjT)
#'
#' # Two-by-two tables
#' if (requireNamespace("BiasedUrn", quietly=TRUE)) {
#'   designObjOr <- designSaviMaOddsRatio(logOddsRatioMin=log(2))
#'   saviMa(measure="OR", ai=c(12, 20, 9), bi=c(8, 15, 11), ci=c(7, 12, 6),
#'          di=c(13, 22, 14), designObj=designObjOr)
#' }
saviMa <- function(yi, vi, n1i=NULL, n2i=NULL, ni=NULL, sei=NULL, ri=NULL,
                   m1i=NULL, m2i=NULL, sd1i=NULL, sd2i=NULL, mi=NULL, sdi=NULL,
                   ai=NULL, bi=NULL, ci=NULL, di=NULL, xi=NULL,
                   data=NULL, slab=NULL, subset=NULL,
                   measure=c("GEN", "ZCOR", "PR", "MD", "MN", "OR"),
                   designObj, alphaMeta=0.05, alphaRelevanceMeta=alphaMeta,
                   p0=0.5, nuMin=3) {

  if (missing(designObj) || is.null(designObj))
    stop("Please provide a designObj.")

  stopifnot(alphaMeta > 0, alphaMeta < 1,
            alphaRelevanceMeta > 0, alphaRelevanceMeta < 1)

  ## Data: evaluated in data first, as in rma ----
  #
  mf <- match.call()
  getVar <- function(name) eval(mf[[name]], data, parent.frame(2))

  varNames <- c("yi", "vi", "sei", "ri", "n1i", "n2i", "ni", "m1i", "m2i",
                "sd1i", "sd2i", "mi", "sdi", "ai", "bi", "ci", "di", "xi")
  vars <- lapply(stats::setNames(varNames, varNames), getVar)
  vars <- vars[!vapply(vars, is.null, logical(1))]

  labels <- getVar("slab")
  subsetVector <- getVar("subset")

  if (missing(measure)) {
    measure <- if (!is.null(vars[["ai"]])) "OR" else
      if (!is.null(vars[["m1i"]])) "MD" else
        if (!is.null(vars[["mi"]])) "MN" else
          if (!is.null(vars[["ri"]])) "ZCOR" else
            if (!is.null(vars[["xi"]])) "PR" else "GEN"
  } else {
    measure <- match.arg(measure)
  }

  if (is.null(vars[["vi"]]) && !is.null(vars[["sei"]]))
    vars[["vi"]] <- vars[["sei"]]^2

  neededVars <- switch(measure,
                       "GEN"=c("yi", "vi"), "ZCOR"=c("ri", "ni"),
                       "PR"=c("xi", "ni"),
                       "MD"=c("m1i", "m2i", "sd1i", "sd2i", "n1i", "n2i"),
                       "MN"=c("mi", "sdi", "ni"),
                       "OR"=c("ai", "bi", "ci", "di"))
  missingVars <- setdiff(neededVars, names(vars))

  if (length(missingVars) > 0)
    stop('measure="', measure, '" needs ', paste(missingVars, collapse=", "), ".")

  k <- length(vars[[neededVars[1]]])

  if (any(lengths(vars) != k))
    stop("The summary statistics are not all of the same length.")

  if (is.null(labels)) {
    labels <- paste("Study", seq_len(k))
  } else if (length(labels) != k) {
    stop("slab is not of the same length as the summary statistics.")
  }

  labels <- make.unique(as.character(labels))

  ## designObj ----
  #
  analysisType <- switch(measure, "MD"="t", "MN"="t", "OR"="2x2", "z")
  testType <- designObj[["testType"]]

  if (analysisType=="2x2") {
    testType <- "2x2"
  } else {
    neededTestName <- if (analysisType=="t") "T-Test" else "Z-Test"

    if (!identical(designObj[["testName"]], neededTestName))
      warning('measure="', measure, '" is analysed with a ', neededTestName,
              ", but the designObj is not made for one.")

    neededTestType <- switch(measure,
                             "GEN"=c("oneSample", "paired", "twoSample"),
                             "MN"=c("oneSample", "paired"),
                             "MD"="twoSample", "oneSample")

    if (is.null(testType) || !(testType %in% neededTestType))
      stop('measure="', measure, '" needs a designObj with testType ',
           paste0('"', neededTestType, '"', collapse=" or "), ".")
  }

  parameter <- designObj[["parameter"]]
  eType <- designObj[["eType"]]
  alternative <- designObj[["alternative"]]

  if (is.null(alternative))
    alternative <- "twoSided"

  alpha <- designObj[["alpha"]]

  if (is.null(alpha))
    alpha <- 0.05

  sigma <- designObj[["sigma"]]

  if (is.null(sigma) || measure != "GEN")
    sigma <- 1

  h0 <- designObj[["h0"]]

  if (is.null(h0) || analysisType=="2x2")
    h0 <- 0

  relevanceParameter <- designObj[["relevanceTestSim"]][["parameter"]]
  alphaRelevance <- designObj[["relevanceTestSim"]][["alpha"]]
  relevanceTest <- !is.null(relevanceParameter) &&
    (isTRUE(designObj[["relevanceTest"]]) || analysisType=="2x2")

  if (relevanceTest && is.null(alphaRelevance))
    alphaRelevance <- alpha

  ## Study summaries ----
  #
  getNumeric <- function(name) if (is.null(vars[[name]])) rep(NA_real_, k) else
    as.numeric(vars[[name]])

  n1 <- getNumeric("n1i")
  n2 <- getNumeric("n2i")
  n <- getNumeric("ni")
  nu <- rep(NA_real_, k)
  nEffSource <- "sampleSizes"

  if (measure=="GEN") {
    y <- getNumeric("yi")
    v <- getNumeric("vi")

    if (testType=="twoSample" && !anyNA(c(n1, n2)[is.finite(y)])) {
      nEff <- 1/(1/n1+1/n2)
      nSamples <- n1+n2
    } else if (testType != "twoSample" && (!all(is.na(n)) || !all(is.na(n1)))) {
      if (all(is.na(n)))
        n <- n1

      nEff <- nSamples <- n1 <- n
      n2 <- rep(NA_real_, k)
    } else {
      if (!all(is.na(c(n1, n2, n))))
        warning("A two-sample design needs both n1i and n2i. ",
                "The sample sizes given are ignored.")

      nEffSource <- "variances"
      nEff <- sigma^2/v
      n1 <- n2 <- nSamples <- rep(NA_real_, k)
      message("No sample sizes given: nEff = sigma^2/vi with sigma = ", sigma,
              " from the designObj.")
    }
  } else if (measure=="ZCOR") {
    y <- atanh(getNumeric("ri"))
    nEff <- n-3
    v <- 1/nEff
    nSamples <- n1 <- n
  } else if (measure=="PR") {
    stopifnot(p0 > 0, p0 < 1)
    y <- getNumeric("xi")/n
    v <- p0*(1-p0)/n
    h0 <- p0
    nEff <- nSamples <- n1 <- n
  } else if (measure=="MN") {
    y <- getNumeric("mi")
    nEff <- nSamples <- n1 <- n
    nu <- n-1
    v <- getNumeric("sdi")^2/n
  } else if (measure=="MD") {
    y <- getNumeric("m1i")-getNumeric("m2i")
    var1 <- getNumeric("sd1i")^2
    var2 <- getNumeric("sd2i")^2
    nEff <- 1/(1/n1+1/n2)
    nSamples <- n1+n2

    if (is.null(designObj[["varEqual"]]) || isTRUE(designObj[["varEqual"]])) {
      nu <- n1+n2-2
      v <- ((n1-1)*var1+(n2-1)*var2)/nu/nEff
    } else {
      # Welch
      v <- var1/n1+var2/n2
      nu <- v^2/((var1/n1)^2/(n1-1)+(var2/n2)^2/(n2-1))
    }
  } else if (measure=="OR") {
    a <- getNumeric("ai")
    b <- getNumeric("bi")
    cc <- getNumeric("ci")
    d <- getNumeric("di")

    n1 <- a+b
    n2 <- cc+d
    nSamples <- n1+n2
    nEff <- rep(NA_real_, k)

    # Display only: log odds ratio and its variance, with 1/2 added to all
    # cells of tables with a zero, as in metafor
    addHalf <- ifelse(a==0 | b==0 | cc==0 | d==0, 0.5, 0)
    y <- log((a+addHalf)*(d+addHalf)/((b+addHalf)*(cc+addHalf)))
    v <- 1/(a+addHalf)+1/(b+addHalf)+1/(cc+addHalf)+1/(d+addHalf)
  }

  studies <- data.frame("yi"=y, "vi"=v, "n1"=n1, "n2"=n2, "nEff"=nEff,
                        "nSamples"=nSamples, row.names=labels)

  if (analysisType=="t")
    studies[["nu"]] <- nu

  if (analysisType=="2x2") {
    studies[["ai"]] <- a
    studies[["ci"]] <- cc
  }

  if (!is.null(subsetVector))
    studies <- studies[subsetVector, , drop=FALSE]

  ## Filter: studies that can't be used ----
  #
  if (analysisType=="2x2") {
    goodIndices <- is.finite(studies[["ai"]]) & is.finite(studies[["ci"]]) &
      is.finite(studies[["n1"]]) & is.finite(studies[["n2"]]) &
      studies[["n1"]] > 0 & studies[["n2"]] > 0
  } else {
    goodIndices <- is.finite(studies[["yi"]]) & is.finite(studies[["vi"]]) &
      is.finite(studies[["nEff"]]) & studies[["nEff"]] > 0 &
      (studies[["vi"]] > 0 | analysisType=="t")
  }

  if (!all(goodIndices))
    warning(sum(!goodIndices), " studies with missing or unusable ",
            "summary statistics omitted.")

  studies <- studies[goodIndices, , drop=FALSE]
  k <- nrow(studies)

  if (k==0)
    stop("No studies left to analyse.")

  ## Study e-values ----
  #
  eValues <- eRelevance <- statistic <- pValues <- rep(NA_real_, k)

  pFromStat <- function(stat, pFunc) switch(
    alternative,
    "twoSided"=2*pFunc(-abs(stat)),
    "greater"=1-pFunc(stat),
    "less"=pFunc(stat))

  for (i in seq_len(k)) {
    someY <- studies[["yi"]][i]
    someV <- studies[["vi"]][i]
    someNEff <- studies[["nEff"]][i]

    if (analysisType=="z") {
      zStat <- (someY-h0)/sqrt(someV)
      impliedSigma <- sqrt(someV*someNEff)

      # Note: Given nEff as n1 the z-test functions use it as is, also for a
      # two-sample design. sigma is only used by eType "grow" and by the
      # relevance test, for which sqrt(nEff)/impliedSigma = 1/sqrt(vi).
      eValues[i] <- saviZTestStat(
        "z"=zStat, "n1"=someNEff, "parameter"=parameter,
        "alternative"=alternative, "sigma"=impliedSigma,
        "eType"=eType)[["eValue"]]

      if (relevanceTest)
        eRelevance[i] <- saviRelevanceZStat(
          "z"=zStat, "n1"=someNEff, "parameter"=relevanceParameter,
          "alternative"=alternative, "sigma"=impliedSigma)[["eValue"]]

      statistic[i] <- zStat
      pValues[i] <- pFromStat(zStat, stats::pnorm)
    } else if (analysisType=="t") {
      someNu <- studies[["nu"]][i]

      tStat <- if (!is.finite(someNu) || someNu <= nuMin || someV <= 0) 0 else
        (someY-h0)/sqrt(someV)

      if (!is.finite(someNu))
        someNu <- 0

      eValues[i] <- suppressWarnings(saviTTestStatNEffNu(
        "t"=tStat, "nEff"=someNEff, "nu"=someNu, "parameter"=parameter,
        "alternative"=alternative, "paired"=FALSE, "tDensity"=FALSE,
        "nuMin"=nuMin, "eType"=eType)[["eValue"]])

      if (relevanceTest)
        eRelevance[i] <- suppressWarnings(saviRelevanceTStatNEffNu(
          "t"=tStat, "nEff"=someNEff, "nu"=someNu,
          "parameter"=relevanceParameter, "alternative"=alternative,
          "paired"=FALSE, "nuMin"=nuMin)[["eValue"]])

      statistic[i] <- tStat
      pValues[i] <- if (someNu > 0)
        pFromStat(tStat, function(q) stats::pt(q, df=someNu)) else 1
    } else if (analysisType=="2x2") {
      ya <- studies[["ai"]][i]
      na <- studies[["n1"]][i]
      nb <- studies[["n2"]][i]
      nEvents <- ya+studies[["ci"]][i]

      eValues[i] <- saviTwoPropConditionalStat(
        "ya"=ya, "na"=na, "nb"=nb, "n1"=nEvents,
        "logOddsRatio"=designObj[["esMin"]], "alternative"=alternative,
        "eType"=if (is.null(eType)) "eGauss" else eType)[["eValue"]]

      if (relevanceTest)
        eRelevance[i] <- saviRelevanceTwoPropConditionalStat(
          "ya"=ya, "na"=na, "nb"=nb, "n1"=nEvents,
          "logOddsRatio"=relevanceParameter,
          "alternative"=alternative)[["eValue"]]

      statistic[i] <- someY/sqrt(someV)
      pValues[i] <- stats::fisher.test(
        matrix(c(ya, na-ya, nEvents-ya, nb-(nEvents-ya)), nrow=2),
        "alternative"=switch(alternative, "twoSided"="two.sided", alternative)
      )[["p.value"]]
    }
  }

  if (analysisType=="t") {
    studies[["ti"]] <- statistic
  } else {
    studies[["zi"]] <- statistic
  }

  if (analysisType=="z")
    studies[["impliedSigma"]] <- sqrt(studies[["vi"]]*studies[["nEff"]])

  studies[["pValue"]] <- pValues
  studies[["eValue"]] <- unname(eValues)
  studies[["eRelevance"]] <- unname(eRelevance)

  decision <- integer(k)
  decision[eValues >= 1/alpha] <- 1L

  if (relevanceTest)
    decision[eRelevance <= alphaRelevance & decision==0L] <- -1L

  studies[["decision"]] <- decision

  ## Meta-analysis: product of the study e-values ----
  #
  logMetaE <- sum(log(eValues))
  logMetaERelevance <- if (relevanceTest) sum(log(eRelevance)) else NA_real_

  metaDecision <- if (logMetaE >= log(1/alphaMeta)) 1L else
    if (relevanceTest && logMetaERelevance <= log(alphaRelevanceMeta)) -1L else 0L

  result <- list(
    "logMetaE"=logMetaE, "logMetaERelevance"=logMetaERelevance,
    "metaDecision"=metaDecision, "studies"=studies,
    "settings"=list(
      "measure"=measure, "analysisType"=analysisType, "testType"=testType,
      "alpha"=alpha, "alphaRelevance"=alphaRelevance,
      "alphaMeta"=alphaMeta, "alphaRelevanceMeta"=alphaRelevanceMeta,
      "relevanceTest"=relevanceTest, "eType"=eType,
      "parameter"=if (analysisType=="2x2") designObj[["esMin"]] else parameter,
      "relevanceParameter"=relevanceParameter, "alternative"=alternative,
      "h0"=unname(h0), "sigma"=sigma, "esMin"=designObj[["esMin"]],
      "varEqual"=designObj[["varEqual"]],
      "nEffSource"=nEffSource, "pilot"=isTRUE(designObj[["pilot"]])))

  class(result) <- "saviMa"
  return(result)
}

#' Design for a Savi Meta-Analysis of Two-by-Two Tables
#'
#' Makes the design object for \code{\link{saviMa}} with \code{measure="OR"},
#' in which each table is analysed with the conditional test of the odds
#' ratio.
#'
#' @param logOddsRatioMin numeric, the minimal clinically relevant log odds
#' ratio. For eType "eGauss" it is the standard deviation of the normal
#' prior on the log odds ratio, for "grow" the prior puts its mass on plus
#' and minus this value.
#' @param alternative "twoSided", "greater" or "less".
#' @param alpha numeric in (0, 1), a study e-value is compared to 1/alpha.
#' @param eType "eGauss" or "grow".
#' @param relevanceTest logical, if \code{TRUE} e-relevance values are
#' computed.
#' @param relevanceSize the log odds ratio of the relevance hypothesis.
#' @param alphaRelevance numeric in (0, 1), a study e-relevance value is
#' compared to alphaRelevance.
#'
#' @return A list of class "saviDesign".
#' @export
#'
#' @examples
#' designSaviMaOddsRatio(logOddsRatioMin=log(2), relevanceTest=TRUE)
designSaviMaOddsRatio <- function(
    logOddsRatioMin, alternative=c("twoSided", "greater", "less"),
    alpha=0.05, eType=c("eGauss", "grow"), relevanceTest=FALSE,
    relevanceSize=logOddsRatioMin, alphaRelevance=alpha) {

  alternative <- match.arg(alternative)
  eType <- match.arg(eType)
  stopifnot(alpha > 0, alpha < 1, is.finite(logOddsRatioMin), logOddsRatioMin != 0)

  result <- list(
    "testName"="2x2", "testType"="2x2", "esMin"=c("log odds ratio"=abs(logOddsRatioMin)),
    "alternative"=alternative, "alpha"=alpha, "eType"=eType,
    "relevanceTest"=relevanceTest,
    "relevanceTestSim"=if (relevanceTest)
      list("parameter"=abs(relevanceSize), "alpha"=alphaRelevance))

  class(result) <- "saviDesign"
  return(result)
}

#' Savi Conditional Test of the Odds Ratio in a Two-by-Two Table
#'
#' Given the total number of events, the number of events in group a has a
#' hypergeometric distribution under the null of equal odds, and Fisher's
#' noncentral hypergeometric distribution otherwise. The e-value is the
#' likelihood ratio of a mixture over the log odds ratio against the null.
#'
#' @param ya integer, number of events in group a.
#' @param na,nb integers, the sizes of group a and group b.
#' @param n1 integer, total number of events in both groups.
#' @param logOddsRatio numeric. For eType "eGauss" the standard deviation of
#' the normal prior on the log odds ratio (truncated to one side for a
#' one-sided alternative), for "grow" the prior puts its mass on plus and
#' minus this value.
#' @param eType "eGauss" or "grow".
#' @param alternative "twoSided", "greater" or "less".
#'
#' @return A list with eValue and, for "eGauss", eValueApproxError.
#' @export
#'
#' @examples
#' if (requireNamespace("BiasedUrn", quietly=TRUE))
#'   saviTwoPropConditionalStat(ya=12, na=20, nb=20, n1=19,
#'                              logOddsRatio=log(2))
saviTwoPropConditionalStat <- function(ya, na, nb, n1, logOddsRatio,
                                       eType=c("eGauss", "grow"),
                                       alternative=c("twoSided", "greater", "less")) {
  if (!requireNamespace("BiasedUrn", quietly=TRUE))
    stop("The package BiasedUrn is needed for two-by-two tables.")

  alternative <- match.arg(alternative)
  eType <- match.arg(eType)
  logOddsRatio <- abs(unname(logOddsRatio))

  # Note: Without events, or with only events, the table is not informative
  if (n1==0 || n1==na+nb)
    return(list("eValue"=1, "eValueApproxError"=NULL))

  density <- function(logOdds) vapply(logOdds, function(z)
    BiasedUrn::dFNCHypergeo("x"=ya, "m1"=na, "m2"=nb, "n"=n1, "odds"=exp(z)),
    numeric(1))

  marginalNull <- density(0)

  if (eType=="grow") {
    eValue <- switch(alternative,
                     "twoSided"=(density(logOddsRatio)+density(-logOddsRatio))/2,
                     "greater"=density(logOddsRatio),
                     "less"=density(-logOddsRatio))/marginalNull

    return(list("eValue"=eValue, "eValueApproxError"=NULL))
  }

  # Note: The prior mass beyond 8 standard deviations is negligible, and
  # finite bounds keep the odds exp(z) finite
  bounds <- switch(alternative,
                   "twoSided"=c(-8, 8), "greater"=c(0, 8), "less"=c(-8, 0))*logOddsRatio
  priorFactor <- if (alternative=="twoSided") 1 else 2

  integrand <- function(z)
    density(z)*priorFactor*stats::dnorm(z, mean=0, sd=logOddsRatio)

  tempRes <- stats::integrate(integrand, "lower"=bounds[1], "upper"=bounds[2])

  list("eValue"=tempRes[["value"]]/marginalNull,
       "eValueApproxError"=tempRes[["abs.error"]]/marginalNull)
}

#' Savi e-Relevance Value for the Odds Ratio in a Two-by-Two Table
#'
#' The likelihood ratio of the log odds ratio at the relevance size against
#' the null of equal odds, conditional on the total number of events. Small
#' values are evidence against an effect of at least the relevance size.
#'
#' @inheritParams saviTwoPropConditionalStat
#' @param logOddsRatio numeric, the log odds ratio of the relevance
#' hypothesis.
#'
#' @return A list with eValue.
#' @export
#'
#' @examples
#' if (requireNamespace("BiasedUrn", quietly=TRUE))
#'   saviRelevanceTwoPropConditionalStat(ya=10, na=20, nb=20, n1=19,
#'                                       logOddsRatio=log(2))
saviRelevanceTwoPropConditionalStat <- function(
    ya, na, nb, n1, logOddsRatio,
    alternative=c("twoSided", "greater", "less")) {

  alternative <- match.arg(alternative)

  oneSide <- function(side) saviTwoPropConditionalStat(
    "ya"=ya, "na"=na, "nb"=nb, "n1"=n1, "logOddsRatio"=logOddsRatio,
    "alternative"=side, "eType"="grow")[["eValue"]]

  eValue <- switch(alternative,
                   "greater"=oneSide("greater"),
                   "less"=oneSide("less"),
                   "twoSided"=max(oneSide("greater"), oneSide("less")))

  list("eValue"=eValue)
}

#' Print Method for Savi Meta-Analyses Based on Summary Statistics
#'
#' Prints the meta e-value and meta e-relevance value first, in the spirit
#' of \code{print.saviTest}, followed by the hypotheses and the studies.
#'
#' @param x an object of class "saviMa".
#' @param digits number of significant digits.
#' @param prefix string used to indent the title.
#' @param maxStudies the table of studies is printed if there are at most
#' this many.
#' @param ... further arguments, ignored.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample")
#' res <- saviMa(yi=c(0.2, 0.5, 0.4), vi=c(0.04, 0.06, 0.04),
#'               designObj=designObj)
#' print(res)
print.saviMa <- function(x, digits = getOption("digits"), prefix = "\t",
                         maxStudies=20, ...) {
  settings <- x[["settings"]]
  studies <- x[["studies"]]

  someDigits <- max(1L, digits - 2L)
  formatNumber <- function(value) format(value, digits = someDigits)

  measure <- settings[["measure"]]
  analysisType <- settings[["analysisType"]]
  testType <- settings[["testType"]]
  relevanceTest <- isTRUE(settings[["relevanceTest"]])
  k <- nrow(studies)
  nTotal <- sum(studies[["nSamples"]])

  testTypeChar <- switch(testType, "oneSample"="One Sample",
                         "paired"="Paired Sample", "twoSample"="Two Sample",
                         "2x2"="Conditional")
  testName <- switch(measure, "ZCOR"="Correlation Test", "PR"="Proportion Z-Test",
                     "OR"="Odds Ratio Test", "MD"="T-Test", "MN"="T-Test", "Z-Test")

  cat("\n")
  cat(strwrap(paste("Savi", testTypeChar, testName, "Meta-Analysis"),
              prefix = prefix), sep = "\n")
  cat("\n")

  cat("data:  ", k, " studies", if (!is.na(nTotal)) paste0(", ", nTotal, " participants"),
      ', measure = "', measure, '"\n\n', sep="")

  ## Meta-analysis ----
  #
  parameter <- settings[["parameter"]]
  parameterName <- if (is.null(names(parameter))) "parameter" else names(parameter)

  cat("test: ", parameterName, " = ", formatNumber(unname(parameter)),
      ", type = ", settings[["eType"]],
      if (measure=="GEN") paste0(", sigma = ", formatNumber(settings[["sigma"]])),
      if (settings[["nEffSource"]]=="variances") ", nEff = sigma^2/vi",
      if (measure=="MD" && isFALSE(settings[["varEqual"]])) ", Welch",
      "\n", sep="")

  alphaMeta <- settings[["alphaMeta"]]
  metaE <- exp(x[["logMetaE"]])

  cat("meta e-value = ", formatNumber(metaE), " >= 1/alphaMeta = ",
      formatNumber(1/alphaMeta), " : ", metaE >= 1/alphaMeta, "\n", sep="")

  if (relevanceTest) {
    alphaRelevanceMeta <- settings[["alphaRelevanceMeta"]]
    metaERelevance <- exp(x[["logMetaERelevance"]])

    cat("meta e-relevance = ", formatNumber(metaERelevance),
        " <= alphaRelevanceMeta = ", formatNumber(alphaRelevanceMeta), " : ",
        metaERelevance <= alphaRelevanceMeta, "\n", sep="")
  }

  cat("\n")

  ## Hypotheses ----
  #
  effectName <- switch(
    measure,
    "ZCOR"="true Fisher z-transformed correlation is",
    "PR"="true proportion is",
    "OR"="true log odds ratio is",
    "MD"="true difference in means is",
    if (testType=="oneSample") "true mean is" else "true difference in means is")

  cat("alternative hypothesis: ", effectName, " ",
      switch(settings[["alternative"]], "twoSided"="not equal to",
             "greater"="greater than", "less"="less than"), " ",
      settings[["h0"]], "\n", sep="")

  if (relevanceTest)
    cat("relevance hypothesis: effect size at least ",
        formatNumber(abs(unname(settings[["relevanceParameter"]]))), "\n", sep="")

  cat("\n")

  ## Studies ----
  #
  cat("studies: e-value >= 1/alpha = ", formatNumber(1/settings[["alpha"]]),
      " at ", sum(studies[["eValue"]] >= 1/settings[["alpha"]]), " of ", k, sep="")

  if (relevanceTest)
    cat(", e-relevance <= alphaRelevance = ", formatNumber(settings[["alphaRelevance"]]),
        " at ", sum(studies[["eRelevance"]] <= settings[["alphaRelevance"]]),
        " of ", k, sep="")

  cat("\n")

  if (k <= maxStudies) {
    statName <- if (analysisType=="t") "ti" else "zi"
    wantColumns <- c("yi", "vi", statName,
                     if (analysisType=="t") "nu",
                     if (analysisType != "2x2") "nEff",
                     "eValue", if (relevanceTest) "eRelevance")

    print(format(studies[, wantColumns, drop=FALSE], digits=someDigits))
  }

  if (settings[["pilot"]])
    cat("\n *Note: based on a pilot design.\n")

  cat("\n")
  invisible(x)
}

#' Plot Method for Savi Meta-Analyses Based on Summary Statistics
#'
#' Plots the e-values of the studies and, to the right of them, the meta
#' e-value on the logarithmic scale, in the colours of \code{plot.saviTest}.
#' If a relevance test was run the e-relevance values are added.
#'
#' @param x an object of class "saviMa".
#' @param type "both" (default), "eValue" or "eRelevance".
#' @param main,xlab,ylab,ylim the usual plot arguments.
#' @param lwd,cex,pch line width, text size, and point symbol.
#' @param overColour,overColourBorder,underColour,underColourBorder colours
#' of the study and meta e-values, and of the study and meta e-relevance
#' values.
#' @param wantLegend logical, if \code{TRUE} a legend is drawn above the
#' plot.
#' @param ... further arguments passed to \code{plot}.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
#'                          relevanceTest=TRUE)
#' res <- saviMa(yi=c(0.2, 0.5, -0.1, 0.3, 0.4),
#'               vi=c(0.04, 0.06, 0.05, 0.03, 0.04), designObj=designObj)
#' plot(res)
plot.saviMa <- function(x, type=c("both", "eValue", "eRelevance"),
                        main="", xlab="", ylab="Evidence", ylim=NULL,
                        lwd=2, cex=1.3, pch=15,
                        overColour="#8FC6E3", overColourBorder="#1F78B4E6",
                        underColour="#E7A72199", underColourBorder="#BD8E17FF",
                        wantLegend=TRUE, ...) {
  type <- match.arg(type)

  settings <- x[["settings"]]
  studies <- x[["studies"]]
  relevanceTest <- isTRUE(settings[["relevanceTest"]])

  if (type=="eRelevance" && !relevanceTest) {
    warning("Can't plot. No relevance test was run.")
    return(invisible(NULL))
  }

  wantE <- type %in% c("both", "eValue")
  wantRelevance <- relevanceTest && type %in% c("both", "eRelevance")

  k <- nrow(studies)
  alphaMeta <- settings[["alphaMeta"]]
  alphaRelevanceMeta <- settings[["alphaRelevanceMeta"]]

  criticalValues <- c(if (wantRelevance) alphaRelevanceMeta, 1,
                      if (wantE) 1/alphaMeta)

  if (is.null(ylim)) {
    allValues <- c(log(criticalValues),
                   if (wantE) c(log(studies[["eValue"]]), x[["logMetaE"]]),
                   if (wantRelevance) c(log(studies[["eRelevance"]]),
                                        x[["logMetaERelevance"]]))
    allValues <- allValues[is.finite(allValues)]
    ylim <- range(allValues)
    ylim <- ylim + c(-1, 1)*0.06*diff(ylim)
  }

  # Note: Extra room at the bottom for the study labels
  oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes()
  on.exit(graphics::par(oldPar))

  labels <- c(rownames(studies), "Meta")
  maxLabelWidth <- max(graphics::strwidth(labels, units="inches", cex=cex))
  rotateLabels <- k > 6 || max(nchar(labels)) > 9

  if (rotateLabels)
    graphics::par(mai=c(maxLabelWidth+0.9, graphics::par("mai")[2:4]))

  xMeta <- k+1.5

  graphics::plot(NULL, xlim=c(0.5, xMeta+0.5), ylim=ylim, xlab="", ylab=ylab,
                 main="", yaxt="n", xaxt="n", cex.lab=cex, cex.axis=cex, ...)
  graphics::title(main=main, line=3, cex.main=cex)
  graphics::axis(1, at=c(seq_len(k), xMeta), labels=labels,
                 las=if (rotateLabels) 2 else 1, cex.axis=0.85*cex)
  graphics::axis(2, at=log(criticalValues),
                 labels=format(criticalValues, digits=3, drop0trailing=TRUE),
                 las=1, cex.axis=cex)

  if (nzchar(xlab))
    graphics::mtext(xlab, side=1, line=2.5, cex=cex, font=2)

  graphics::abline(h=0, col="grey60", lty=3)
  graphics::abline(v=k+0.75, col="grey80")

  # Note: Small horizontal shifts keep the two kinds of values apart
  shift <- if (wantE && wantRelevance) 0.12 else 0

  if (wantRelevance) {
    graphics::abline(h=log(alphaRelevanceMeta), col=underColourBorder, lty=2, lwd=lwd)
    graphics::points(seq_len(k)+shift, log(studies[["eRelevance"]]), pch=pch,
                     col=underColour, cex=cex)
    graphics::points(xMeta+shift, x[["logMetaERelevance"]], pch=pch,
                     col=underColourBorder, cex=1.6*cex)
  }

  if (wantE) {
    graphics::abline(h=log(1/alphaMeta), col=overColourBorder, lty=2, lwd=lwd)
    graphics::points(seq_len(k)-shift, log(studies[["eValue"]]), pch=pch,
                     col=overColour, cex=cex)
    graphics::points(xMeta-shift, x[["logMetaE"]], pch=pch,
                     col=overColourBorder, cex=1.6*cex)
  }

  if (wantLegend) {
    someFormat <- function(value) format(value, digits=4)

    legendText <- c(
      if (wantE) paste0("meta e-value: ", someFormat(exp(x[["logMetaE"]]))),
      if (wantE) "study e-value",
      if (wantRelevance) paste0("meta e-relevance: ",
                                someFormat(exp(x[["logMetaERelevance"]]))),
      if (wantRelevance) "study e-relevance")
    legendCol <- c(if (wantE) c(overColourBorder, overColour),
                   if (wantRelevance) c(underColourBorder, underColour))
    legendSize <- rep(c(1.6, 1), length(legendText)/2)

    graphics::legend("top", legend=legendText, col=legendCol, pch=pch,
                     pt.cex=legendSize*0.75*cex, bty="n", cex=0.75*cex,
                     ncol=length(legendText)/2, xpd=TRUE, inset=c(0, -0.16))
  }

  invisible(NULL)
}
