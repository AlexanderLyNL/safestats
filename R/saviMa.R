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

#' Helper functions: Check the input of saviMa
#'
#' The checks of \code{\link{saviMa}}, apart from its computations.
#' \code{checkSaviMaSettings} checks the design object and the levels,
#' \code{checkSaviMaData} checks the summary statistics once these are read
#' from the arguments or the data: that the measure has the statistics it
#' needs, that they are of the same length, and that the design object fits
#' the measure. \code{checkSaviMaInput} does both. Problems are signalled as
#' errors of class "saviInputError".
#'
#' @inheritParams saviMa
#' @param vars a named list with the summary statistics that are given, with
#' the names of the arguments of \code{\link{saviMa}}, e.g.,
#' \code{list(yi=..., vi=...)}.
#' @param labels the labels of the studies, or \code{NULL}.
#' @param measure character, the effect size measure: "GEN", "ZCOR", "PR",
#' "MD", "MN" or "OR".
#'
#' @return \code{checkSaviMaSettings} returns \code{invisible(TRUE)}. The
#' other two return a list with vars, labels (unique, one per study),
#' neededVars, k (the number of studies), analysisType and testType.
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.3)
#' checked <- checkSaviMaInput(list(yi=c(0.2, 0.4), vi=c(0.01, 0.02)),
#'                             measure="GEN", designObj=designObj)
#' checked$labels
checkSaviMaInput <- function(vars, labels=NULL, measure="GEN", designObj,
                             alphaMeta=0.05, alphaRelevanceMeta=alphaMeta) {
  checkSaviMaSettings(if (missing(designObj)) NULL else designObj,
                      "alphaMeta"=alphaMeta,
                      "alphaRelevanceMeta"=alphaRelevanceMeta)

  result <- checkSaviMaData("vars"=vars, "labels"=labels, "measure"=measure,
                            "designObj"=designObj)
  return(result)
}

#' @rdname checkSaviMaInput
#' @export
checkSaviMaSettings <- function(designObj=NULL, alphaMeta=0.05,
                                alphaRelevanceMeta=alphaMeta) {
  if (is.null(designObj))
    saviStop("Please provide a designObj.")

  checkSaviInput(alphaMeta > 0, alphaMeta < 1,
                 alphaRelevanceMeta > 0, alphaRelevanceMeta < 1)

  return(invisible(TRUE))
}

#' @rdname checkSaviMaInput
#' @export
checkSaviMaData <- function(vars, labels=NULL, measure="GEN", designObj) {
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
    saviStop('measure="', measure, '" needs ', paste(missingVars, collapse=", "), ".")

  k <- length(vars[[neededVars[1]]])

  if (any(lengths(vars) != k))
    saviStop("The summary statistics are not all of the same length.")

  if (is.null(labels)) {
    labels <- paste("Study", seq_len(k))
  } else if (length(labels) != k) {
    saviStop("slab is not of the same length as the summary statistics.")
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
      saviStop('measure="', measure, '" needs a designObj with testType ',
           paste0('"', neededTestType, '"', collapse=" or "), ".")
  }

  result <- list("vars"=vars, "labels"=labels, "neededVars"=neededVars,
                 "k"=k, "analysisType"=analysisType, "testType"=testType)
  return(result)
}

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
#'   \code{vi} (or standard errors \code{sei}), analysed with a z-test.}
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
#' The help page \code{\link{saviMaMeasures}} has a table of the measures
#' with their inputs, tests, design objects and effective sample sizes.
#'
#' @section Methods:
#' Both methods test the same null, no effect in any study, and both give
#' an e-value that is valid under that null, whether or not the effects of
#' the studies are alike. They differ in the alternative they are built
#' for, and with that in when they are powerful.
#'
#' The methods do not differ in whether something is multiplied. At a fixed
#' value of the effect the likelihood ratios of independent studies are
#' multiplied under both. The e-value of a study is its likelihood ratio
#' averaged over a prior on the effect, and the two methods differ in
#' where this average is taken:
#' \itemize{
#'   \item "product": first average within each study, then multiply. This
#'   is the product of the study e-values, and the same as one average
#'   over a prior that gives every study its own, independent, effect.
#'   \item "CE": first multiply the likelihood ratios of the studies at one
#'   and the same effect, then average once.
#' }
#' The name "product" thus refers to the product of the study e-values,
#' and not to the product of likelihood ratios at one fixed effect, which
#' is part of "CE".
#'
#' The smallest example is two studies with z-statistics z1 and z2 of equal
#' precision and a Gaussian prior with \code{g=1} per study. The product is
#' \code{exp((z1^2 + z2^2)/4)/2}, and the common-effect e-value is
#' \code{exp((z1 + z2)^2/6)/sqrt(3)}. For z1 = z2 = 2 these are 3.69 and
#' 8.31; for z1 = 2 and z2 = -2 they are 3.69 and 0.58. The product does
#' not see whether the studies agree in sign, the common-effect e-value
#' rewards agreement and loses its evidence under disagreement. The sum
#' \code{z1^2 + z2^2} is the squared pooled z-statistic plus Cochran's Q,
#' the statistic of heterogeneity: the product also counts Q as evidence.
#' \describe{
#'   \item{"product"}{The meta e-value is the product of the study
#'   e-values. Each study learns its own effect from scratch, so nothing is
#'   assumed about how the effects of the studies relate. It does well when
#'   the effects differ between studies, in size or even in sign, or when
#'   only some studies have an effect. The price is that each study pays
#'   for learning its effect, which costs evidence when the studies are
#'   small and in fact share one effect.}
#'   \item{"CE"}{The common-effect meta e-value, also known as fixed-effect
#'   or equal-effects. The alternative is that all studies share one effect,
#'   and the prior of the design is put on that common effect. For the
#'   z-test measures this is the e-value of the inverse-variance weighted
#'   estimate, as in a common-effect meta-analysis; for the other measures
#'   see \code{\link{saviMaMeasures}}. It is the same as multiplying the
#'   studies while each study starts from what the previous ones learned.
#'   It does well when the effects are alike, and can lose all evidence
#'   when they point in different directions and cancel in the pooled
#'   estimate.}
#' }
#' The e-values of the single studies are the same under both methods. The
#' method should be chosen before seeing the data.
#'
#' The table shows the difference in a simulation of 500 meta-analyses per
#' row, each of six two-sample studies with 50 participants per group and
#' known standard deviation one, analysed with
#' \code{designSaviZ(meanDiffMin=0.3, testType="twoSample")} and
#' \code{alphaMeta=0.05}. The last example below reproduces it.
#' \tabular{lrrrr}{
#'   \strong{True effects} \tab \strong{Median e, product} \tab \strong{Median e, CE} \tab \strong{P(e >= 20), product} \tab \strong{P(e >= 20), CE} \cr
#'   None \tab 0.03 \tab 0.08 \tab 0.002 \tab 0 \cr
#'   0.3 in all studies \tab 28 \tab 266 \tab 0.54 \tab 0.78 \cr
#'   0.45 and -0.45, alternating \tab 28,982 \tab 0.08 \tab 0.96 \tab 0 \cr
#'   0.9 in one study, 0 in five \tab 57 \tab 0.9 \tab 0.64 \tab 0.11 \cr
#'   Normal around 0 with standard deviation 0.5 \tab 27,189 \tab 0.7 \tab 0.86 \tab 0.27 \cr
#' }
#' The last two columns are the proportions of the 500 meta-analyses in
#' which the meta e-value is at least 20.
#'
#' Common-effect does better when the studies share an effect. The product
#' does better when the effects differ in sign, vary strongly, or are
#' present in only some of the studies.
#'
#' @section Confidence sequence:
#' For the measures "GEN", "ZCOR" and "PR", and for the t-test measures "MD"
#' and "MN", the result has an anytime-valid confidence interval for the
#' effect: the null values theta0 for which the meta e-value of "the effect
#' is theta0 in all studies" stays below \code{1/(1-ciValue)}. The intervals
#' after each study form a confidence sequence, shown by
#' \code{plot(x, wantConfSeqPlot=TRUE)}. It is available for every eType,
#' also for the default moment prior "mom".
#'
#' For the t-test measures \code{ciScale} sets the scale of the interval.
#' By default, "meanDifference", it is for the mean (for "MN") or the
#' difference in means (for "MD"), as in a classical t-test: the null value
#' mu0 is subtracted from the mean (difference) of each study, which gives a
#' t-statistic with a central t-distribution if mu0 is the true value,
#' whatever the standard deviation. The e-value of that t-statistic is
#' computed as the e-value against no effect is, and the interval consists
#' of the values mu0 for which the meta e-value of these stays below
#' \code{1/(1-ciValue)}. It assumes that the studies measure on the same
#' scale. If the values that are not rejected do not form an interval, the
#' smallest interval that contains them is given. With \code{method="CE"}
#' the common-effect e-value is computed anew for each mu0, which takes time with many studies.
#'
#' With \code{ciScale="standardised"} the interval is for the standardised
#' effect size delta, the mean (difference) divided by the standard
#' deviation, which can be compared to the deltaMin of the design and across
#' studies with different scales: the t-statistic of a study has a noncentral
#' t-distribution with noncentrality \code{delta*sqrt(nEff)}, whatever the
#' standard deviation of that study.
#' The e-value of "the effect size is delta0 in all studies" is the meta
#' e-value against no effect, divided by the likelihood ratio of the
#' t-statistics at delta0 against no effect. No normal approximation is
#' involved, and the standard deviations of the studies may differ.
#'
#' The confidence sequence is always two-sided and based on a two-sided
#' prior, so that it treats effects of either sign alike: for a one-sided
#' design it uses the prior of the design with its mass on both sides, with
#' the same parameter. The test of a one-sided design and its confidence
#' sequence therefore use different e-values, and the test can reject no
#' effect while the confidence sequence still contains zero.
#'
#' With \code{method="CE"} and a two-sided eType "eGauss" the interval is
#' \deqn{\hat\theta \pm se \sqrt{\frac{1+g}{g} \log\frac{1+g}{\alpha^2}},
#' \quad g = \psi_{min}^2/se^2,}
#' with \eqn{\hat\theta} the inverse-variance weighted estimate, se its
#' standard error, and \eqn{\psi_{min}} the minimal relevant effect of the
#' design. For the other types the bounds are found numerically.
#'
#' With \code{method="product"} the interval consists of the values theta0
#' for which the product of the study e-values against "the effect is
#' theta0" stays below the threshold. Each factor is an e-value if theta0
#' is the effect of all studies, so the interval is valid as a confidence
#' interval for a common effect. It is wider than that of "CE" when the
#' studies agree, and it can be empty: if the studies contradict each
#' other, every theta0 is rejected, as no single value is compatible with
#' all of them. An empty set is thus evidence against a common effect, and
#' not an error. With \code{method="CE"} the interval is never empty.
#'
#' @section Effective sample size for "GEN":
#' The z-statistic of study i is \code{(yi-h0)/sqrt(vi)}. Unlike a p-value,
#' the e-value also depends on the effective sample size nEff, because the
#' parameter of the test (e.g., g) is on the scale of a standardised effect
#' of a single observation. With the sampling variance \code{vi} known, nEff
#' is \code{sigma^2/vi}, where sigma is the standard deviation of the
#' designObj: the sample size at which a study with standard deviation sigma
#' has sampling variance \code{vi}. For instance, \code{vi=0.04} and
#' \code{sigma=1} give nEff = 25. Put differently, the minimal clinically
#' relevant effect of the designObj is on the scale of \code{yi}, and the
#' e-value depends on the data only through \code{yi} and \code{vi}.
#'
#' Sample sizes \code{n1i} and \code{n2i}, or \code{ni}, can be given for
#' "GEN". They do not change the e-values. They are reported, and used as
#' the widths of the plateaus in the plot.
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
#' @param data optional data frame that contains the variables above. The
#' columns can have any name: give each argument the column to use, either
#' as a name, \code{yi=estimate}, or as a character string,
#' \code{yi="estimate"}. The string form also works from within a function
#' or a loop. An argument that is not given is taken from the column of
#' data with the name of the argument, if there is one.
#' @param slab optional vector of study labels.
#' @param subset optional logical or numeric vector that selects studies.
#' @param measure character, one of "GEN", "ZCOR", "PR", "MD", "MN", "OR".
#' @param designObj a design object: made with \code{\link{designSaviZ}} for
#' "GEN", "ZCOR" and "PR", with \code{\link{designSaviT}} for "MD" and "MN",
#' and with \code{\link{designSaviMaOddsRatio}} for "OR".
#' @param method "product" (default) or "CE", see the section on methods.
#' "FE" (fixed-effect) and "EE" (equal-effects) are other names for "CE".
#' @param alphaMeta numeric in (0, 1). The meta e-value is compared to
#' 1/alphaMeta.
#' @param alphaRelevanceMeta numeric in (0, 1). The meta e-relevance value is
#' compared to alphaRelevanceMeta.
#' @param p0 numeric in (0, 1), the proportion under the null for "PR".
#' @param nuMin numeric, studies with at most this many degrees of freedom
#' get t-statistic zero for "MD" and "MN", as in \code{\link{saviIpdMa}}.
#' @param ciValue numeric in (0, 1), the level of the confidence sequence,
#' by default 1-alphaMeta. \code{NULL} skips it.
#' @param ciScale character, the scale of the confidence sequence for the
#' t-test measures "MD" and "MN": "meanDifference" (default) for the mean
#' (difference) itself, "standardised" for the standardised effect size, see
#' the section on the confidence sequence. Ignored for the other measures.
#'
#' @return An object of class "saviMa", a list with
#' \describe{
#'   \item{logMetaE, logMetaERelevance}{log of the meta e-value and the meta
#'   e-relevance value.}
#'   \item{confSeq}{for the z-test and the t-test measures, the anytime-valid
#'   confidence interval of level ciValue based on all studies, see the
#'   section on the confidence sequence; for the t-test measures on the
#'   scale set by \code{ciScale}. \code{c(NA, NA)} if it is empty.}
#'   \item{estimate}{the inverse-variance weighted estimate of \code{yi}
#'   and its standard error, for reference. Not used by "product".}
#'   \item{metaDecision}{1 if the meta e-value is at least 1/alphaMeta, -1 if
#'   it is not and the meta e-relevance value is at most alphaRelevanceMeta,
#'   0 otherwise.}
#'   \item{studies}{data frame with one row per study: the estimate yi, its
#'   variance vi, the test statistic, n1, n2, nEff, nSamples, pValue,
#'   eValue, eRelevance and decision; for the z-tests also impliedSigma
#'   (\code{sqrt(vi*nEff)}) and for the t-tests nu; and logMetaE and
#'   logMetaERelevance, the meta values of the studies up to and including
#'   that row, which the plot uses; and ciLower and ciUpper, the confidence
#'   interval based on the studies up to and including that row.}
#'   \item{settings}{list with the thresholds and the design parameters.}
#' }
#'
#' @export
#'
#' @examples
#' # The columns of the data can have any name
#' studies <- data.frame(trial=c("a", "b", "c"),
#'                       estimate=c(0.31, 0.12, 0.45),
#'                       stdErr=c(0.15, 0.11, 0.21))
#' designObjNames <- designSaviZ(meanDiffMin=0.3, testType="twoSample")
#'
#' saviMa(yi=estimate, sei=stdErr, slab=trial, data=studies,
#'        designObj=designObjNames)
#'
#' # The same with character strings, which also works within a function
#' saviMa(yi="estimate", sei="stdErr", slab="trial", data=studies,
#'        designObj=designObjNames)
#'
#' data <- data.frame(
#'   study = c("Study 1", "Study 2", "Study 3", "Study 4", "Study 5"),
#'   yi = c(0.25, 0.42, 0.02, 0.24, 0.33),
#'   vi = c(0.020, 0.030, 0.025, 0.015, 0.020)
#' )
#'
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
#'                          relevanceTest=TRUE)
#'
#' # Product of the study e-values (default)
#' res <- saviMa(yi, vi, data=data, slab=study, designObj=designObj)
#' res
#' plot(res)
#'
#' # Common-effect: one effect common to all studies
#' resFe <- saviMa(yi, vi, data=data, slab=study, designObj=designObj,
#'                 method="CE")
#' resFe
#' plot(resFe)
#'
#' ## When does which method do well?
#'
#' # 1. All studies share the effect 0.3: common-effect gathers more evidence
#' sameData <- generateMaData(nStudies=6, n=50, esTrue=0.3, seed=1)
#' saviMa(data=sameData, designObj=designObj)
#' saviMa(data=sameData, designObj=designObj, method="CE")
#'
#' # 2. The effects differ in sign and cancel in the pooled estimate: the
#' # product still finds them, common-effect does not
#' mixedData <- generateMaData(nStudies=6, n=50, seed=1,
#'                             esTrue=c(0.45, -0.45, 0.45, -0.45, 0.45, -0.45))
#' saviMa(data=mixedData, designObj=designObj)
#' saviMa(data=mixedData, designObj=designObj, method="CE")
#'
#' # 3. The table in the section on methods: 500 meta-analyses per scenario
#' \donttest{
#' designObjSim <- designSaviZ(meanDiffMin=0.3, testType="twoSample")
#'
#' scenarios <- list(
#'   "None"=function() 0,
#'   "0.3 in all studies"=function() 0.3,
#'   "0.45 and -0.45, alternating"=function() rep(c(0.45, -0.45), 3),
#'   "0.9 in one study, 0 in five"=function() c(0.9, 0, 0, 0, 0, 0),
#'   "Normal around 0 with sd 0.5"=function() rnorm(6, mean=0, sd=0.5))
#'
#' simTable <- t(sapply(scenarios, function(esFunc) {
#'   set.seed(123)
#'
#'   eValues <- replicate(500, {
#'     dat <- generateMaData(nStudies=6, n=50, esTrue=esFunc())
#'     # ciValue=NULL skips the confidence sequence, which saves time
#'     c(exp(saviMa(data=dat, designObj=designObjSim,
#'                  ciValue=NULL)$logMetaE),
#'       exp(saviMa(data=dat, designObj=designObjSim, method="CE",
#'                  ciValue=NULL)$logMetaE))
#'   })
#'
#'   c("medianProduct"=median(eValues[1, ]), "medianCE"=median(eValues[2, ]),
#'     "reaches20Product"=mean(eValues[1, ] >= 20),
#'     "reaches20CE"=mean(eValues[2, ] >= 20))
#' }))
#'
#' signif(simTable, 3)
#' }
#'
#' ## Other measures
#'
#' # Correlations
#' designObjCor <- designSaviZ(meanDiffMin=0.2, testType="oneSample")
#' saviMa(measure="ZCOR", ri=c(0.27, 0.12, 0.23, 0.21),
#'        ni=c(80, 120, 100, 90), designObj=designObjCor)
#'
#' # Proportions against 1/2
#' saviMa(measure="PR", xi=c(61, 101, 76), ni=c(100, 180, 122),
#'        designObj=designObjCor)
#'
#' # Mean differences with a t-test
#' designObjT <- designSaviT(deltaMin=0.5, testType="twoSample")
#' saviMa(measure="MD", m1i=c(5.1, 4.9, 5.4), m2i=c(4.6, 4.5, 4.9),
#'        sd1i=c(1.1, 0.9, 1.2), sd2i=c(1.0, 1.0, 1.1),
#'        n1i=c(40, 55, 48), n2i=c(42, 50, 48), designObj=designObjT)
#'
#' # Two-by-two tables
#' designObjOr <- designSaviMaOddsRatio(logOddsRatioMin=log(2))
#' saviMa(measure="OR", ai=c(32, 52, 25), bi=c(18, 38, 25),
#'        ci=c(20, 34, 16), di=c(30, 56, 34), designObj=designObjOr)
saviMa <- function(yi, vi, n1i=NULL, n2i=NULL, ni=NULL, sei=NULL, ri=NULL,
                   m1i=NULL, m2i=NULL, sd1i=NULL, sd2i=NULL, mi=NULL, sdi=NULL,
                   ai=NULL, bi=NULL, ci=NULL, di=NULL, xi=NULL,
                   data=NULL, slab=NULL, subset=NULL,
                   measure=c("GEN", "ZCOR", "PR", "MD", "MN", "OR"),
                   designObj, method=c("product", "CE", "FE", "EE"),
                   alphaMeta=0.05, alphaRelevanceMeta=alphaMeta,
                   p0=0.5, nuMin=3, ciValue=1-alphaMeta,
                   ciScale=c("meanDifference", "standardised")) {

  checkSaviMaSettings(if (missing(designObj)) NULL else designObj,
                      "alphaMeta"=alphaMeta,
                      "alphaRelevanceMeta"=alphaRelevanceMeta)

  method <- match.arg(method)
  ciScale <- match.arg(ciScale)

  # Note: Common-effect and equal-effects are other names for common-effect
  if (method %in% c("FE", "EE"))
    method <- "CE"


  ## Data: evaluated in data first, as in rma ----
  #
  mf <- match.call()
  callerEnv <- parent.frame()
  getVar <- function(name) {
    # Note: An argument that is not given is taken from the column of data
    # with its name, if there is one
    if (is.null(mf[[name]]))
      return(if (is.data.frame(data)) data[[name]])

    value <- eval(mf[[name]], data, callerEnv)

    # Note: A single character string that is the name of a column of data
    # refers to that column. This allows for calls from within functions
    #
    if (is.character(value) && length(value)==1 && is.data.frame(data) &&
        value %in% names(data) && !(name=="slab" && nrow(data)==1))
      value <- data[[value]]

    value
  }

  varNames <- c("yi", "vi", "sei", "ri", "n1i", "n2i", "ni", "m1i", "m2i",
                "sd1i", "sd2i", "mi", "sdi", "ai", "bi", "ci", "di", "xi")
  vars <- lapply(stats::setNames(varNames, varNames), getVar)
  vars <- vars[!vapply(vars, is.null, logical(1))]

  labels <- getVar("slab")

  if (is.null(labels) && is.data.frame(data))
    labels <- data[["study"]]

  subsetVector <- getVar("subset")

  if (missing(measure) && !is.null(attr(data, "measure"))) {
    measure <- match.arg(attr(data, "measure"), measure)
  } else if (missing(measure)) {
    measure <- if (!is.null(vars[["ai"]])) "OR" else
      if (!is.null(vars[["m1i"]])) "MD" else
        if (!is.null(vars[["mi"]])) "MN" else
          if (!is.null(vars[["ri"]])) "ZCOR" else
            if (!is.null(vars[["xi"]])) "PR" else "GEN"
  } else {
    measure <- match.arg(measure)
  }

  # Note: Checking the summary statistics is separate from the computations
  checkedData <- checkSaviMaData("vars"=vars, "labels"=labels,
                                 "measure"=measure, "designObj"=designObj)
  vars <- checkedData[["vars"]]
  labels <- checkedData[["labels"]]
  neededVars <- checkedData[["neededVars"]]
  k <- checkedData[["k"]]
  analysisType <- checkedData[["analysisType"]]
  testType <- checkedData[["testType"]]

  # Note: For update(): the summary statistics of the studies as given
  inputFrame <- as.data.frame(
    vars[vapply(vars, function(value) length(value)==k, logical(1))],
    stringsAsFactors=FALSE)
  inputFrame[["slab"]] <- as.character(labels)

  if (!is.null(subsetVector))
    inputFrame <- inputFrame[subsetVector, , drop=FALSE]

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

  if (measure=="GEN") {
    y <- getNumeric("yi")
    v <- getNumeric("vi")

    # Note: The effective sample size is the one at which a study with the
    # standard deviation of the designObj has sampling variance vi. Sample
    # sizes, if given, are only reported and used as widths in the plot.
    nEff <- sigma^2/v

    if (testType=="twoSample") {
      nSamples <- n1+n2
    } else {
      if (all(is.na(n)))
        n <- n1

      nSamples <- n1 <- n
      n2 <- rep(NA_real_, k)
    }
  } else if (measure=="ZCOR") {
    y <- atanh(getNumeric("ri"))
    nEff <- n-3
    v <- 1/nEff
    nSamples <- n1 <- n
  } else if (measure=="PR") {
    checkSaviInput(p0 > 0, p0 < 1)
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
    saviStop("No studies left to analyse.")

  ## Study e-values ----
  #
  eValues <- eRelevance <- statistic <- pValues <- rep(NA_real_, k)

  # The common-effect e-relevance value needs the one-sided values per study
  sides <- if (alternative=="twoSided") c("greater", "less") else alternative
  relevanceSides <- matrix(NA_real_, nrow=k, ncol=length(sides),
                           dimnames=list(NULL, sides))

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
      # two-sample design. sqrt(nEff)/impliedSigma = 1/sqrt(vi), so that
      # parameters on the scale of yi are standardised with the standard
      # error of the study.
      eValues[i] <- saviZTestStat(
        "z"=zStat, "n1"=someNEff, "parameter"=parameter,
        "alternative"=alternative, "sigma"=impliedSigma,
        "eType"=eType)[["eValue"]]

      if (relevanceTest)
        eRelevance[i] <- saviRelevanceZStat(
          "z"=zStat, "n1"=someNEff, "parameter"=relevanceParameter,
          "alternative"=alternative, "sigma"=impliedSigma)[["eValue"]]

      relevanceFunc <- function(side) saviRelevanceZStat(
        "z"=zStat, "n1"=someNEff, "parameter"=relevanceParameter,
        "alternative"=side, "sigma"=impliedSigma)[["eValue"]]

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

      relevanceFunc <- function(side) suppressWarnings(saviRelevanceTStatNEffNu(
        "t"=tStat, "nEff"=someNEff, "nu"=someNu,
        "parameter"=relevanceParameter, "alternative"=side,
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

      relevanceFunc <- function(side) saviRelevanceTwoPropConditionalStat(
        "ya"=ya, "na"=na, "nb"=nb, "n1"=nEvents,
        "logOddsRatio"=relevanceParameter, "alternative"=side)[["eValue"]]

      statistic[i] <- someY/sqrt(someV)
      pValues[i] <- stats::fisher.test(
        matrix(c(ya, na-ya, nEvents-ya, nb-(nEvents-ya)), nrow=2),
        "alternative"=switch(alternative, "twoSided"="two.sided", alternative)
      )[["p.value"]]
    }

    if (relevanceTest && method=="CE")
      relevanceSides[i, ] <- vapply(sides, relevanceFunc, numeric(1))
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

  ## Meta-analysis ----
  #
  # The running values after each study are kept for the plot. The meta
  # values are the last of these.
  #
  if (method=="product") {
    logMetaEPath <- cumsum(log(eValues))
    logMetaERelevancePath <- if (relevanceTest) cumsum(log(eRelevance)) else
      rep(NA_real_, k)
  } else {
    logMetaEPath <- vapply(seq_len(k), function(i) computeSaviMaCommonEffect(
      studies[seq_len(i), , drop=FALSE], "analysisType"=analysisType,
      "parameter"=if (analysisType=="2x2") designObj[["esMin"]] else parameter,
      "eType"=if (is.null(eType)) "eGauss" else eType,
      "alternative"=alternative, "h0"=h0, "nuMin"=nuMin), numeric(1))

    # Note: At a common effect of the relevance size the likelihood ratio of
    # all studies is the product of those of the studies, per side
    logMetaERelevancePath <- rep(NA_real_, k)

    if (relevanceTest) {
      runningSides <- matrix(NA_real_, nrow=k, ncol=length(sides))

      for (j in seq_along(sides))
        runningSides[, j] <- cumsum(log(relevanceSides[, j]))

      logMetaERelevancePath <- do.call(pmax, as.data.frame(runningSides))
    }
  }

  studies[["logMetaE"]] <- unname(logMetaEPath)
  studies[["logMetaERelevance"]] <- unname(logMetaERelevancePath)

  logMetaE <- logMetaEPath[k]
  logMetaERelevance <- logMetaERelevancePath[k]

  metaDecision <- if (logMetaE >= log(1/alphaMeta)) 1L else
    if (relevanceTest && logMetaERelevance <= log(alphaRelevanceMeta)) -1L else 0L

  ## Confidence sequence ----
  #
  # After each study: the null values that the meta e-value of the studies
  # so far does not reject. For the z-test measures on the scale of yi, for
  # the t-test measures on that of the mean (difference) or, with
  # ciScale="standardised", on that of the standardised effect size.
  #
  confSeq <- matrix(NA_real_, nrow=k, ncol=2)
  hasConfSeq <- analysisType %in% c("z", "t") && !is.null(ciValue)

  # Note: With the default ciValue=1-alphaMeta the threshold of the
  # e-values is 1/alphaMeta. It is taken from alphaMeta itself, as
  # 1-alphaMeta is 1 in floating point for an alphaMeta below about 1e-16
  hasDefaultCiValue <- missing(ciValue)

  if (hasConfSeq) {
    if (hasDefaultCiValue) {
      logThreshold <- -log(alphaMeta)
    } else {
      checkSaviInput(ciValue > 0, ciValue < 1)
      logThreshold <- -log(1-ciValue)
    }

    # Note: A confidence sequence is to treat both directions alike. It
    # is therefore always based on the two-sided version of the prior of the
    # design, also if the design, and with it the test, is one-sided. The
    # size of the parameter is that of the design
    ciParameter <- abs(parameter)

    # For the standardised effect size the log meta e-value against no
    # effect is needed with that two-sided prior. For a two-sided design it
    # is that of the test
    logMetaETwoSidedPath <- if (analysisType != "t" ||
                                ciScale != "standardised") {
      NULL
    } else if (alternative=="twoSided") {
      logMetaEPath
    } else {
      computeSaviMaLogMetaETwoSidedPath(
        studies, "method"=method, "parameter"=ciParameter, "eType"=eType,
        "nuMin"=nuMin, "alternative"=alternative,
        "logMetaEPath"=logMetaEPath)
    }

    for (i in seq_len(k)) {
      confSeq[i, ] <- if (analysisType=="z") {
        computeSaviMaConfInt(
          studies[seq_len(i), , drop=FALSE], "method"=method,
          "parameter"=ciParameter, "eType"=eType, "alternative"="twoSided",
          "ciValue"=ciValue, "logThreshold"=logThreshold)
      } else if (ciScale=="meanDifference") {
        computeSaviMaConfIntMeanDiff(
          studies[seq_len(i), , drop=FALSE], "method"=method,
          "parameter"=ciParameter, "eType"=eType, "alternative"="twoSided",
          "ciValue"=ciValue, "nuMin"=nuMin, "logThreshold"=logThreshold)
      } else {
        computeSaviMaConfIntT(
          studies[seq_len(i), , drop=FALSE],
          "logMetaE"=logMetaETwoSidedPath[i], "ciValue"=ciValue,
          "nuMin"=nuMin, "logThreshold"=logThreshold)
      }
    }
  }

  studies[["ciLower"]] <- confSeq[, 1]
  studies[["ciUpper"]] <- confSeq[, 2]

  # The usual inverse-variance estimate, for reference
  weights <- 1/studies[["vi"]]
  estimate <- if (all(is.finite(weights)))
    c("estimate"=sum(weights*studies[["yi"]])/sum(weights),
      "se"=1/sqrt(sum(weights))) else c("estimate"=NA_real_, "se"=NA_real_)

  result <- list(
    "logMetaE"=logMetaE, "logMetaERelevance"=logMetaERelevance,
    "metaDecision"=metaDecision, "estimate"=estimate,
    "confSeq"=if (hasConfSeq) confSeq[k, ],
    "studies"=studies,
    "settings"=list(
      "measure"=measure, "method"=method, "analysisType"=analysisType, "testType"=testType,
      "alpha"=alpha, "alphaRelevance"=alphaRelevance,
      "alphaMeta"=alphaMeta, "alphaRelevanceMeta"=alphaRelevanceMeta,
      "relevanceTest"=relevanceTest, "eType"=eType,
      "parameter"=if (analysisType=="2x2") designObj[["esMin"]] else parameter,
      "relevanceParameter"=relevanceParameter, "alternative"=alternative,
      "h0"=unname(h0), "sigma"=sigma, "esMin"=designObj[["esMin"]],
      "varEqual"=designObj[["varEqual"]],
      "ciValue"=ciValue, "hasDefaultCiValue"=hasDefaultCiValue,
      "ciScale"=if (analysisType=="t") ciScale,
      "pilot"=isTRUE(designObj[["pilot"]])),
    "input"=inputFrame,
    "updateArgs"=c(list(
      # Note: Without the simulations of the design, which can be large
      "designObj"=designObj[!vapply(designObj, function(item) {
        utils::object.size(item) > 1e5
      }, logical(1))],
      "measure"=measure, "method"=method, "alphaMeta"=alphaMeta,
      "alphaRelevanceMeta"=alphaRelevanceMeta, "p0"=p0, "nuMin"=nuMin,
      "ciScale"=ciScale),
      # Note: A default ciValue is left out, so that update() follows
      # alphaMeta again. list() keeps an explicit NULL
      if (!hasDefaultCiValue) list("ciValue"=ciValue)))

  class(result) <- "saviMa"
  return(result)
}

#' Updates a meta-analysis of summary statistics with new studies
#'
#' Adds studies to a \code{\link{saviMa}} analysis. Only the summary
#' statistics of the new studies are needed: the object keeps those of the
#' earlier studies, which are the state of this analysis. The result is the
#' same as the analysis of all studies at once, with the new studies after
#' the earlier ones.
#'
#' The settings of the first call hold: the measure, the design, the method
#' and the thresholds.
#'
#' @param object a 'saviMa' object.
#' @param data a data frame with the summary statistics of the new studies,
#' with the same columns as the first call used, for instance yi and vi, or
#' m1i, m2i, sd1i, sd2i, n1i and n2i. The optional column slab (or study)
#' holds their labels.
#' @param ... instead of data: the summary statistics as named vectors, for
#' instance \code{yi=0.4, vi=0.02, slab="Study 9"}.
#'
#' @returns the updated 'saviMa' object.
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="oneSample")
#'
#' res <- saviMa(yi=c(0.35, 0.12, 0.48), vi=c(0.02, 0.03, 0.015),
#'               designObj=designObj)
#'
#' # A new study comes in
#' res <- update(res, yi=0.41, vi=0.01, slab="Study 4")
#' res
#'
#' # The same as all studies at once
#' saviMa(yi=c(0.35, 0.12, 0.48, 0.41), vi=c(0.02, 0.03, 0.015, 0.01),
#'        designObj=designObj)$logMetaE
update.saviMa <- function(object, data=NULL, ...) {
  updateArgs <- object[["updateArgs"]]
  oldInput <- object[["input"]]

  if (is.null(updateArgs) || is.null(oldInput))
    saviStop("The object has no state. Please run saviMa() again with this ",
             "version of the package, after which update() can be used.")

  if (is.null(data))
    data <- as.data.frame(list(...), stringsAsFactors=FALSE)
  else if (length(list(...)) > 0)
    saviStop("Please give the new studies either as data, or as named vectors.")

  data <- as.data.frame(data, stringsAsFactors=FALSE)

  if (nrow(data)==0)
    return(object)

  if (is.null(data[["slab"]]))
    data[["slab"]] <- if (!is.null(data[["study"]])) as.character(data[["study"]]) else
      paste("Study", nrow(oldInput)+seq_len(nrow(data)))

  neededColumns <- names(oldInput)
  missingColumns <- setdiff(neededColumns, names(data))

  if (length(missingColumns) > 0)
    saviStop("The new studies miss the column(s): ",
             paste(missingColumns, collapse=", "), ".")

  combined <- rbind(oldInput, data[, neededColumns, drop=FALSE])
  combined[["slab"]] <- make.unique(as.character(combined[["slab"]]))

  do.call(saviMa, c(list("data"=combined, "slab"="slab"), updateArgs))
}

#' Generates Summary Statistics of Studies for a Meta-Analysis
#'
#' Simulates the summary statistics that a set of finished studies report,
#' in the format that \code{\link{saviMa}} reads for the given measure. It is
#' the counterpart of \code{\link{generateIpdData}} for summary statistics.
#'
#' The true effect of study i is \code{esTrue} plus a normal deviation with
#' standard deviation \code{tau}. With \code{tau=0} and a single
#' \code{esTrue} all studies share one effect; a vector \code{esTrue} sets
#' the effect of each study. What "effect" means depends on the measure:
#' \tabular{lll}{
#'   \strong{measure} \tab \strong{esTrue} \tab \strong{Scale of tau} \cr
#'   \code{"GEN"} \tab mean, or difference in means, in the units of \code{yi} \tab the same \cr
#'   \code{"MD"}, \code{"MN"} \tab standardised mean (difference), the mean is \code{esTrue*sigma} \tab the same \cr
#'   \code{"ZCOR"} \tab correlation \tab Fisher's z \cr
#'   \code{"PR"} \tab proportion \tab log odds \cr
#'   \code{"OR"} \tab log odds ratio \tab the same \cr
#' }
#'
#' @param nStudies integer, the number of studies.
#' @param n integer, or vector of length nStudies: the sample size of each
#' study. For measures with two groups it is the size of the first group,
#' the second group has \code{ratio*n} participants.
#' @param esTrue numeric, or vector of length nStudies, the true effect, see
#' the table.
#' @param tau non-negative numeric, the standard deviation of the true
#' effects between studies.
#' @param measure character, one of "GEN", "ZCOR", "PR", "MD", "MN", "OR",
#' see \code{\link{saviMaMeasures}}.
#' @param testType "twoSample", "oneSample" or "paired". Only used for
#' "GEN".
#' @param sigma positive numeric, the standard deviation of an observation
#' for "GEN", "MD" and "MN".
#' @param ratio positive numeric, the size of the second group relative to
#' the first.
#' @param baseLineMean numeric, the mean of the second group for "MD".
#' @param pBase numeric in (0, 1), the probability of an event in the second
#' group for "OR".
#' @param seed optional seed.
#'
#' @return A data frame with one row per study, with the column study, the
#' columns that \code{saviMa} needs for the measure (named as its
#' arguments, so that \code{saviMa(data=dat, designObj=designObj)} finds
#' them), and the column esTrue with the true effect of each study. The
#' measure is stored in the attribute "measure".
#' @export
#'
#' @examples
#' # Five studies with the same effect
#' generateMaData(nStudies=5, n=40, esTrue=0.3, seed=1)
#'
#' # Effects that differ between studies
#' generateMaData(nStudies=5, n=40, esTrue=0.3, tau=0.4, seed=1)
#'
#' # Other measures
#' generateMaData(nStudies=3, n=c(40, 85, 60), esTrue=0.25, measure="ZCOR",
#'                seed=1)
#' generateMaData(nStudies=3, n=50, esTrue=0.5, measure="MD", seed=1)
#' generateMaData(nStudies=3, n=60, esTrue=log(2), measure="OR", seed=1)
generateMaData <- function(nStudies, n, esTrue, tau=0,
                           measure=c("GEN", "ZCOR", "PR", "MD", "MN", "OR"),
                           testType=c("twoSample", "oneSample", "paired"),
                           sigma=1, ratio=1, baseLineMean=0, pBase=0.3,
                           seed=NULL) {
  preserveSeedOnExit(seed)

  measure <- match.arg(measure)
  testType <- match.arg(testType)

  checkSaviInput(nStudies >= 1, all(n >= 2), tau >= 0, sigma > 0, ratio > 0,
            length(n) %in% c(1, nStudies), length(esTrue) %in% c(1, nStudies))

  if (!is.null(seed))
    set.seed(seed)

  k <- nStudies
  n1 <- rep(as.integer(n), length.out=k)
  n2 <- pmax(as.integer(round(ratio*n1)), 2L)
  esTrue <- rep(esTrue, length.out=k)

  # The study effects vary on a scale without bounds
  toScale <- switch(measure, "ZCOR"=atanh, "PR"=stats::qlogis, identity)
  fromScale <- switch(measure, "ZCOR"=tanh, "PR"=stats::plogis, identity)

  if (measure=="ZCOR" && any(abs(esTrue) >= 1))
    saviStop("For ZCOR esTrue is a correlation, strictly between -1 and 1.")

  if (measure=="PR" && any(esTrue <= 0 | esTrue >= 1))
    saviStop("For PR esTrue is a proportion, strictly between 0 and 1.")

  effects <- fromScale(toScale(esTrue)+stats::rnorm(k, mean=0, sd=tau))

  result <- data.frame("study"=paste("Study", seq_len(k)), stringsAsFactors=FALSE)

  # Mean and standard deviation of a normal sample of size m
  sampleMean <- function(mu, m) stats::rnorm(k, mean=mu, sd=sigma/sqrt(m))
  sampleSd <- function(m) sigma*sqrt(stats::rchisq(k, df=m-1)/(m-1))

  if (measure=="GEN") {
    nEff <- if (testType=="twoSample") 1/(1/n1+1/n2) else n1

    result[["vi"]] <- sigma^2/nEff
    result[["yi"]] <- stats::rnorm(k, mean=effects, sd=sqrt(result[["vi"]]))
    result <- result[, c("study", "yi", "vi")]

    if (testType=="twoSample") {
      result[["n1i"]] <- n1
      result[["n2i"]] <- n2
    } else {
      result[["ni"]] <- n1
    }
  } else if (measure=="ZCOR") {
    result[["ri"]] <- vapply(seq_len(k), function(i) {
      x <- stats::rnorm(n1[i])
      y <- effects[i]*x+sqrt(1-effects[i]^2)*stats::rnorm(n1[i])
      stats::cor(x, y)
    }, numeric(1))
    result[["ni"]] <- n1
  } else if (measure=="PR") {
    result[["xi"]] <- stats::rbinom(k, size=n1, prob=effects)
    result[["ni"]] <- n1
  } else if (measure=="MD") {
    result[["m1i"]] <- sampleMean(baseLineMean+effects*sigma, n1)
    result[["m2i"]] <- sampleMean(baseLineMean, n2)
    result[["sd1i"]] <- sampleSd(n1)
    result[["sd2i"]] <- sampleSd(n2)
    result[["n1i"]] <- n1
    result[["n2i"]] <- n2
  } else if (measure=="MN") {
    result[["mi"]] <- sampleMean(effects*sigma, n1)
    result[["sdi"]] <- sampleSd(n1)
    result[["ni"]] <- n1
  } else if (measure=="OR") {
    checkSaviInput(pBase > 0, pBase < 1)

    result[["ai"]] <- stats::rbinom(k, size=n1,
                                    prob=stats::plogis(stats::qlogis(pBase)+effects))
    result[["bi"]] <- n1-result[["ai"]]
    result[["ci"]] <- stats::rbinom(k, size=n2, prob=pBase)
    result[["di"]] <- n2-result[["ci"]]
  }

  result[["esTrue"]] <- effects
  attr(result, "measure") <- measure

  return(result)
}

#' Common-Effect Meta e-Value
#'
#' Helper function of \code{\link{saviMa}} for \code{method="CE"}. Computes
#' the log of the e-value for the null of no effect in any study against the
#' alternative that all studies share one effect, with the prior of the
#' design on that common effect.
#'
#' For the z-test measures the e-value is the z-test e-value of the
#' inverse-variance weighted estimate, with the effective sample sizes
#' added up. For the t-test measures and the two-by-two tables the
#' likelihood ratios of the studies (noncentral t, and Fisher's noncentral
#' hypergeometric, respectively) are multiplied at a common standardised
#' effect or log odds ratio, and averaged over the prior numerically.
#'
#' @param studies the studies data frame made by \code{saviMa}.
#' @param analysisType "z", "t" or "2x2".
#' @param parameter the parameter of the design; for "2x2" the minimal log
#' odds ratio.
#' @param eType the type of e-value. For "t" one of "mom", "eGauss" and
#' "grow", for "2x2" one of "eGauss" and "grow".
#' @param alternative "twoSided", "greater" or "less".
#' @param h0 the null value.
#' @param nuMin studies with at most this many degrees of freedom are
#' skipped for "t".
#'
#' @return numeric, the log of the common-effect meta e-value.
#' @keywords internal
computeSaviMaCommonEffect <- function(studies, analysisType, parameter, eType,
                                     alternative, h0=0, nuMin=3) {
  if (analysisType=="z") {
    weights <- 1/studies[["vi"]]
    nEffTotal <- sum(studies[["nEff"]])
    zStat <- sum(weights*(studies[["yi"]]-h0))/sqrt(sum(weights))

    eValue <- saviZTestStat(
      "z"=zStat, "n1"=nEffTotal, "parameter"=parameter,
      "alternative"=alternative, "sigma"=sqrt(nEffTotal/sum(weights)),
      "eType"=eType)[["eValue"]]

    return(log(unname(eValue)))
  }

  ## Log likelihood ratio of all studies at a common effect ----
  #
  if (analysisType=="t") {
    usable <- is.finite(studies[["nu"]]) & studies[["nu"]] > nuMin
    tStats <- studies[["ti"]][usable]
    nus <- studies[["nu"]][usable]
    rootNEffs <- sqrt(studies[["nEff"]][usable])

    if (length(tStats)==0)
      return(0)

    # Note: Not as dt(tStats, df=nus, ncp=..., log=TRUE) minus the null. The
    # noncentral density of R is a difference of two distribution functions,
    # and is -Inf once it falls below about 1e-12 of its top, that is, with
    # the ncp some 5 to 10 away from the t-statistic
    logLr <- function(effect)
      sum(computeLogNoncentralTRatio(tStats, nus, rootNEffs*effect))
  } else {
    nEvents <- studies[["ai"]]+studies[["ci"]]
    usable <- nEvents > 0 & nEvents < studies[["n1"]]+studies[["n2"]]

    if (!any(usable))
      return(0)

    logDensity <- function(logOdds) sum(vapply(which(usable), function(i)
      log(BiasedUrn::dFNCHypergeo(
        "x"=studies[["ai"]][i], "m1"=studies[["n1"]][i],
        "m2"=studies[["n2"]][i], "n"=nEvents[i], "odds"=exp(logOdds))),
      numeric(1)))

    logNull <- logDensity(0)
    # Note: Here the effect is the log odds ratio
    logLr <- function(effect) logDensity(effect)-logNull
  }

  size <- abs(unname(parameter))

  ## Prior on the common effect ----
  #
  if (eType=="grow") {
    points <- switch(alternative, "twoSided"=c(size, -size),
                     "greater"=size, "less"=-size)
    logValues <- vapply(points, logLr, numeric(1))

    return(max(logValues)+log(mean(exp(logValues-max(logValues)))))
  }

  if (analysisType=="t" && eType=="mom") {
    # Normal moment prior with scale g, as in saviTTestStatNEffNu
    priorSd <- sqrt(size)
    logPrior <- function(x) log(x^2/size)+stats::dnorm(x, sd=priorSd, log=TRUE)
  } else if (analysisType=="t" && eType=="eGauss") {
    priorSd <- sqrt(size)
    logPrior <- function(x) stats::dnorm(x, sd=priorSd, log=TRUE)
  } else if (analysisType=="2x2" && eType=="eGauss") {
    priorSd <- size
    logPrior <- function(x) stats::dnorm(x, sd=priorSd, log=TRUE)
  } else {
    saviStop('method="CE" is not available for eType "', eType,
         '" with this measure. Use "mom", "eGauss" or "grow".')
  }

  # Note: A one-sided prior is the two-sided one restricted to a side
  bound <- 10*priorSd
  intervals <- switch(alternative,
                      "twoSided"=list(c(-bound, 0), c(0, bound)),
                      "greater"=list(c(0, bound)), "less"=list(c(-bound, 0)))
  logSideFactor <- if (alternative=="twoSided") 0 else log(2)

  # Note: Kept finite, as the moment prior is zero at zero
  logIntegrand <- function(x) {
    value <- vapply(x, function(z) logLr(z)+logPrior(z), numeric(1))
    value[!is.finite(value)] <- -1e100
    value
  }

  # Note: Each side is integrated around its own peak, on a scale on which
  # the peak is one, so that a narrow peak is not missed
  logPieces <- vapply(intervals, function(interval) {
    # Note: A grid first. optimize() started on the whole interval ends in a
    # tail if the peak is narrow compared to the interval
    grid <- seq(interval[1], interval[2], length.out=81)
    gridValues <- logIntegrand(grid)
    best <- which.max(gridValues)
    peak <- stats::optimize(
      logIntegrand, grid[c(max(best-1, 1), min(best+1, length(grid)))],
      maximum=TRUE)

    if (gridValues[best] > peak[["objective"]])
      peak <- list("maximum"=grid[best], "objective"=gridValues[best])

    scaled <- function(x) {
      value <- exp(logIntegrand(x)-peak[["objective"]])
      value[!is.finite(value)] <- 0
      value
    }

    area <- stats::integrate(scaled, interval[1], peak[["maximum"]],
                             rel.tol=1e-8, stop.on.error=FALSE)[["value"]] +
      stats::integrate(scaled, peak[["maximum"]], interval[2],
                       rel.tol=1e-8, stop.on.error=FALSE)[["value"]]

    peak[["objective"]]+log(area)
  }, numeric(1))

  logSideFactor+max(logPieces)+log(sum(exp(logPieces-max(logPieces))))
}

#' Anytime-Valid Confidence Interval of a Savi Meta-Analysis
#'
#' Helper function of \code{\link{saviMa}} for the z-test measures. The
#' interval consists of the null values theta0 that the meta e-value of the
#' given studies does not reject, that is, for which the meta e-value of the
#' null "the effect is theta0 in all studies" is smaller than
#' \code{1/(1-ciValue)}.
#'
#' For \code{method="CE"} with a two-sided eType "eGauss" this is the
#' interval
#' \code{estimate -/+ se*sqrt((1+g)/g*log((1+g)/alpha^2))} with
#' \code{g = nEff*parameter}, that is, the minimal relevant effect squared
#' over \code{se^2}. For the other types and for \code{method="product"} the
#' bounds are found numerically.
#'
#' For \code{method="product"} the set can be empty: if the studies
#' contradict each other, every value of a common effect is rejected. The
#' result is then \code{c(NA, NA)}.
#'
#' @param studies the studies data frame made by \code{saviMa}.
#' @param method "product" or "CE".
#' @param parameter,eType,alternative as in \code{\link{saviZTestStat}}.
#' @param ciValue numeric in (0, 1), the confidence level.
#' @param logThreshold numeric, the log of the threshold of the e-values, by
#' default that of ciValue. \code{saviMa} gives \code{-log(alphaMeta)} for
#' its default ciValue, which is exact for a very small alphaMeta.
#'
#' @return numeric vector of length two, the lower and upper bound. For a
#' one-sided alternative one of the bounds is infinite.
#' @keywords internal
#'
#' @examples
#' # The helper is called by saviMa() after each study. Three studies with
#' # a difference in means and its variance
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample")
#' res <- saviMa(yi=c(0.3, 0.2, 0.4), vi=c(0.02, 0.03, 0.02),
#'               designObj=designObj, ciValue=0.95)
#'
#' # The interval after the last study, and after each study
#' res$confSeq
#' res$studies[, c("ciLower", "ciUpper")]
#'
#' # One study: the interval of the z-test itself
#' saviMa(yi=0.3, vi=0.02, designObj=designObj, ciValue=0.95)$confSeq
#' computeConfidenceIntervalZ(nEff=1/0.02, meanObs=0.3,
#'                            parameter=designObj$parameter,
#'                            eType=designObj$eType)
computeSaviMaConfInt <- function(studies, method=c("product", "CE"), parameter,
                                 eType, alternative="twoSided", ciValue=0.95,
                                 logThreshold=-log(1-ciValue)) {
  method <- match.arg(method)

  y <- studies[["yi"]]
  v <- studies[["vi"]]
  nEff <- studies[["nEff"]]
  weights <- 1/v
  estimate <- sum(weights*y)/sum(weights)
  se <- 1/sqrt(sum(weights))
  threshold <- logThreshold

  ## Log meta e-value of the null theta0, minus the threshold ----
  #
  target <- function(theta0) {
    logE <- if (method=="CE") {
      computeSaviMaCommonEffect(studies, "analysisType"="z", "parameter"=parameter,
                               "eType"=eType, "alternative"=alternative, "h0"=theta0)
    } else {
      sum(vapply(seq_along(y), function(i) log(saviZTestStat(
        "z"=(y[i]-theta0)/sqrt(v[i]), "n1"=nEff[i], "parameter"=parameter,
        "alternative"=alternative, "sigma"=sqrt(v[i]*nEff[i]),
        "eType"=eType)[["eValue"]]), numeric(1)))
    }

    # Note: Kept finite for the root finder
    max(min(unname(logE), 1e300), -1e300)-threshold
  }

  # Searches from a value inside the set in the given direction for the
  # value at which the target becomes positive
  findBound <- function(inside, direction) {
    step <- se

    for (iteration in seq_len(60)) {
      outside <- inside+direction*step

      if (target(outside) > 0)
        return(stats::uniroot(target, sort(c(inside, outside)),
                              tol=1e-10*max(1, abs(estimate)))[["root"]])

      step <- 2*step
    }

    direction*Inf
  }

  if (alternative=="twoSided") {
    # The meta e-value is smallest in between the estimates of the studies
    centre <- estimate

    if (method=="product" && diff(range(y)) > 0) {
      # Note: A grid first, as the product need not have a single valley
      grid <- sort(unique(c(estimate, y, seq(min(y), max(y), length.out=41))))
      best <- which.min(vapply(grid, target, numeric(1)))
      neighbours <- grid[c(max(best-1, 1), min(best+1, length(grid)))]

      centre <- stats::optimize(target, neighbours)[["minimum"]]

      if (target(grid[best]) < target(centre))
        centre <- grid[best]
    }

    if (target(centre) >= 0)
      return(c(NA_real_, NA_real_))

    return(c(findBound(centre, -1), findBound(centre, 1)))
  }

  # One-sided: the e-value for "greater" grows as theta0 decreases, which
  # gives a lower bound, and the other way around for "less"
  direction <- if (alternative=="greater") -1 else 1
  inside <- estimate

  for (iteration in seq_len(60)) {
    if (target(inside) < 0)
      break

    inside <- inside-direction*se*2^iteration
  }

  bound <- findBound(inside, direction)

  if (alternative=="greater") c(bound, Inf) else c(-Inf, bound)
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
  checkSaviInput(alpha > 0, alpha < 1, is.finite(logOddsRatioMin), logOddsRatioMin != 0)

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
#' saviTwoPropConditionalStat(ya=12, na=20, nb=20, n1=19,
#'                            logOddsRatio=log(2))
saviTwoPropConditionalStat <- function(ya, na, nb, n1, logOddsRatio,
                                       eType=c("eGauss", "grow"),
                                       alternative=c("twoSided", "greater", "less")) {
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
#' saviRelevanceTwoPropConditionalStat(ya=10, na=20, nb=20, n1=19,
#'                                     logOddsRatio=log(2))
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
      if (measure=="MD" && isFALSE(settings[["varEqual"]])) ", Welch",
      "\n", sep="")
  cat("method: ", if (settings[["method"]]=="CE")
    "common-effect (CE), one effect shared by all studies" else
      "product of the study e-values", "\n", sep="")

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

  estimate <- x[["estimate"]]
  confSeq <- x[["confSeq"]]

  if (!is.null(confSeq)) {
    effectLabel <- if (identical(settings[["ciScale"]], "standardised"))
      "the standardised effect size" else
        switch(measure, "ZCOR"="Fisher's z", "PR"="the proportion",
               if (testType=="oneSample") "the mean" else
                 "the difference in means")

    cat(formatSaviMaCiLevel(settings, " percent confidence sequence"), " for ",
        effectLabel, ": ", sep="")

    if (anyNA(confSeq)) {
      cat("empty, no common effect is compatible with all studies\n")
    } else {
      cat("[", formatNumber(confSeq[1]), ", ", formatNumber(confSeq[2]), "]",
          if (measure=="ZCOR") paste0(", correlation [",
                                      formatNumber(tanh(confSeq[1])), ", ",
                                      formatNumber(tanh(confSeq[2])), "]"),
          "\n", sep="")
    }
  }

  if (!is.null(estimate) && !anyNA(estimate))
    cat("inverse-variance estimate", if (measure=="OR") " of the log odds ratio",
        if (measure=="ZCOR") " of Fisher's z", ": ",
        formatNumber(estimate[["estimate"]]), " (se = ",
        formatNumber(estimate[["se"]]), ")\n", sep="")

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

#' Measures of a Savi Meta-Analysis Based on Summary Statistics
#'
#' The argument \code{measure} of \code{\link{saviMa}} says what kind of
#' summary statistics the studies report, and with that how each study is
#' turned into an e-value. The codes and the names of the inputs are those of
#' \code{escalc} and \code{rma} in the metafor package.
#'
#' \tabular{lllll}{
#'   \strong{measure} \tab \strong{Inputs} \tab \strong{Test per study} \tab \strong{designObj} \tab \strong{testType} \cr
#'   \code{"GEN"} \tab \code{yi}, \code{vi} or \code{sei} \tab z-test \tab \code{\link{designSaviZ}} \tab any \cr
#'   \code{"ZCOR"} \tab \code{ri}, \code{ni} \tab z-test on Fisher's z \tab \code{\link{designSaviZ}} \tab oneSample \cr
#'   \code{"PR"} \tab \code{xi}, \code{ni}, and \code{p0} \tab z-test of a proportion \tab \code{\link{designSaviZ}} \tab oneSample \cr
#'   \code{"MD"} \tab \code{m1i}, \code{m2i}, \code{sd1i}, \code{sd2i}, \code{n1i}, \code{n2i} \tab two-sample t-test \tab \code{\link{designSaviT}} \tab twoSample \cr
#'   \code{"MN"} \tab \code{mi}, \code{sdi}, \code{ni} \tab one-sample t-test \tab \code{\link{designSaviT}} \tab oneSample or paired \cr
#'   \code{"OR"} \tab \code{ai}, \code{bi}, \code{ci}, \code{di} \tab conditional test of the odds ratio \tab \code{\link{designSaviMaOddsRatio}} \tab - \cr
#' }
#'
#' @section Estimate, variance and effective sample size:
#' The table below gives, per measure, the estimate \code{yi} and variance
#' \code{vi} that \code{saviMa} reports in its \code{studies} table, the
#' statistic that is tested, and the effective sample size nEff that enters
#' the e-value.
#'
#' \tabular{lllll}{
#'   \strong{measure} \tab \strong{yi} \tab \strong{vi} \tab \strong{Statistic} \tab \strong{nEff} \cr
#'   \code{"GEN"} \tab as given \tab as given \tab \code{(yi-h0)/sqrt(vi)} \tab \code{sigma^2/vi} \cr
#'   \code{"ZCOR"} \tab \code{atanh(ri)} \tab \code{1/(ni-3)} \tab \code{yi/sqrt(vi)} \tab \code{ni-3} \cr
#'   \code{"PR"} \tab \code{xi/ni} \tab \code{p0*(1-p0)/ni} \tab \code{(yi-p0)/sqrt(vi)} \tab \code{ni} \cr
#'   \code{"MD"} \tab \code{m1i-m2i} \tab pooled variance/nEff, or \code{sd1i^2/n1i+sd2i^2/n2i} (Welch) \tab \code{(yi-h0)/sqrt(vi)}, with \code{n1i+n2i-2} or Welch degrees of freedom \tab \code{n1i*n2i/(n1i+n2i)} \cr
#'   \code{"MN"} \tab \code{mi} \tab \code{sdi^2/ni} \tab \code{(yi-h0)/sqrt(vi)}, with \code{ni-1} degrees of freedom \tab \code{ni} \cr
#'   \code{"OR"} \tab log odds ratio \tab sum of the reciprocal cells \tab \code{ai} given \code{ai+ci} \tab - \cr
#' }
#'
#' @section Common-effect meta e-value per measure:
#' With \code{method="CE"} all studies are taken to share one effect, on
#' which the prior of the design is put.
#' \tabular{ll}{
#'   \strong{measure} \tab \strong{Common-effect meta e-value} \cr
#'   \code{"GEN"}, \code{"ZCOR"}, \code{"PR"} \tab z-test e-value of the inverse-variance weighted estimate \code{sum(yi/vi)/sum(1/vi)}, which has variance \code{1/sum(1/vi)}, with the sum of the nEff as effective sample size \cr
#'   \code{"MD"}, \code{"MN"} \tab the noncentral t likelihood ratios of the studies multiplied at a common standardised effect, averaged over the prior; for eType "mom", "eGauss" and "grow" \cr
#'   \code{"OR"} \tab the noncentral hypergeometric likelihood ratios of the tables multiplied at a common log odds ratio, averaged over the prior \cr
#' }
#' The common-effect meta e-relevance value is the likelihood ratio of all
#' studies at a common effect of the relevance size, which is the product of
#' those of the studies, taken per sign for a two-sided test.
#'
#' @section Details per measure:
#' \describe{
#'   \item{"GEN"}{The sampling variances are taken to be known, as is usual
#'   in meta-analysis. The effective sample size is \code{sigma^2/vi}, with
#'   sigma the standard deviation of the designObj: the sample size at which
#'   a study with standard deviation sigma has sampling variance \code{vi}.
#'   Sample sizes, if given, are only reported and used in the plot.}
#'   \item{"ZCOR"}{\code{ni} is the number of pairs of observations behind
#'   each correlation. The parameter of the designObj, and the relevance
#'   size, are on the scale of Fisher's z.}
#'   \item{"PR"}{\code{xi} is the number of events out of \code{ni}. The
#'   variance is the one under the null proportion \code{p0}, so the
#'   standardised effect is \code{(p-p0)/sqrt(p0*(1-p0))}.}
#'   \item{"MD"}{Student's t-test with pooled variance, or Welch's t-test if
#'   the designObj has \code{varEqual=FALSE}.}
#'   \item{"MN"}{For a paired design \code{mi} and \code{sdi} are the mean
#'   and standard deviation of the differences, and \code{ni} is the number
#'   of pairs.}
#'   \item{"OR"}{\code{ai} and \code{bi} are the events and non-events in
#'   group 1, \code{ci} and \code{di} those in group 2. The test conditions
#'   on the total number of events \code{ai+ci}, as Fisher's exact test
#'   does. \code{yi} and \code{vi} are for display only; 1/2 is added to all
#'   cells of a table with a zero. Needs the package BiasedUrn.}
#' }
#'
#' @name saviMaMeasures
#' @aliases saviMaMeasures measures
#' @seealso \code{\link{saviMa}}
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.2, testType="oneSample")
#'
#' # The same correlations as "ZCOR" and as "GEN"
#' ri <- c(0.31, 0.12, 0.25)
#' ni <- c(40, 85, 60)
#'
#' saviMa(measure="ZCOR", ri=ri, ni=ni, designObj=designObj)
#' saviMa(measure="GEN", yi=atanh(ri), vi=1/(ni-3), designObj=designObj)
NULL

#' Plot Method for Savi Meta-Analyses Based on Summary Statistics
#'
#' Plots the meta e-value against the cumulative sample size, for the method
#' with which \code{saviMa} was run, in the style of
#' \code{\link{plot.saviIpdMa}()}. If a relevance test was run, then by
#' default the meta e-relevance value is shown in a second panel below the
#' first. The meta values are step functions: they start at one, stay
#' constant while a study collects its data, and jump when the study reports.
#' The width of each plateau is thus the sample size of the study that
#' reports at its end. The e-values of the single studies are shown as
#' squares at the place where they report. This function also plots the
#' result of \code{\link{saviNma}()}.
#'
#' The solid horizontal line is the threshold of the meta-analysis,
#' 1/alphaMeta for the e-value and alphaRelevanceMeta for the e-relevance
#' value. The dotted line is the threshold of a single study, 1/alpha and
#' alphaRelevance, which is only shown if it differs from that of the
#' meta-analysis.
#'
#' The colour shows the outcome, not which quantity it is. A meta path, or
#' the square of a study, that does not reach its threshold is green. An
#' e-value that reaches its threshold is blue, and an e-relevance value that
#' falls to its threshold is yellow. The first time the meta path reaches its
#' threshold is marked with a larger square. Only an e-value that is large,
#' and an e-relevance value that is small lead to a conclusion. Hence, a
#' large e-relevance value, and a small e-value are not emphasised, and their
#' panels have no threshold on that side. The shaded region is the region in
#' which the meta-analysis leads to a conclusion.
#'
#' The plot is drawn by the code that also draws
#' \code{\link{plot.saviIpdMa}()}, and its look is set by
#' \code{\link{saviMetaPlotStyle}()}.
#'
#' The studies are plotted in the order in which they were given. The order
#' affects the path, but not where it ends.
#'
#' If no sample sizes are available (measure "GEN" without them) the
#' effective sample sizes \code{sigma^2/vi} are used as widths instead.
#'
#' @param x an object of class "saviMa".
#' @param type "both" (default), "eValue" or "eRelevance". With a relevance
#' test "both" yields two panels.
#' @param main,xlab,ylab,xlim the usual plot arguments.
#' @param ylim vector of length 2 specifying the range of the vertical axis.
#' For the evidence it is in terms of the e-values, and with two panels it is
#' used for both.
#' @param log a character string as in \code{\link[graphics]{plot.default}()}:
#' "y" (default) if the vertical axis is to be logarithmic, "x" if the
#' horizontal axis is to be logarithmic, "xy" or "yx" if both are, and "" if
#' neither is. Not used for the confidence sequence.
#' @param lwd,cex,pch line width, text size, and point symbol of the studies.
#' @param overColour,overColourBorder,underColour,underColourBorder,continueColour,continueColourBorder
#' colours, see \code{\link{saviMetaPlotStyle}()}. Default \code{NULL} takes
#' them from the style.
#' @param style a list obtained from \code{\link{saviMetaPlotStyle}()}.
#' Default \code{NULL} uses \code{getOption("safestats.metaPlotStyle")}, and
#' if that is not set the default style.
#' @param wantStudies logical, if \code{TRUE} the study values are shown as
#' points.
#' @param wantStudyThresholds logical, if \code{TRUE} (default) then the
#' threshold of a single study is shown as a dotted line, if it differs from
#' that of the meta-analysis.
#' @param wantRegions logical, if \code{TRUE} (default) then the region in
#' which the meta-analysis leads to a conclusion is shaded.
#' @param wantLegend logical, if \code{TRUE} (default) then the meta e-value
#' (meta e-relevance value) and whether its threshold was reached at any time
#' are shown above each panel.
#' @param wantConfSeqPlot logical, if \code{TRUE} the confidence sequence is
#' plotted instead of the evidence, as in \code{plot.saviTest}: after each
#' study the interval of effects that the meta e-value of the studies so far
#' does not reject, with the null value as a dashed line and the estimates
#' of the studies as points. Only for the measures "GEN", "ZCOR" and "PR".
#' @param h0Colour colour of the line at the null value in the confidence
#' sequence plot.
#' @param wantStudyLabels logical, if \code{TRUE} the studies are labelled
#' at the top of the plot.
#' @param legendAdj no longer used.
#' @param legendCexFactor numeric, size of the legend relative to cex.
#' @param ... further arguments passed to \code{plot}.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
#'                          relevanceTest=TRUE)
#' res <- saviMa(yi=c(0.25, 0.42, 0.02, 0.24, 0.33),
#'               vi=c(0.020, 0.030, 0.025, 0.015, 0.020),
#'               n1i=c(100, 70, 80, 130, 100), n2i=c(100, 65, 80, 135, 100),
#'               designObj=designObj)
#' plot(res)
#' plot(res, type="eValue")
#'
#' # The confidence sequence
#' plot(res, wantConfSeqPlot=TRUE)
plot.saviMa <- function(x, type=c("both", "eValue", "eRelevance"),
                        main="", xlab=NULL, ylab=NULL,
                        xlim=NULL, ylim=NULL, log="y",
                        lwd=2, cex=1.3, pch=15,
                        overColour=NULL, overColourBorder=NULL,
                        underColour=NULL, underColourBorder=NULL,
                        continueColour=NULL, continueColourBorder=NULL,
                        style=NULL,
                        wantStudies=TRUE, wantStudyLabels=TRUE,
                        wantStudyThresholds=TRUE, wantRegions=TRUE,
                        wantLegend=TRUE,
                        legendAdj=NULL, legendCexFactor=0.85,
                        wantConfSeqPlot=FALSE, h0Colour="darkgrey", ...) {
  type <- match.arg(type)

  settings <- x[["settings"]]
  studies <- x[["studies"]]
  relevanceTest <- isTRUE(settings[["relevanceTest"]])

  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  if (isTRUE(wantConfSeqPlot)) {
    plotSaviMaConfSeq(x, "main"=main, "xlab"=xlab, "ylab"=ylab,
                      "xlim"=xlim, "ylim"=ylim, "lwd"=lwd, "cex"=cex, "pch"=pch,
                      "col"=style[["overColour"]],
                      "border"=style[["overColourBorder"]],
                      "h0Colour"=h0Colour, "wantStudies"=wantStudies,
                      "wantStudyLabels"=wantStudyLabels,
                      "legendCexFactor"=legendCexFactor, ...)
    return(invisible(NULL))
  }

  if (type=="eRelevance" && !relevanceTest) {
    warning("Can't plot. No relevance test was run.")
    return(invisible(NULL))
  }

  checkSaviMetaPlotLog(log)

  wantE <- type %in% c("both", "eValue")
  wantRelevance <- relevanceTest && type %in% c("both", "eRelevance") &&
    !is.null(studies[["logMetaERelevance"]])

  k <- nrow(studies)

  ## Horizontal axis: cumulative sample size ----
  #
  widths <- studies[["nSamples"]]

  if (is.null(widths) || anyNA(widths)) {
    widths <- studies[["nEff"]]

    if (is.null(xlab))
      xlab <- "Effective sample size"
  }

  cumN <- cumsum(widths)

  labels <- rownames(studies)

  topLabels <- if (isTRUE(wantStudyLabels)) {
    list("at"=cumN, "labels"=labels,
         "rotate"=k > 6 || max(nchar(labels)) > 9)
  } else {
    NULL
  }

  ## Panels ----
  #
  # A meta path stays where it is while a study collects its data, and jumps
  # at the cumulative sample size at which the study reports. A study is a
  # point at that place.
  #
  makePanel <- function(studyValues, logMetaValues, ...) {
    units <- lapply(seq_len(k), function(i) {
      list("name"=labels[i], "x"=cumN[i],
           "y"=if (is.null(studyValues)) NA_real_ else
             logEToPlotValue(log(studyValues[i])))
    })

    list("metaX"=cumN, "metaY"=logEToPlotValue(logMetaValues),
         "units"=units, "unitType"="points", "unitWord"="study", ...)
  }

  panels <- list()

  if (wantE)
    panels[["eValue"]] <- makePanel(
      studies[["eValue"]], studies[["logMetaE"]],
      "metaThreshold"=1/settings[["alphaMeta"]],
      "unitThreshold"=if (is.null(settings[["alpha"]])) NULL else
        1/settings[["alpha"]],
      "upper"=TRUE, "metaValue"=exp(x[["logMetaE"]]),
      "ylab"="e-value", "metaName"="Meta e-value",
      "thresholdName"="1/alphaMeta", "conclusionLabel"="reject the null")

  if (wantRelevance)
    panels[["eRelevance"]] <- makePanel(
      studies[["eRelevance"]], studies[["logMetaERelevance"]],
      "metaThreshold"=settings[["alphaRelevanceMeta"]],
      "unitThreshold"=settings[["alphaRelevance"]],
      "upper"=FALSE, "metaValue"=exp(x[["logMetaERelevance"]]),
      "ylab"="e-relevance", "metaName"="Meta e-relevance",
      "thresholdName"="alphaRelevanceMeta", "conclusionLabel"="not relevant")

  plotSaviMetaPanels(
    panels, "xEnd"=cumN[k], "log"=log, "main"=main, "xlab"=xlab,
    "ylab"=ylab, "xlim"=xlim, "ylim"=ylim, "lwd"=lwd, "cex"=cex, "pch"=pch,
    "style"=style,
    "unitDisplay"=if (isTRUE(wantStudies)) "lines" else "none",
    "wantUnitThresholds"=wantStudyThresholds, "wantUnitLabels"=FALSE,
    "wantRegions"=wantRegions, "wantLegend"=wantLegend,
    "legendCexFactor"=legendCexFactor,
    "verticalLines"=cumN, "topLabels"=topLabels, ...)

  invisible(NULL)
}

#' Anytime-Valid Confidence Interval of a Savi Meta-Analysis of T-Tests
#'
#' Helper function of \code{\link{saviMa}} for the t-test measures. The
#' interval is for the standardised effect size delta, and consists of the
#' values delta0 for which the meta e-value of the null "the effect size is
#' delta0 in all studies" is smaller than \code{1/(1-ciValue)}.
#'
#' The t-statistic of study i has a noncentral t-distribution with nu_i
#' degrees of freedom and noncentrality \code{delta*sqrt(nEff_i)}, whatever
#' the standard deviation of that study. With LR_i(delta) the ratio of its
#' density at delta to that at zero, the meta e-value against delta0 is
#' \deqn{E(\delta_0) = E(0) / \prod_i LR_i(\delta_0),}
#' where E(0) is the meta e-value against no effect: the product of the
#' study e-values, or the common-effect e-value. Both are averages of
#' \eqn{\prod_i LR_i} over a prior, so that E(delta0) is the likelihood of
#' the t-statistics under that prior divided by their likelihood at delta0,
#' which is an e-value if delta0 is the effect size of all studies.
#'
#' For the product the set can be empty: if the studies contradict each
#' other, every value of a common effect size is rejected. The result is
#' then \code{c(NA, NA)}. For the common-effect e-value it is never empty.
#'
#' @param studies the studies data frame made by \code{saviMa}, with the
#' columns ti, nu and nEff.
#' @param logMetaE numeric, the log of the meta e-value of these studies
#' against no effect.
#' @param ciValue numeric in (0, 1), the confidence level.
#' @param logThreshold numeric, the log of the threshold of the e-values, by
#' default that of ciValue. \code{saviMa} gives \code{-log(alphaMeta)} for
#' its default ciValue, which is exact for a very small alphaMeta.
#' @param nuMin studies with at most this many degrees of freedom are
#' skipped, as in the meta e-value.
#'
#' @return numeric vector of length two, the lower and upper bound;
#' \code{c(-Inf, Inf)} if no study can be used, \code{c(NA, NA)} if the set
#' is empty.
#'
#' @examples
#' # Not exported; saviMa() calls it with ciScale="standardised"
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' res <- saviMa(measure="MD", m1i=c(5.3, 5.1, 5.6), m2i=c(4.9, 4.8, 5.0),
#'               sd1i=c(1, 2.1, 0.7), sd2i=c(1, 2.1, 0.7),
#'               n1i=c(30, 45, 25), n2i=c(30, 40, 25), designObj=designObj,
#'               ciValue=0.95, ciScale="standardised")
#' res$confSeq
#'
#' # The same by the helper itself
#' safestats:::computeSaviMaConfIntT(res$studies, logMetaE=res$logMetaE,
#'                                   ciValue=0.95)
#' @keywords internal
#' @noRd
computeSaviMaConfIntT <- function(studies, logMetaE, ciValue=0.95, nuMin=3,
                                  logThreshold=-log(1-ciValue)) {
  usable <- is.finite(studies[["nu"]]) & studies[["nu"]] > nuMin &
    is.finite(studies[["ti"]]) & is.finite(studies[["nEff"]]) &
    studies[["nEff"]] > 0

  if (!any(usable) || !is.finite(logMetaE))
    return(c(-Inf, Inf))

  tStats <- studies[["ti"]][usable]
  nus <- studies[["nu"]][usable]
  rootNEffs <- sqrt(studies[["nEff"]][usable])
  threshold <- logThreshold

  ## Log meta e-value of the null delta0, minus the threshold ----
  #
  target <- function(delta0) {
    logE <- logMetaE-sum(computeLogNoncentralTRatio(tStats, nus, rootNEffs*delta0))

    # Note: Kept finite for the root finder
    max(min(unname(logE), 1e300), -1e300)-threshold
  }

  ## A value inside the set: where the likelihood at delta0 is largest ----
  #
  effects <- tStats/rootNEffs
  centre <- sum(rootNEffs^2*effects)/sum(rootNEffs^2)

  if (diff(range(effects)) > 0) {
    # Note: A grid first, as the likelihood need not have a single top
    grid <- sort(unique(c(centre, effects,
                          seq(min(effects), max(effects), length.out=41))))
    best <- which.min(vapply(grid, target, numeric(1)))
    neighbours <- grid[c(max(best-1, 1), min(best+1, length(grid)))]

    centre <- stats::optimize(target, neighbours)[["minimum"]]

    if (target(grid[best]) < target(centre))
      centre <- grid[best]
  }

  if (target(centre) >= 0)
    return(c(NA_real_, NA_real_))

  # Searches from the centre in the given direction for the value at which
  # the target becomes positive
  findBound <- function(direction) {
    step <- 1/sqrt(sum(rootNEffs^2))

    for (iteration in seq_len(60)) {
      outside <- centre+direction*step

      if (target(outside) > 0)
        return(stats::uniroot(target, sort(c(centre, outside)),
                              tol=1e-10*max(1, abs(centre)))[["root"]])

      step <- 2*step
    }

    direction*Inf
  }

  c(findBound(-1), findBound(1))
}

#' Helper function: Running log meta e-values of t-tests with the two-sided prior
#'
#' Helper function of \code{\link{saviMa}} for the confidence sequence of
#' the standardised effect size of a one-sided design. The confidence
#' sequence is based on the two-sided version of the prior of the design,
#' and needs the log meta e-value against no effect with that prior, after
#' each study.
#'
#' @inheritParams computeSaviMaConfInt
#' @param studies the studies data frame made by \code{saviMa}, with the
#' columns ti, nu and nEff.
#' @param nuMin studies with at most this many degrees of freedom carry no
#' evidence, as in the meta e-value.
#' @param alternative the alternative of the design.
#' @param logMetaEPath the running log meta e-values of the one-sided design
#' for \code{method="CE"}. If given, only the other side is computed.
#'
#' @return numeric vector, the log meta e-value after each study.
#' @keywords internal
#' @noRd
computeSaviMaLogMetaETwoSidedPath <- function(studies, method="product",
                                              parameter, eType, nuMin=3,
                                              alternative="twoSided",
                                              logMetaEPath=NULL) {
  k <- nrow(studies)

  if (method=="CE") {
    ceEType <- if (is.null(eType)) "eGauss" else eType
    computeSide <- function(i, side) computeSaviMaCommonEffect(
      studies[seq_len(i), , drop=FALSE], "analysisType"="t",
      "parameter"=parameter, "eType"=ceEType, "alternative"=side,
      "nuMin"=nuMin)

    if (alternative=="twoSided" || is.null(logMetaEPath))
      return(vapply(seq_len(k), computeSide, numeric(1), "side"="twoSided"))

    # Note: The two-sided prior is the equal mixture of the two one-sided
    # priors, so that the two-sided common-effect e-value is the mean of the
    # two one-sided ones. That of the side of the design is known already,
    # only the other side is computed
    otherSide <- if (alternative=="greater") "less" else "greater"
    logOther <- vapply(seq_len(k), computeSide, numeric(1), "side"=otherSide)
    logTop <- pmax(logMetaEPath, logOther)

    return(logTop+log((exp(logMetaEPath-logTop)+exp(logOther-logTop))/2))
  }

  usable <- is.finite(studies[["nu"]]) & studies[["nu"]] > nuMin &
    is.finite(studies[["ti"]]) & is.finite(studies[["nEff"]]) &
    studies[["nEff"]] > 0

  logEs <- vapply(seq_len(k), function(i) {
    if (!usable[i])
      return(0)

    log(saviTTestStatNEffNu(
      "t"=studies[["ti"]][i], "nEff"=studies[["nEff"]][i],
      "nu"=studies[["nu"]][i], "parameter"=parameter,
      "alternative"="twoSided", "paired"=FALSE, "tDensity"=FALSE,
      "nuMin"=nuMin, "eType"=eType)[["eValue"]])
  }, numeric(1))

  cumsum(unname(logEs))
}

#' Helper function: The level of the confidence sequence of a savi meta-analysis as text
#'
#' Gives, for instance, "95 percent confidence sequence". If the level is
#' the default 1-alphaMeta and alphaMeta is so small that the percentage
#' rounds to 100, the level is written as it is defined, for instance
#' "Confidence sequence of level 1 - 1e-40".
#'
#' @param settings the settings of a saviMa object.
#' @param label character, the text after the percentage.
#'
#' @return character.
#' @keywords internal
#' @noRd
formatSaviMaCiLevel <- function(settings, label=" percent confidence sequence") {
  percentage <- format(100*settings[["ciValue"]])

  if (isTRUE(settings[["hasDefaultCiValue"]]) && percentage=="100")
    return(paste0("Confidence sequence of level 1 - ",
                  format(settings[["alphaMeta"]])))

  paste0(percentage, label)
}

#' Helper function: Confidence interval of a savi meta-analysis of t-tests for the mean (difference)
#'
#' Helper function of \code{\link{saviMa}} for the t-test measures with
#' \code{ciScale="meanDifference"}. The interval is for the mean (difference)
#' mu, and consists of the values mu0 for which the meta e-value of the null
#' "the mean (difference) is mu0 in all studies" is smaller than
#' \code{1/(1-ciValue)}.
#'
#' As in a classical t-test, the null value is subtracted: the t-statistic
#' \code{(yi-mu0)/sqrt(vi)} of study i has a central t-distribution if mu0
#' is its mean (difference), whatever its standard deviation. The meta
#' e-value of these t-statistics, the product of the study e-values or the
#' common-effect e-value, is therefore an e-value for that null.
#'
#' The values that are not rejected need not form an interval if the
#' studies contradict each other. The result is the smallest interval that
#' contains those found on a grid between the smallest and the largest
#' study estimate. If every value is rejected, the result is
#' \code{c(NA, NA)}.
#'
#' @inheritParams computeSaviMaConfInt
#' @param studies the studies data frame made by \code{saviMa}, with the
#' columns yi, vi, nu and nEff.
#' @param nuMin studies with at most this many degrees of freedom are
#' skipped, as in the meta e-value.
#'
#' @return numeric vector of length two, the lower and upper bound;
#' \code{c(-Inf, Inf)} if no study can be used, \code{c(NA, NA)} if the set
#' is empty.
#'
#' @examples
#' # Not exported; saviMa() calls it with ciScale="meanDifference", the
#' # default for the t-test measures
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#' res <- saviMa(measure="MD", m1i=c(5.3, 5.1, 5.6), m2i=c(4.9, 4.8, 5.0),
#'               sd1i=c(1, 2.1, 0.7), sd2i=c(1, 2.1, 0.7),
#'               n1i=c(30, 45, 25), n2i=c(30, 40, 25), designObj=designObj,
#'               ciValue=0.95)
#' res$confSeq
#'
#' # The same by the helper itself
#' safestats:::computeSaviMaConfIntMeanDiff(
#'   res$studies, method="product", parameter=designObj$parameter,
#'   eType=designObj$eType, alternative="twoSided", ciValue=0.95)
#'
#' # One study: the interval of the t-test itself
#' resOne <- saviMa(measure="MN", mi=0.6, sdi=1.3, ni=30,
#'                  designObj=designSaviT(deltaMin=0.5, testType="oneSample"),
#'                  ciValue=0.95)
#' resOne$confSeq
#' @keywords internal
#' @noRd
computeSaviMaConfIntMeanDiff <- function(studies, method="product", parameter,
                                         eType, alternative="twoSided",
                                         ciValue=0.95, nuMin=3,
                                         logThreshold=-log(1-ciValue)) {
  usable <- is.finite(studies[["nu"]]) & studies[["nu"]] > nuMin &
    is.finite(studies[["yi"]]) & is.finite(studies[["vi"]]) &
    studies[["vi"]] > 0 & is.finite(studies[["nEff"]]) & studies[["nEff"]] > 0

  if (!any(usable))
    return(c(-Inf, Inf))

  estimates <- studies[["yi"]][usable]
  standardErrors <- sqrt(studies[["vi"]][usable])
  nus <- studies[["nu"]][usable]
  nEffs <- studies[["nEff"]][usable]
  threshold <- logThreshold

  ## Log meta e-value of the null mu0, minus the threshold ----
  #
  if (method=="product") {
    logE <- function(mu0) sum(vapply(seq_along(estimates), function(j)
      log(saviTTestStatNEffNu(
        "t"=(estimates[j]-mu0)/standardErrors[j], "nEff"=nEffs[j],
        "nu"=nus[j], "parameter"=parameter, "alternative"=alternative,
        "paired"=FALSE, "tDensity"=FALSE, "nuMin"=nuMin,
        "eType"=eType)[["eValue"]]), numeric(1)))
  } else {
    shifted <- studies[usable, , drop=FALSE]

    logE <- function(mu0) {
      shifted[["ti"]] <- (estimates-mu0)/standardErrors

      computeSaviMaCommonEffect(
        shifted, "analysisType"="t", "parameter"=parameter,
        "eType"=if (is.null(eType)) "eGauss" else eType,
        "alternative"=alternative, "nuMin"=nuMin)
    }
  }

  target <- function(mu0) {
    value <- suppressWarnings(unname(logE(mu0)))

    # Note: Kept finite for the root finder
    if (is.na(value))
      value <- Inf

    max(min(value, 1e300), -1e300)-threshold
  }

  lowest <- min(estimates)
  highest <- max(estimates)
  firstStep <- stats::median(standardErrors)
  # Note: Coarser for the common-effect e-value, which takes long
  tolerance <- if (method=="product") 1e-8*firstStep else 1e-5*firstStep

  # From a value that is not rejected outwards to where the target becomes
  # positive
  findOutward <- function(start, direction) {
    step <- firstStep

    for (iteration in seq_len(60)) {
      outside <- start+direction*step

      if (target(outside) > 0)
        return(stats::uniroot(target, sort(c(start, outside)),
                              tol=tolerance)[["root"]])

      step <- 2*step
    }

    direction*Inf
  }

  ## One-sided: the e-values go one way in mu0 ----
  #
  # For "greater" a large mu0 makes every t-statistic negative, and is not
  # rejected: the interval is unbounded above. For "less" the other way.
  #
  if (alternative != "twoSided") {
    direction <- if (alternative=="greater") -1 else 1
    start <- if (alternative=="greater") highest else lowest
    step <- firstStep

    for (iteration in seq_len(60)) {
      if (target(start) < 0)
        break

      start <- start-direction*step
      step <- 2*step
    }

    if (target(start) >= 0)
      return(c(NA_real_, NA_real_))

    bound <- findOutward(start, direction)

    return(if (alternative=="greater") c(bound, Inf) else c(-Inf, bound))
  }

  ## Two-sided: a grid between the study estimates ----
  #
  # Outside the range of the study estimates every study e-value grows with
  # the distance, so that the set ends there or continues as an interval.
  # Between them there can be more than one stretch.
  #
  grid <- if (highest > lowest) {
    # Note: Fewer points for the common-effect e-value, which takes long
    if (method=="product")
      sort(unique(c(estimates, seq(lowest, highest, length.out=41)))) else
        seq(lowest, highest, length.out=11)
  } else {
    lowest
  }

  values <- vapply(grid, target, numeric(1))
  inside <- which(values < 0)

  if (length(inside)==0) {
    if (length(grid)==1)
      return(c(NA_real_, NA_real_))

    best <- which.min(values)
    neighbours <- grid[c(max(best-1, 1), min(best+1, length(grid)))]
    peak <- stats::optimize(target, neighbours, tol=tolerance)

    if (peak[["objective"]] >= 0)
      return(c(NA_real_, NA_real_))

    return(c(
      stats::uniroot(target, c(neighbours[1], peak[["minimum"]]),
                     tol=tolerance)[["root"]],
      stats::uniroot(target, c(peak[["minimum"]], neighbours[2]),
                     tol=tolerance)[["root"]]))
  }

  first <- min(inside)
  last <- max(inside)

  lower <- if (first==1) findOutward(grid[1], -1) else
    stats::uniroot(target, grid[c(first-1, first)], tol=tolerance)[["root"]]
  upper <- if (last==length(grid)) findOutward(grid[last], 1) else
    stats::uniroot(target, grid[c(last, last+1)], tol=tolerance)[["root"]]

  c(lower, upper)
}

#' Confidence Sequence Plot of a Savi Meta-Analysis
#'
#' Helper function of \code{\link{plot.saviMa}} for
#' \code{wantConfSeqPlot=TRUE}.
#'
#' @inheritParams plot.saviMa
#' @param col,border colours of the confidence sequence and its border.
#'
#' @return No returned value, called for side effects.
#' @keywords internal
plotSaviMaConfSeq <- function(x, main="", xlab=NULL, ylab=NULL, xlim=NULL,
                              ylim=NULL, lwd=2, cex=1.3, pch=15,
                              col="#8FC6E3", border="#1F78B4E6",
                              h0Colour="darkgrey", wantStudies=TRUE,
                              wantStudyLabels=TRUE, legendCexFactor=0.85, ...) {
  settings <- x[["settings"]]
  studies <- x[["studies"]]
  measure <- settings[["measure"]]

  if (is.null(x[["confSeq"]])) {
    warning("Can't plot. Confidence sequences are only available for the ",
            'measures "GEN", "ZCOR", "PR", "MD" and "MN", and need a ciValue.')
    return(invisible(NULL))
  }

  k <- nrow(studies)
  lower <- studies[["ciLower"]]
  upper <- studies[["ciUpper"]]
  h0 <- settings[["h0"]]
  isStandardised <- identical(settings[["analysisType"]], "t") &&
    identical(settings[["ciScale"]], "standardised")

  # Note: With ciScale="standardised" the sequence is for the standardised
  # effect size, which is zero under the null. The studies are then shown
  # by their standardised effect size as well
  studyEffects <- studies[["yi"]]

  if (isStandardised) {
    h0 <- 0
    studyEffects <- ifelse(studies[["nEff"]] > 0,
                           studies[["ti"]]/sqrt(studies[["nEff"]]), NA_real_)
  }

  ## Horizontal axis: cumulative sample size ----
  #
  widths <- studies[["nSamples"]]

  if (anyNA(widths)) {
    widths <- studies[["nEff"]]

    if (is.null(xlab))
      xlab <- "Effective sample size"
  }

  if (is.null(xlab))
    xlab <- "Number of participants"

  cumN <- cumsum(widths)

  # Note: Some room to the right, as the last interval starts at the end
  xEnd <- cumN[k]+0.08*cumN[k]

  if (is.null(xlim))
    xlim <- c(0, xEnd)

  ## Vertical axis ----
  #
  finiteBounds <- c(lower, upper)[is.finite(c(lower, upper))]

  if (is.null(ylim)) {
    ylim <- range(c(finiteBounds, h0, if (wantStudies) studyEffects),
                  na.rm=TRUE)
    ylim <- ylim + c(-1, 1)*0.06*diff(ylim)
  }

  # Infinite bounds of one-sided intervals run off the plot
  lower[is.infinite(lower)] <- ylim[1]-diff(ylim)
  upper[is.infinite(upper)] <- ylim[2]+diff(ylim)

  if (is.null(ylab))
    ylab <- if (isStandardised) "Standardised effect size" else
      switch(measure, "ZCOR"="Fisher's z", "PR"="Proportion",
             if (settings[["testType"]]=="oneSample") "Mean" else
               "Mean difference")

  oldPar <- setSafeStatsPlotOptionsAndReturnOldOnes()
  on.exit(graphics::par(oldPar))

  labels <- rownames(studies)
  rotateLabels <- k > 6 || max(nchar(labels)) > 9

  if (wantStudyLabels && rotateLabels) {
    labelWidth <- max(graphics::strwidth(labels, units="inches", cex=0.75*cex))
    someMai <- graphics::par("mai")
    someMai[3] <- max(someMai[3], labelWidth+0.5)
    graphics::par(mai=someMai)
  }

  graphics::plot(NULL, xlim=xlim, ylim=ylim, xlab="", ylab="", main="",
                 cex.axis=cex, ...)
  graphics::mtext(ylab, side=2, line=4, las=0, cex=cex, font=2)
  graphics::mtext(xlab, side=1, line=2.5, cex=cex, font=2)
  graphics::abline(v=cumN, col="grey90")

  if (wantStudyLabels)
    graphics::axis(3, at=cumN, labels=labels, las=if (rotateLabels) 2 else 1,
                   cex.axis=0.75*cex, tick=FALSE, line=-0.8)

  if (nzchar(main))
    graphics::title(main=main, cex.main=cex,
                    line=if (wantStudyLabels) graphics::par("mar")[3]-1.5 else 1)

  ## Confidence sequence ----
  #
  # The interval after study i holds from where that study reports until
  # the next one does. Before the first study everything is possible.
  #
  xLeft <- cumN
  xRight <- c(cumN[-1], xEnd)

  for (i in seq_len(k)) {
    if (is.na(lower[i]))
      next()

    graphics::rect(xLeft[i], lower[i], xRight[i], upper[i], col=col, border=NA)
  }

  drawBound <- function(bound) {
    ok <- !is.na(bound)

    if (any(ok))
      graphics::lines(c(rbind(xLeft, xRight))[rep(ok, each=2)],
                      rep(bound[ok], each=2), col=border, lwd=lwd)
  }

  drawBound(lower)
  drawBound(upper)

  graphics::lines(c(0, xEnd), c(h0, h0), lwd=lwd, lty=2, col=h0Colour)

  if (wantStudies)
    graphics::points(cumN, studyEffects, pch=pch, col=border, cex=0.8*cex)

  confSeq <- x[["confSeq"]]
  someFormat <- function(value) format(value, digits=3)

  graphics::mtext(
    paste0(formatSaviMaCiLevel(settings, "% confidence sequence"), ": ",
           if (anyNA(confSeq)) "empty" else
             paste0("[", someFormat(confSeq[1]), ", ", someFormat(confSeq[2]), "]")),
    col=border, side=1, line=4, cex=cex*legendCexFactor)

  invisible(NULL)
}
