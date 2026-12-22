# Network meta-analysis with e-values
#
# Each study compares two or more of K treatments. A study reports per arm
# an estimate with a known variance, and has its own unknown level. This is
# the one-way analysis of variance with known variances and with study as a
# nuisance factor, for which the Gaussian mixture e-value is available in
# closed form.
#
# Needed from the rest of the package: designSaviAnova() for the design, and
# plot.saviMa() from saviMa.R, which also plots objects of class "saviNma".

#' Helper functions: Check the input of saviNma
#'
#' The checks of \code{\link{saviNma}}, apart from its computations.
#' \code{checkSaviNmaSettings} checks the design object and the levels, and
#' \code{checkSaviNmaData} checks the data once these are read from the
#' arguments or the data frame: the format (arm-based or contrast-based),
#' the lengths, the reference, the number of treatments, and per study that
#' it has at least two different arms. Problems are signalled as errors of
#' class "saviInputError".
#'
#' @inheritParams saviNma
#' @param y,v,se numeric vectors, the estimates, their variances and
#' (instead of the variances) their standard errors.
#' @param arms the treatment per row (arm-based format).
#' @param arms1,arms2 the two treatments per row (contrast-based format).
#' @param studyVec the study per row.
#' @param n the sample size per row, or \code{NULL}.
#'
#' @return \code{checkSaviNmaSettings} returns the parameter g of the design
#' object. \code{checkSaviNmaData} returns a list with v, studyVec,
#' reference, nRows, contrastBased, treatLevels (the reference first), good
#' (the rows that are used), K, studyLabels and nStudies.
#' @export
#'
#' @examples
#' checked <- checkSaviNmaData(
#'   y=c(0, 0.3, 0, 0.5), v=rep(0.02, 4), arms=c("A", "B", "A", "C"),
#'   studyVec=c(1, 1, 2, 2), reference="A")
#' checked$treatLevels
checkSaviNmaData <- function(y, v=NULL, se=NULL, arms=NULL, arms1=NULL,
                             arms2=NULL, studyVec=NULL, n=NULL,
                             reference=NULL, designObj=NULL) {
  if (is.null(v) && !is.null(se))
    v <- se^2

  if (is.null(y) || is.null(v))
    saviStop("Please provide yi and vi (or sei).")

  nRows <- length(y)

  if (length(v) != nRows)
    saviStop("yi and vi are not of the same length.")

  contrastBased <- !is.null(arms1) || !is.null(arms2)

  if (contrastBased) {
    if (is.null(arms1) || is.null(arms2) || !is.null(arms))
      saviStop("Please provide either treat (arm-based), or treat1 and treat2 ",
           "(contrast-based).")

    if (is.null(studyVec))
      studyVec <- paste("Study", seq_len(nRows))

    if (anyDuplicated(studyVec))
      saviStop("The contrast-based format allows one row per study. Use the ",
           "arm-based format for studies with more than two arms.")

    treatValues <- c(as.character(arms1), as.character(arms2))
    treatLevels <- if (is.factor(arms1)) union(levels(arms1), treatValues) else
      sort(unique(treatValues))
  } else {
    if (is.null(arms) || is.null(studyVec))
      saviStop("The arm-based format needs treat and study.")

    treatLevels <- if (is.factor(arms)) levels(droplevels(arms)) else
      sort(unique(as.character(arms)))
  }

  for (someVar in list(arms, arms1, arms2, studyVec, n)) {
    if (!is.null(someVar) && length(someVar) != nRows)
      saviStop("The variables are not all of the same length as yi.")
  }

  ## Filter: rows that can't be used ----
  #
  good <- is.finite(y) & is.finite(v) & v > 0 & !is.na(studyVec)
  good <- good & if (contrastBased) !is.na(arms1) & !is.na(arms2) else !is.na(arms)

  if (!all(good))
    warning(sum(!good), " rows with missing or non-positive values omitted.")

  ## Treatments ----
  #
  treatLevels <- as.character(treatLevels)

  if (!is.null(reference)) {
    reference <- as.character(reference)

    if (!(reference %in% treatLevels))
      saviStop("The reference is not one of the treatments.")

    treatLevels <- c(reference, setdiff(treatLevels, reference))
  }

  K <- length(treatLevels)

  if (K < 2)
    saviStop("At least two treatments are needed.")

  if (!is.null(designObj[["K"]]) && designObj[["K"]] != K)
    warning("The designObj is made for ", designObj[["K"]],
            " groups, but there are ", K, " treatments.")

  studyLabels <- unique(as.character(studyVec[good]))
  nStudies <- length(studyLabels)

  # Per study: at least two arms with different treatments
  for (i in seq_len(nStudies)) {
    rows <- which(good & as.character(studyVec)==studyLabels[i])

    if (contrastBased) {
      someTreat <- c(as.character(arms1[rows]), as.character(arms2[rows]))

      if (someTreat[1]==someTreat[2])
        saviStop("Study ", studyLabels[i], " compares a treatment with itself.")
    } else {
      someTreat <- as.character(arms[rows])

      if (length(rows) < 2)
        saviStop("Study ", studyLabels[i], " has one arm. A study needs at least ",
                 "two arms; otherwise use subset to leave it out.")

      if (anyDuplicated(someTreat))
        saviStop("Study ", studyLabels[i], " has two arms with the same ",
                 "treatment. Please combine them first.")
    }
  }

  result <- list("v"=v, "studyVec"=studyVec, "reference"=reference,
                 "nRows"=nRows, "contrastBased"=contrastBased,
                 "treatLevels"=treatLevels, "good"=good, "K"=K,
                 "studyLabels"=studyLabels, "nStudies"=nStudies)
  return(result)
}

#' @rdname checkSaviNmaData
#' @export
checkSaviNmaSettings <- function(designObj=NULL, alphaMeta=0.05,
                                 ciValue=1-alphaMeta, sigma=1) {
  if (is.null(designObj))
    saviStop("Please provide a designObj, made with ",
             "designSaviAnova(..., sigmaKnown=TRUE).")

  checkSaviInput(alphaMeta > 0, alphaMeta < 1, ciValue > 0, ciValue < 1, sigma > 0)

  g <- unname(designObj[["parameter"]])

  if (is.null(g) || !is.numeric(g) || length(g) != 1 || g <= 0)
    saviStop("The designObj should have a single positive parameter g.")

  if (!identical(designObj[["testType"]], "oneWay"))
    warning("The designObj is not made with designSaviAnova().")

  return(g)
}

#' Savi Network Meta-Analysis Based on Summary Statistics
#'
#' Tests whether all treatments in a network of studies have the same effect,
#' and estimates the differences between the treatments. Each study compares
#' two or more of the treatments, and reports per arm an estimate with a
#' (known) sampling variance. Treatments that are never compared within one
#' study are compared indirectly, through the treatments they share with
#' other studies.
#'
#' @section Model:
#' The estimate of arm a in study i is normal with mean
#' \code{level_i + effect_a} and known variance \code{vi}. The level of each
#' study is unknown and not of interest; only differences between arms of the
#' same study are used. The null hypothesis is that all treatments have the
#' same effect.
#'
#' A common effect means that a comparison of two treatments has the same
#' true value in every study that makes it: all studies of A versus B share
#' one difference. It does not mean that A versus B equals A versus C; each
#' treatment has its own effect. Because the treatments have one effect
#' each, the difference of B versus C is the difference of A versus C minus
#' that of A versus B, whether or not a study compares B and C directly
#' (the consistency assumption of network meta-analysis).
#'
#' The network is thus analysed as a one-way analysis of variance with
#' known variances, in which the treatments are the groups, with two
#' extensions: every arm has its own known variance, and every study has
#' its own level, so that a study only contributes the differences between
#' its own arms. For a single study with all treatments and equal variances
#' per observation the e-value below is the Gaussian mixture e-value of the
#' one-way analysis of variance with known standard deviation.
#'
#' The e-value is the Gaussian mixture e-value of this analysis of
#' variance. With delta the vector of effects relative
#' to a reference treatment, the prior is normal with mean zero and
#' covariance \code{g*sigma^2*J}, where J has ones on the diagonal and 1/2
#' elsewhere. With this prior every difference between two treatments has
#' the same prior variance \code{g*sigma^2}, so the result does not depend on
#' which treatment is the reference. The parameter g is taken from the
#' designObj; for a single number deltaMin it is \code{2*deltaMin^2/K},
#' with deltaMin the minimal relevant difference, in units of sigma, of one
#' treatment with all the others, and K the number of treatments, see
#' \code{\link{computeGAnova}}.
#'
#' Write P for the precision matrix of delta and b for the score,
#' \eqn{P = \sum_i L_i' W_i L_i} and \eqn{b = \sum_i L_i' W_i y_i}, where for
#' study i the matrix \eqn{L_i} indicates the treatments of its arms,
#' \eqn{y_i} are its estimates, and
#' \eqn{W_i = diag(w_i) - w_i w_i' / \sum w_i} with \eqn{w_i = 1/v_i} removes
#' the level of the study. Then
#' \deqn{E = |G|^{-1/2} \exp\left(\frac{1}{2} b' G^{-1} S b\right), \quad
#' G = I + S P, \quad S = g \sigma^2 J.}
#' For two treatments this is the common-effect e-value of
#' \code{\link{saviMa}} with eType "eGauss".
#'
#' @section Methods:
#' At a fixed vector of effects delta the likelihood ratio of study i
#' against the null is \eqn{\exp(\delta' b_i - \delta' P_i \delta / 2)},
#' and those of independent studies are multiplied, which adds up the
#' \eqn{b_i} and the \eqn{P_i}. This product over the studies is part of
#' both methods, and it already contains the indirect comparisons: a study
#' of A versus B and one of A versus C together determine the likelihood
#' of every value of B versus C. The methods differ in where the average
#' over the prior is taken.
#' \describe{
#'   \item{"CE"}{(default) First multiply the likelihood ratios of the
#'   studies at one and the same delta, then average once over the prior:
#'   the formula above with P and b added up over the studies. This is the
#'   common-effect, also known as fixed-effect, network meta-analysis: the
#'   estimates are the inverse-variance weighted ones, and studies of the
#'   same comparison, as well as direct and indirect evidence on the same
#'   comparison, are pooled. It is the same as analysing the studies one
#'   after another, with what the earlier studies learned as the prior for
#'   the next.}
#'   \item{"product"}{First average within each study, then multiply: the
#'   product of the e-values of the single studies, each computed from the
#'   formula above with its own \eqn{P_i} and \eqn{b_i}. This is not the
#'   product of likelihood ratios at one fixed delta, which is part of
#'   "CE". It is the same as one average over a prior under which every
#'   study has its own, independent, effects. Nothing is then assumed
#'   about how the studies relate, but two studies of the same comparison
#'   are not pooled, nor are direct and indirect evidence, and each study
#'   pays for learning its own effects. No estimates of the differences
#'   are reported for this method.}
#' }
#' Both are e-values under the null that no treatment differs from another
#' in any study. "CE" gathers more evidence when the studies of a
#' comparison agree, and can lose it when they contradict each other;
#' "product" does not see whether they agree. For a network of two studies of A
#' versus B with z-statistics 2 and 2, equal precision and a prior with
#' g = 1 per study, the meta e-value is 8.31 for "CE" and 3.69 for
#' "product"; for z-statistics 2 and -2 it is 0.58 and 3.69.
#'
#' The two methods can only give the same number, for a suitable prior, if
#' there is nothing to pool: no comparison is made by more than one study
#' and the network has no closed loops. Unlike \code{saviMa} the default is
#' "CE", because pooling the evidence on each comparison is the purpose of
#' a network meta-analysis.
#'
#' @section Estimates and confidence intervals:
#' The estimates are those of the common-effect network meta-analysis,
#' \code{solve(P, b)}, and are available if the network is connected. The
#' confidence intervals are anytime-valid: they are the projections of the
#' set of effect vectors that the e-value does not reject. They hold
#' simultaneously for all differences between treatments, which makes each
#' single interval conservative. For a difference with coefficient vector c
#' the interval is
#' \deqn{c'\hat\delta \pm \sqrt{\left(\log|G| + 2\log(1/\alpha)\right)\,
#' c'\left(P^{-1} + P^{-1} S^{-1} P^{-1}\right)c}.}
#'
#' @section Data:
#' There are two formats.
#' \describe{
#'   \item{arm-based}{One row per arm: \code{yi} the estimate of the arm
#'   (e.g., its mean), \code{vi} its variance (e.g., the squared standard
#'   error of the mean), \code{treat} the treatment and \code{study} the
#'   study. Studies with any number of arms are allowed.}
#'   \item{contrast-based}{One row per study with two arms: \code{yi} the
#'   estimated difference treat1 minus treat2, \code{vi} its variance, and
#'   \code{treat1}, \code{treat2} the two treatments. Studies with more than
#'   two arms need the arm-based format, because their differences are
#'   correlated.}
#' }
#' The variances are treated as known, as is usual in meta-analysis.
#'
#' @param yi vector of estimates, or the name of such a column in
#' \code{data}: per arm, or per comparison of two treatments.
#' @param vi vector of the sampling variances of \code{yi}.
#' @param sei vector of standard errors. Used if \code{vi} is not given.
#' @param treat vector with the treatment of each arm (arm-based format).
#' @param treat1,treat2 vectors with the two treatments of each comparison
#' (contrast-based format); \code{yi} estimates treat1 minus treat2.
#' @param study vector with the study of each row. Optional in the
#' contrast-based format, where each row is a study.
#' @param ni optional vector of sample sizes of the arms (or of the
#' comparisons), only reported and used as widths in the plot.
#' @param data optional data frame that contains the variables above. The
#' columns can have any name: give each argument the column to use, either
#' as a name, \code{yi=estimate}, or as a character string,
#' \code{yi="estimate"}. The string form also works from within a function
#' or a loop. An argument that is not given is taken from the column of
#' data with the name of the argument, if there is one.
#' @param designObj a design object made with \code{\link{designSaviAnova}}
#' with \code{sigmaKnown=TRUE}.
#' @param method "CE" (default) or "product". "FE" (fixed-effect) and "EE"
#' (equal-effects) are other names for "CE".
#' @param sigma positive numeric, the standard deviation of a single
#' observation: the unit in which the deltaMin of the designObj is
#' expressed. Use 1 if \code{yi} are standardised.
#' @param reference the reference treatment for the reported estimates. By
#' default the first level of the treatments. It does not affect the
#' e-values.
#' @param alphaMeta numeric in (0, 1). The meta e-value is compared to
#' 1/alphaMeta.
#' @param ciValue numeric in (0, 1), the level of the confidence intervals.
#'
#' @return An object of class "saviNma" (which inherits from "saviMa", so
#' that \code{\link{plot.saviMa}} applies), a list with
#' \describe{
#'   \item{logMetaE}{log of the meta e-value.}
#'   \item{metaDecision}{1 if the meta e-value is at least 1/alphaMeta, 0
#'   otherwise.}
#'   \item{estimates}{data frame with the estimated effect of each treatment
#'   relative to the reference, its standard error, and its confidence
#'   interval; \code{NULL} if the network is not connected.}
#'   \item{pairwise}{data frame with the same for all pairs of treatments,
#'   and whether the pair is compared directly in at least one study.}
#'   \item{studies}{data frame with one row per study: its treatments,
#'   nArms, eValue, nSamples, nEff, and logMetaE, the log meta e-value of the
#'   studies up to and including that row.}
#'   \item{precision, score}{the matrix P and the vector b.}
#'   \item{settings}{list with the thresholds and the design parameters.}
#' }
#'
#' @seealso \code{\link{generateNmaData}}, \code{\link{saviMa}}
#' @export
#'
#' @examples
#' # The columns of the data can have any name, given as names or as
#' # character strings
#' arms <- data.frame(trial=c("s1", "s1", "s2", "s2", "s3", "s3"),
#'                    drug=c("A", "B", "A", "C", "B", "C"),
#'                    meanChange=c(0.1, 0.6, 0.0, 0.9, 0.5, 1.0),
#'                    variance=rep(0.04, 6))
#' designObjNames <- designSaviAnova(deltaMin=0.5, K=3, sigmaKnown=TRUE)
#'
#' saviNma(yi=meanChange, vi=variance, treat=drug, study=trial, data=arms,
#'         designObj=designObjNames)
#' saviNma(yi="meanChange", vi="variance", treat="drug", study="trial",
#'         data=arms, designObj=designObjNames)
#'
#' # Arm-based: four studies on three treatments, one with three arms
#' dat <- data.frame(
#'   study = c("S1", "S1", "S2", "S2", "S3", "S3", "S4", "S4", "S4"),
#'   treat = c("A", "B", "A", "C", "B", "C", "A", "B", "C"),
#'   yi = c(0.10, 0.45, -0.05, 0.50, 0.30, 0.55, 0.00, 0.25, 0.60),
#'   vi = rep(0.02, 9)
#' )
#'
#' designObj <- designSaviAnova(deltaMin=0.3, K=3, sigmaKnown=TRUE)
#'
#' res <- saviNma(yi, vi, treat=treat, study=study, data=dat,
#'                designObj=designObj)
#' res
#' plot(res)
#'
#' # The product of the study e-values: every study with its own effects,
#' # so that studies of the same comparison are not pooled
#' saviNma(yi, vi, treat=treat, study=study, data=dat, designObj=designObj,
#'         method="product")
#'
#' # Contrast-based: A and C are never compared directly
#' datContrast <- data.frame(
#'   treat1 = c("B", "C", "B", "C"),
#'   treat2 = c("A", "B", "A", "B"),
#'   yi = c(0.35, 0.30, 0.25, 0.20),
#'   vi = c(0.04, 0.04, 0.03, 0.05)
#' )
#'
#' saviNma(yi, vi, treat1=treat1, treat2=treat2, data=datContrast,
#'         designObj=designObj)
saviNma <- function(yi, vi, sei=NULL, treat=NULL, treat1=NULL, treat2=NULL,
                    study=NULL, ni=NULL, data=NULL, designObj,
                    method=c("CE", "product", "FE", "EE"), sigma=1,
                    reference=NULL, alphaMeta=0.05, ciValue=1-alphaMeta) {

  g <- checkSaviNmaSettings(if (missing(designObj)) NULL else designObj,
                            "alphaMeta"=alphaMeta, "ciValue"=ciValue,
                            "sigma"=sigma)

  method <- match.arg(method)

  if (method %in% c("FE", "EE"))
    method <- "CE"



  ## Data: evaluated in data first, as in saviMa ----
  #
  mf <- match.call()
  callerEnv <- parent.frame()

  getVar <- function(name) {
    if (is.null(mf[[name]]))
      return(if (is.data.frame(data)) data[[name]])

    value <- eval(mf[[name]], data, callerEnv)

    # Note: A single character string that is the name of a column of data
    # refers to that column. This allows for calls from within functions
    #
    if (is.character(value) && length(value)==1 && is.data.frame(data) &&
        value %in% names(data) && nrow(data) > 1)
      value <- data[[value]]

    value
  }

  y <- getVar("yi")
  v <- getVar("vi")
  se <- getVar("sei")
  arms <- getVar("treat")
  arms1 <- getVar("treat1")
  arms2 <- getVar("treat2")
  studyVec <- getVar("study")
  n <- getVar("ni")

  # Note: Checking the data is separate from the computations
  checkedData <- checkSaviNmaData(
    "y"=y, "v"=v, "se"=se, "arms"=arms, "arms1"=arms1, "arms2"=arms2,
    "studyVec"=studyVec, "n"=n, "reference"=reference, "designObj"=designObj)
  v <- checkedData[["v"]]
  studyVec <- checkedData[["studyVec"]]
  reference <- checkedData[["reference"]]
  nRows <- checkedData[["nRows"]]
  contrastBased <- checkedData[["contrastBased"]]
  treatLevels <- checkedData[["treatLevels"]]
  good <- checkedData[["good"]]
  K <- checkedData[["K"]]
  studyLabels <- checkedData[["studyLabels"]]
  nStudies <- checkedData[["nStudies"]]

  # Prior covariance of the effects relative to the reference
  jMat <- matrix(1/2, nrow=K-1, ncol=K-1)
  diag(jMat) <- 1
  priorCov <- g*sigma^2*jMat

  ## Per study: precision matrix and score ----
  #
  precisionList <- vector("list", nStudies)
  scoreList <- vector("list", nStudies)
  studyTreatments <- character(nStudies)
  nArms <- integer(nStudies)
  nSamples <- nEff <- rep(NA_real_, nStudies)
  directPairs <- matrix(FALSE, K, K, dimnames=list(treatLevels, treatLevels))

  for (i in seq_len(nStudies)) {
    rows <- which(good & as.character(studyVec)==studyLabels[i])

    if (contrastBased) {
      someTreat <- c(as.character(arms1[rows]), as.character(arms2[rows]))


      # A difference with variance v: weight 1/v on the contrast
      contrast <- (treatLevels==someTreat[1])-(treatLevels==someTreat[2])
      somePrecision <- tcrossprod(contrast)/v[rows]
      someScore <- contrast*y[rows]/v[rows]
      nEff[i] <- sigma^2/v[rows]
    } else {
      someTreat <- as.character(arms[rows])



      # Arms as columns, treatments as rows. The weights remove the level
      labelMat <- outer(treatLevels, someTreat, "==")+0
      w <- 1/v[rows]
      centring <- diag(w, nrow=length(w))-tcrossprod(w)/sum(w)

      somePrecision <- labelMat %*% centring %*% t(labelMat)
      someScore <- drop(labelMat %*% centring %*% y[rows])

      # Note: For two arms this is sigma^2/(v1+v2), as in the
      # contrast-based format. Only used as width in the plot.
      nEff[i] <- sigma^2*sum(diag(centring))/2
    }

    # Drop the reference: effects are relative to it
    precisionList[[i]] <- somePrecision[-1, -1, drop=FALSE]
    scoreList[[i]] <- someScore[-1]

    present <- treatLevels %in% someTreat
    directPairs[present, present] <- TRUE
    studyTreatments[i] <- paste(treatLevels[present], collapse=", ")
    nArms[i] <- sum(present)

    if (!is.null(n))
      nSamples[i] <- sum(n[rows])
  }

  diag(directPairs) <- FALSE

  ## E-values ----
  #
  eValues <- vapply(seq_len(nStudies), function(i) exp(computeSaviNmaLogE(
    precisionList[[i]], scoreList[[i]], priorCov)), numeric(1))

  precision <- Reduce(`+`, precisionList)
  score <- Reduce(`+`, scoreList)

  if (method=="product") {
    logMetaEPath <- cumsum(log(eValues))
  } else {
    logMetaEPath <- vapply(seq_len(nStudies), function(i) computeSaviNmaLogE(
      Reduce(`+`, precisionList[seq_len(i)]), Reduce(`+`, scoreList[seq_len(i)]),
      priorCov), numeric(1))
  }

  logMetaE <- logMetaEPath[nStudies]

  studies <- data.frame(
    "treatments"=studyTreatments, "nArms"=nArms, "nSamples"=nSamples,
    "nEff"=nEff, "eValue"=eValues, "eRelevance"=NA_real_,
    "logMetaE"=logMetaEPath, "logMetaERelevance"=NA_real_,
    row.names=studyLabels, stringsAsFactors=FALSE)

  ## Estimates and simultaneous anytime-valid intervals ----
  #
  estimates <- pairwise <- NULL
  connected <- qr(precision)$rank==K-1

  if (connected) {
    effectNames <- treatLevels[-1]
    covariance <- solve(precision)
    deltaHat <- drop(covariance %*% score)

    # Set of effect vectors with e-value below 1/alpha:
    # (b - P delta)' M (b - P delta) < radius2, with M^{-1} = P + S^{-1}
    gMat <- diag(K-1)+priorCov %*% precision
    radius2 <- as.numeric(determinant(gMat, logarithm=TRUE)$modulus)-
      2*log(1-ciValue)
    shape <- covariance+covariance %*% solve(priorCov) %*% covariance

    makeRow <- function(contrast) {
      est <- sum(contrast*deltaHat)
      halfWidth <- sqrt(radius2*drop(t(contrast) %*% shape %*% contrast))

      c("estimate"=est,
        "se"=sqrt(drop(t(contrast) %*% covariance %*% contrast)),
        "ciLower"=est-halfWidth, "ciUpper"=est+halfWidth)
    }

    estimates <- as.data.frame(t(vapply(seq_len(K-1), function(j)
      makeRow((seq_len(K-1)==j)+0), numeric(4))))
    rownames(estimates) <- paste(effectNames, "-", treatLevels[1])

    pairs <- utils::combn(K, 2)
    pairwise <- as.data.frame(t(apply(pairs, 2, function(pair) {
      # treatment pair[2] minus treatment pair[1], in terms of delta
      contrast <- (seq_len(K)==pair[2])-(seq_len(K)==pair[1])
      makeRow(contrast[-1])
    })))
    rownames(pairwise) <- paste(treatLevels[pairs[2, ]], "-", treatLevels[pairs[1, ]])
    pairwise[["direct"]] <- directPairs[t(pairs)]
  }

  result <- list(
    "logMetaE"=logMetaE, "logMetaERelevance"=NA_real_,
    "metaDecision"=as.integer(logMetaE >= log(1/alphaMeta)),
    "estimates"=estimates, "pairwise"=pairwise, "studies"=studies,
    "precision"=precision, "score"=score,
    "settings"=list(
      "measure"="NMA", "method"=method, "analysisType"="nma",
      "testType"="oneWay", "treatments"=treatLevels, "reference"=treatLevels[1],
      "connected"=connected, "contrastBased"=contrastBased,
      "alpha"=if (is.null(designObj[["alpha"]])) 0.05 else designObj[["alpha"]],
      "alphaMeta"=alphaMeta, "alphaRelevanceMeta"=alphaMeta,
      "relevanceTest"=FALSE, "eType"="eGauss", "parameter"=c("g"=g),
      "sigma"=sigma, "esMin"=designObj[["esMin"]], "ciValue"=ciValue,
      "h0"=0, "pilot"=isTRUE(designObj[["pilot"]])))

  class(result) <- c("saviNma", "saviMa")
  return(result)
}

#' Gaussian Mixture e-Value of a Network of Studies with Known Variances
#'
#' Helper function of \code{\link{saviNma}}. Computes
#' \eqn{-\log|G|/2 + b' G^{-1} S b/2} with \eqn{G = I + S P}, the log of the
#' average of the likelihood ratio \eqn{\exp(\delta'b - \delta'P\delta/2)} over
#' a normal prior on delta with mean zero and covariance S.
#'
#' @param precision the K-1 by K-1 precision matrix P of the effects
#' relative to the reference. It may be singular.
#' @param score the vector b of length K-1.
#' @param priorCov the K-1 by K-1 prior covariance matrix S.
#'
#' @return numeric, the log of the e-value.
#' @keywords internal
computeSaviNmaLogE <- function(precision, score, priorCov) {
  gMat <- diag(nrow(precision))+priorCov %*% precision
  logDet <- as.numeric(determinant(gMat, logarithm=TRUE)$modulus)

  -logDet/2+sum(score*solve(gMat, priorCov %*% score))/2
}

#' Generates Summary Statistics of a Network of Studies
#'
#' Simulates the arm-level summary statistics of a set of studies that each
#' compare two or more treatments, in the format of \code{\link{saviNma}}.
#'
#' The mean of arm a in study i is \code{level_i + effects[a]}, plus, if
#' \code{tau > 0}, a normal deviation with standard deviation tau per arm,
#' which makes the differences between treatments vary between studies. The
#' reported estimate is the mean of \code{n} observations with standard
#' deviation sigma, and its variance \code{sigma^2/n} is taken as known.
#'
#' @param effects named numeric vector with the true effect of each
#' treatment. Only the differences between them matter.
#' @param studyDesigns list with one character vector per study: the
#' treatments of its arms. By default every pair of treatments once.
#' @param n integer, the sample size per arm; one number, or one per study.
#' @param sigma positive numeric, the standard deviation of an observation.
#' @param tau non-negative numeric, the standard deviation of the arm
#' effects between studies.
#' @param levelSd non-negative numeric, the standard deviation of the study
#' levels. It does not influence the analysis.
#' @param seed optional seed.
#'
#' @return A data frame with one row per arm and the columns study, treat,
#' yi, vi and ni.
#' @export
#'
#' @examples
#' generateNmaData(effects=c(A=0, B=0.3, C=0.5), n=50, seed=1)
#'
#' # A network without a direct comparison of A and C
#' generateNmaData(effects=c(A=0, B=0.3, C=0.5), n=50, seed=1,
#'                 studyDesigns=list(c("A", "B"), c("B", "C"), c("A", "B")))
generateNmaData <- function(effects, studyDesigns=NULL, n=50, sigma=1, tau=0,
                            levelSd=1, seed=NULL) {
  preserveSeedOnExit(seed)

  if (is.null(names(effects)) || anyDuplicated(names(effects)))
    saviStop("effects should be a named vector with one entry per treatment.")

  if (is.null(studyDesigns))
    studyDesigns <- utils::combn(names(effects), 2, simplify=FALSE)

  nStudies <- length(studyDesigns)

  checkSaviInput(sigma > 0, tau >= 0, levelSd >= 0, all(n >= 2),
            length(n) %in% c(1, nStudies))

  if (!all(unlist(studyDesigns) %in% names(effects)))
    saviStop("studyDesigns contains treatments that are not in effects.")

  if (!is.null(seed))
    set.seed(seed)

  n <- rep(as.integer(n), length.out=nStudies)

  result <- do.call(rbind, lapply(seq_len(nStudies), function(i) {
    someTreat <- studyDesigns[[i]]
    nArms <- length(someTreat)
    means <- stats::rnorm(1, mean=0, sd=levelSd)+effects[someTreat]+
      stats::rnorm(nArms, mean=0, sd=tau)

    data.frame("study"=paste("Study", i), "treat"=someTreat,
               "yi"=stats::rnorm(nArms, mean=means, sd=sigma/sqrt(n[i])),
               "vi"=sigma^2/n[i], "ni"=n[i], stringsAsFactors=FALSE)
  }))

  rownames(result) <- NULL
  return(result)
}

#' Print Method for Savi Network Meta-Analyses
#'
#' @param x an object of class "saviNma".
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
#' dat <- generateNmaData(effects=c(A=0, B=0.3, C=0.5), n=50, seed=1)
#' designObj <- designSaviAnova(deltaMin=0.3, K=3, sigmaKnown=TRUE)
#' print(saviNma(data=dat, designObj=designObj))
print.saviNma <- function(x, digits = getOption("digits"), prefix = "\t",
                          maxStudies=20, ...) {
  settings <- x[["settings"]]
  studies <- x[["studies"]]

  someDigits <- max(1L, digits - 2L)
  formatNumber <- function(value) format(value, digits = someDigits)

  k <- nrow(studies)
  treatments <- settings[["treatments"]]
  nTotal <- sum(studies[["nSamples"]])

  cat("\n")
  cat(strwrap("Savi Network Meta-Analysis", prefix = prefix), sep = "\n")
  cat("\n")

  cat("data:  ", k, " studies, ", length(treatments), " treatments (",
      paste(treatments, collapse=", "), ")",
      if (!is.na(nTotal)) paste0(", ", nTotal, " participants"), "\n\n", sep="")

  cat("test: g = ", formatNumber(unname(settings[["parameter"]])),
      ", type = eGauss, sigma = ", formatNumber(settings[["sigma"]]), "\n", sep="")
  cat("method: ", if (settings[["method"]]=="CE")
    "common-effect (CE), the same treatment effects in all studies" else
      "product of the study e-values", "\n", sep="")

  alphaMeta <- settings[["alphaMeta"]]
  metaE <- exp(x[["logMetaE"]])

  cat("meta e-value = ", formatNumber(metaE), " >= 1/alphaMeta = ",
      formatNumber(1/alphaMeta), " : ", metaE >= 1/alphaMeta, "\n\n", sep="")

  cat("alternative hypothesis: at least one difference between two ",
      "treatments is not equal to 0\n\n", sep="")

  if (is.null(x[["pairwise"]])) {
    cat("estimates: not available, the network is not connected\n\n")
  } else {
    cat("differences between treatments, with simultaneous ",
        format(100*settings[["ciValue"]]), " percent confidence sequence:\n", sep="")

    someTable <- x[["pairwise"]]
    someTable[["direct"]] <- ifelse(someTable[["direct"]], "yes", "no")
    print(format(someTable, digits=someDigits))
    cat("\n")
  }

  cat("studies: e-value >= 1/alpha = ", formatNumber(1/settings[["alpha"]]),
      " at ", sum(studies[["eValue"]] >= 1/settings[["alpha"]]), " of ", k,
      "\n", sep="")

  if (k <= maxStudies)
    print(format(studies[, c("treatments", "eValue")], digits=someDigits))

  cat("\n")
  invisible(x)
}
