#' Helper function: Checks and completes the input of generateIpdData
#'
#' The part of \code{\link{generateIpdData}} that only looks at the
#' arguments. Problems are signalled as errors of class "saviInputError",
#' and nothing is sampled, so that a front end can validate what a user
#' entered.
#'
#' @inheritParams generateIpdData
#'
#' @return a list with the checked and completed arguments that
#' \code{\link{generateIpdData}} continues with.
#' @export
#'
#' @examples
#' str(checkGenerateIpdDataInput(100, 0.5, nSites=7))
checkGenerateIpdDataInput <- function(n,
                            esTrue=NULL,
                            nSites=NULL,
                            analysisType=c("t", "z", "correlation", "ancova"),
                            testType=c("twoSample", "oneSample", "paired"),
                            baseLineMean=NULL,
                            sigma=1,
                            siteId=NULL, ratio=1,
                            groupEffects=NULL, covariateSlope=0.5) {
  analysisType <- match.arg(analysisType)
  testType <- match.arg(testType)

  isAncova <- analysisType=="ancova"

  if (isAncova) {
    if (is.null(groupEffects) || length(groupEffects) < 2)
      saviStop('For "ancova" groupEffects should have an entry for each of at ',
           "least two groups.")

    if (is.null(names(groupEffects)))
      names(groupEffects) <- LETTERS[seq_along(groupEffects)]

    # Note: Not used, but recycled per site below
    #
    esTrue <- 0
  } else if (is.null(esTrue)) {
    saviStop("Please provide esTrue.")
  }

  if (analysisType=="correlation" && testType=="paired")
    saviStop('For correlations testType should be "oneSample" or "twoSample".')

  if (is.null(nSites))
    nSites <- length(n)

  if (nSites < 1)
    saviStop("At least one site is needed to generate meta-analysis data.")

  if (length(n)==1)
    n <- rep(n, times=nSites)

  if (nSites!=length(n))
    saviStop("n and nSites of different length")

  if (is.null(siteId))
    siteId <- paste0("site", 1:nSites)

  if (length(siteId)!=nSites)
    saviStop("Site IDs length unequal to nSites")

  if (anyDuplicated(siteId))
    saviStop("Site IDs should be unique")

  if (is.null(baseLineMean))
    baseLineMean <- 0

  # Note: Recycle the site specific settings
  #
  for (neem in c("esTrue", "baseLineMean", "sigma")) {
    someValue <- get(neem)

    if (!(length(someValue) %in% c(1, nSites)))
      saviStop(neem, " should be of length 1 or of length nSites")

    assign(neem, rep(someValue, length.out=nSites))
  }

  if (any(sigma <= 0))
    saviStop("sigma should be positive")

  if (ratio <= 0)
    saviStop("ratio should be positive")

  if (analysisType=="correlation" && any(abs(esTrue) >= 1))
    saviStop("For correlations esTrue should be in (-1, 1)")

  # Note: ratio = n2/n1, as in designSaviT
  #
  if (isAncova) {
    if (any(n < 1))
      saviStop("Each site needs at least one participant. Please increase n.")

    n1 <- n
    n2 <- rep(0, times=nSites)
  } else if (testType=="twoSample") {
    n1 <- ceiling(n/(1+ratio))
    n2 <- n-n1

    if (any(n1 < 1) || any(n2 < 1))
      saviStop("Each site needs at least one participant in each group. ",
           "Please increase n.")
  } else {
    if (any(n < 1))
      saviStop("Each site needs at least one participant. Please increase n.")

    n1 <- n
    n2 <- rep(0, times=nSites)
  }

  result <- list(
    "analysisType"=analysisType, "testType"=testType,
    "isAncova"=isAncova, "esTrue"=esTrue, "groupEffects"=groupEffects,
    "nSites"=nSites, "n"=n, "siteId"=siteId, "baseLineMean"=baseLineMean,
    "sigma"=sigma, "n1"=n1, "n2"=n2
  )
  return(result)
}

#' Generates Normally Distributed Data for IPD Meta-Analysis
#'
#' Generates an individual participant data (IPD) set of several sites
#' (trials / replications) to be passed on to \code{\link{saviIpdMa}()}. The
#' rows are in random order to mimic participants of the different sites
#' coming in over time. Each row contains the measurement(s) of one participant:
#'
#' \describe{
#'   \item{uid}{Integer to identify the participant, in order of arrival.}
#'   \item{site}{Factor, the site to which the participant belongs.}
#'   \item{outcome}{The normally distributed outcome.}
#'   \item{outcome2}{The second normally distributed outcome of the
#'   participant. Only for paired data and for correlations.}
#'   \item{group}{Ordered factor, the group ("A" vs "B"). Only "A" for
#'   one-sample and paired data. For "ancova" a factor with the names of
#'   groupEffects as levels.}
#'   \item{covariate}{A standard normal covariate. Only for "ancova".}
#'   \item{timeRecord}{Date at which the measurement was registered, one day
#'   after another starting tomorrow.}
#' }
#'
#' For t- and z-tests esTrue is the standardised effect size:
#' \describe{
#'   \item{oneSample}{The mean is \code{baseLineMean + esTrue*sigma}.}
#'   \item{twoSample}{The mean of group "A" is
#'   \code{baseLineMean + esTrue*sigma/2} and that of group "B" is
#'   \code{baseLineMean - esTrue*sigma/2}, thus, esTrue is the standardised
#'   mean difference "A" minus "B".}
#'   \item{paired}{The mean of outcome is
#'   \code{baseLineMean + esTrue*sigma/sqrt(2)} and that of outcome2 is
#'   \code{baseLineMean - esTrue*sigma/sqrt(2)}, both with standard deviation
#'   sigma and independent. Thus, esTrue is the mean of the differences
#'   outcome - outcome2 divided by their standard deviation
#'   \code{sqrt(2)*sigma}.}
#' }
#'
#' For correlations esTrue is the population correlation between outcome and
#' outcome2 (oneSample), or the population correlation in group "A", while
#' the outcomes in group "B" are uncorrelated (twoSample).
#'
#' For the analysisType "ancova" the data are those of a one-way analysis of
#' (co)variance with K groups and one covariate. The outcome of a participant
#' in group k at site i is normal with mean
#' \code{baseLineMean[i] + sigma[i]*(groupEffects[k] + covariateSlope*covariate)}
#' and standard deviation \code{sigma[i]}. The covariate is standard normal
#' and independent of the group, and the participants are assigned to the
#' groups at random with equal chance. The arguments esTrue, testType and
#' ratio are not used.
#'
#' The function draws with the random number generator of the session, thus,
#' the result is reproducible after a call to \code{set.seed()}.
#'
#' @param n integer, representing the total sample size of the trial /
#' experiment at a site. This could be a vector with different sample sizes,
#' one for each site.
#' @param esTrue numeric, the true standardised effect size (t- and z-tests)
#' or correlation of the simulated data. This could be a vector with a
#' different value for each site. Not used for "ancova".
#' @param nSites integer, number of sites / replications. Default \code{NULL}
#' implies \code{length(n)}.
#' @param analysisType character, either "t", "z", "correlation", or
#' "ancova". The data for "t" and "z" are the same.
#' @param testType either "twoSample" (default), "oneSample", or "paired".
#' @param baseLineMean numeric, the baseline (grand) means of the sites, to
#' show that the test does not depend on these baselines. This can be a
#' vector; one for each site. Default \code{NULL} implies 0.
#' @param sigma numeric > 0, the population standard deviation. This can be a
#' vector; one for each site. Default 1.
#' @param siteId optional character vector of length nSites with the names of
#' the sites. Default \code{NULL} implies "site1", "site2", etc.
#' @param ratio numeric > 0 representing the randomisation ratio of group "B"
#' over group "A" within each site, thus, n2/n1. Default 1.
#' @param groupEffects for "ancova": named numeric vector with the effect of
#' each group in units of sigma. Only the differences between them matter.
#' Without names the groups are "A", "B", and so on.
#' @param covariateSlope for "ancova": numeric, the increase of the mean in
#' units of sigma per unit of the covariate. Default 0.5.
#'
#' @returns a data frame with sum(n) rows and the columns uid, site, outcome,
#' (outcome2), group, (covariate), and timeRecord.
#' @export
#'
#' @examples
#' # Data generated under the alternative. Each data set with esTrue = 0.5
#' dat <- generateIpdData(100, 0.5, nSites=7)
#'
#' # Data generated under the null. Each data set with esTrue = 0
#' dat <- generateIpdData(100, 0, nSites=7)
#'
#' # Data generated with various esTrue = (1:7)/10
#' dat <- generateIpdData(100, (1:7)/10, nSites=7)
#'
#' # Sites of different size, with different baselines, and twice as many
#' # participants in group "B"
#' set.seed(1)
#' dat <- generateIpdData(c(12, 30), 0.5, baseLineMean=c(100, 120),
#'                        sigma=15, ratio=2)
#' table(dat$site, dat$group)
#' aggregate(outcome ~ site, data=dat, FUN=mean)
#'
#' # One-sample and paired data
#' dat <- generateIpdData(10, 0.5, nSites=2, testType="oneSample")
#' dat <- generateIpdData(10, 0.5, nSites=2, testType="paired")
#'
#' # Correlated outcomes with population correlation 0.4
#' dat <- generateIpdData(200, 0.4, nSites=2, analysisType="correlation",
#'                        testType="oneSample")
#' cor(dat$outcome, dat$outcome2)
#'
#' # Three groups and a covariate, for the analysis of (co)variance
#' dat <- generateIpdData(c(30, 40), analysisType="ancova",
#'                        groupEffects=c(A=0, B=0.5, C=1))
#' head(dat)
#' table(dat$site, dat$group)
generateIpdData <- function(n,
                            esTrue=NULL,
                            nSites=NULL,
                            analysisType=c("t", "z", "correlation", "ancova"),
                            testType=c("twoSample", "oneSample", "paired"),
                            baseLineMean=NULL,
                            sigma=1,
                            siteId=NULL, ratio=1,
                            groupEffects=NULL, covariateSlope=0.5) {
  # Note: Checking the arguments is separate from sampling the data
  checkedInput <- checkGenerateIpdDataInput(
    "n"=n, "esTrue"=esTrue, "nSites"=nSites, "analysisType"=analysisType,
    "testType"=testType, "baseLineMean"=baseLineMean, "sigma"=sigma,
    "siteId"=siteId, "ratio"=ratio, "groupEffects"=groupEffects,
    "covariateSlope"=covariateSlope
  )

  analysisType <- checkedInput[["analysisType"]]
  testType <- checkedInput[["testType"]]
  isAncova <- checkedInput[["isAncova"]]
  esTrue <- checkedInput[["esTrue"]]
  groupEffects <- checkedInput[["groupEffects"]]
  nSites <- checkedInput[["nSites"]]
  n <- checkedInput[["n"]]
  siteId <- checkedInput[["siteId"]]
  baseLineMean <- checkedInput[["baseLineMean"]]
  sigma <- checkedInput[["sigma"]]
  n1 <- checkedInput[["n1"]]
  n2 <- checkedInput[["n2"]]

  nTotal <- sum(n)
  wantOutcome2 <- !isAncova && (analysisType=="correlation" || testType=="paired")

  dataList <- vector(mode="list", length=nSites)

  for (i in 1:nSites) {
    nNow <- n1[i]+n2[i]
    isGroupA <- c(rep(TRUE, times=n1[i]), rep(FALSE, times=n2[i]))
    outcome2 <- NULL

    if (isAncova) {
      # Random assignment to the groups with equal chance
      #
      group <- sample(names(groupEffects), size=nNow, replace=TRUE)
      covariate <- stats::rnorm(nNow)

      outcome <- baseLineMean[i]+sigma[i]*(
        groupEffects[group]+covariateSlope*covariate+stats::rnorm(nNow))
    } else if (analysisType=="correlation") {
      # Group "A" has correlation esTrue, group "B" is uncorrelated
      #
      rho <- ifelse(isGroupA, esTrue[i], 0)
      z1 <- stats::rnorm(nNow)
      z2 <- stats::rnorm(nNow)

      outcome <- baseLineMean[i] + sigma[i]*z1
      outcome2 <- baseLineMean[i] + sigma[i]*(rho*z1+sqrt(1-rho^2)*z2)
    } else {
      meanDiffTrue <- esTrue[i]*sigma[i]

      if (testType=="twoSample") {
        outcome <- stats::rnorm(
          "n"=nNow, "mean"=baseLineMean[i]+ifelse(isGroupA, 1, -1)*meanDiffTrue/2,
          "sd"=sigma[i])
      } else if (testType=="oneSample") {
        outcome <- stats::rnorm("n"=nNow, "mean"=baseLineMean[i]+meanDiffTrue,
                                "sd"=sigma[i])
      } else if (testType=="paired") {
        outcome <- stats::rnorm("n"=nNow, "mean"=baseLineMean[i]+meanDiffTrue/sqrt(2),
                                "sd"=sigma[i])
        outcome2 <- stats::rnorm("n"=nNow, "mean"=baseLineMean[i]-meanDiffTrue/sqrt(2),
                                 "sd"=sigma[i])
      }
    }

    someDatFrame <- data.frame("site"=rep(siteId[i], times=nNow), "outcome"=outcome)

    if (wantOutcome2)
      someDatFrame[["outcome2"]] <- outcome2

    if (isAncova) {
      someDatFrame[["group"]] <- group
      someDatFrame[["covariate"]] <- covariate
    } else {
      someDatFrame[["group"]] <- ifelse(isGroupA, "A", "B")
    }

    dataList[[i]] <- someDatFrame
  }

  dataSet <- do.call(rbind, dataList)

  # Note: Random order of arrival
  #
  dataSet <- dataSet[sample.int(nTotal), ]

  dataSet <- cbind("uid"=1:nTotal, dataSet,
                   "timeRecord"=Sys.Date() + 1:nTotal)

  dataSet[["site"]] <- factor(dataSet[["site"]], levels=siteId)
  if (isAncova) {
    dataSet[["group"]] <- factor(dataSet[["group"]], levels=names(groupEffects))
  } else {
    dataSet[["group"]] <- factor(dataSet[["group"]],
                                 levels=if (testType=="twoSample") c("A", "B") else "A",
                                 ordered=TRUE)
  }

  rownames(dataSet) <- NULL
  return(dataSet)
}

#' Safe Anytime-Valid Dynamic IPD Meta-analysis
#'
#' Runs a savi test at each site and combines the sites into a meta e-value,
#' while the individual participant data (IPD) come in one participant at a
#' time, in the order of the rows of dat. The meta e-value is the product of
#' the e-values of the sites. As the sites are independent, the product is
#' again an e-value, and it can be monitored after each participant.
#'
#' The meta-analysis stops as soon as the meta e-value is at least
#' 1/alphaMeta, or, if the designObj is made with \code{relevanceTest=TRUE},
#' as soon as the meta e-relevance value is at most alphaRelevanceMeta.
#'
#' By default the sites do not stop by themselves: every site keeps
#' contributing all its participants until the meta-analysis stops. The
#' result still reports per site whether its e-value is at least 1/alpha, or
#' its e-relevance value at most alphaRelevance, at the moment the
#' meta-analysis ends. There are two optional rules that end the data
#' collection within a site:
#' \describe{
#'   \item{siteStop=TRUE}{A site stops as soon as its e-value is at least
#'   1/alpha (evidence for an effect), or its e-relevance value is at most
#'   alphaRelevance (evidence that the effect is smaller than the relevance
#'   size). Further participants of a stopped site are ignored, and the
#'   site keeps contributing the e-value at which it stopped.}
#'   \item{nPlanLimit=TRUE}{No more than the planned sample size of the
#'   designObj is used per group within a site.}
#' }
#' Both the default and the two rules lead to a valid meta e-value.
#'
#' The following analyses are available:
#' \describe{
#'   \item{t}{savi t-tests with a designObj of \code{\link{designSaviT}()}.
#'   The results are those of \code{\link{saviTTest}()} applied to the data
#'   of the site so far.}
#'   \item{z}{savi z-tests with a designObj of \code{\link{designSaviZ}()},
#'   which also specifies the known standard deviation sigma.}
#'   \item{correlation}{savi z-tests on the Fisher z-transformed sample
#'   correlations r between outcome and outcome2, with a designObj of
#'   \code{\link{designSaviZ}()} with \code{sigma=1}. For "oneSample" the
#'   z-score is \code{sqrt(n-3)*atanh(r)}, which tests whether the
#'   correlation is zero. For "twoSample" it is
#'   \code{sqrt(nEff)*(atanh(r1)-atanh(r2))} with
#'   \code{nEff=(n1-3)*(n2-3)/(n1+n2-6)}, which tests whether the correlations
#'   in the two groups are equal. The effect size of the design is on the
#'   scale of \code{atanh(r)}.}
#' }
#'
#' \describe{
#'   \item{ancova}{savi one-way analysis of variance, or of covariance if
#'   \code{covariateCols} is given, with a designObj of
#'   \code{designSaviAnova()} or \code{designSaviAncova()}. The group column
#'   can have any number of levels, and the covariates are adjusted for
#'   within each site. The standard deviation is unknown, unless \code{sigma}
#'   is given. There is no relevance test for this analysis, so the
#'   meta-analysis only stops for an effect. A site contributes the e-value one until it has
#'   more observations than covariates plus one, and as long as its
#'   covariates are collinear.}
#' }
#'
#' The testType "oneSample", "paired", or "twoSample" is taken from the
#' designObj; for "ancova" it is "oneWay". For "paired" the test is the one-sample test on the differences
#' outcome minus outcome2.
#'
#' To keep the computations fast the function only tracks running sums per
#' site, and it stores the sample paths as one row per update of a site
#' instead of a number of sites by number of participants matrix. The result
#' is an object of class 'saviIpdMa' with a print method,
#' \code{\link{print.saviIpdMa}()}, and a plot method,
#' \code{\link{plot.saviIpdMa}()}. Use \code{\link{expandIpdMaPaths}()} for
#' the matrix of sample paths.
#'
#' @section Two ways to call:
#' \describe{
#'   \item{With a data frame}{\code{saviIpdMa(dat, designObj)} expects the
#'   columns site, outcome, and depending on the analysis outcome2 and group.
#'   Columns with other names are given by \code{siteCol},
#'   \code{outcomeCol}, \code{outcome2Col}, \code{groupCol} and
#'   \code{covariateCols}.}
#'   \item{With a formula}{\code{saviIpdMa(formula, data, designObj)} takes
#'   the columns from the formula, of which the part after the bar is the
#'   site. All other arguments are as for the data frame.}
#' }
#' The two give the same result. The formula only states which columns play
#' which role; the analysis is determined by the designObj. The formulas
#' follow those of \code{t.test}, \code{cor.test} and
#' \code{\link{saviAncovaOne}()}:
#' \tabular{ll}{
#'   \strong{Analysis} \tab \strong{Formula} \cr
#'   Two-sample t-test or z-test \tab \code{outcome ~ group | site} \cr
#'   One-sample t-test or z-test \tab \code{outcome ~ 1 | site} \cr
#'   Paired t-test or z-test \tab \code{Pair(outcome, outcome2) ~ 1 | site} \cr
#'   Correlation, one group \tab \code{~ outcome + outcome2 | site} \cr
#'   Correlation, two groups \tab \code{~ outcome + outcome2 + group | site} \cr
#'   Analysis of variance \tab \code{outcome ~ group | site} \cr
#'   Analysis of covariance \tab \code{outcome ~ group + covariate1 + covariate2 | site}
#' }
#' On the right-hand side the first term is the group and the further terms
#' are the covariates. The terms may be expressions, such as
#' \code{log(outcome) ~ group | site}. Interactions are not available. If the
#' formula has no bar, the site is taken from the column \code{siteCol}.
#'
#' @param dat a data frame with one row per participant, in order of arrival,
#' with a site column and an outcome column. Furthermore, a group column for
#' "twoSample" tests, of which the first level is taken as "x" and the second
#' as "y", see \code{\link{saviTTest}()}, and a second outcome column for
#' "paired" tests and for correlations. See \code{\link{generateIpdData}()}.
#' @param designObj an object obtained from \code{\link{designSaviT}()} or
#' \code{\link{designSaviZ}()}, which is used at every site. A relevance test
#' is only run if it is made with \code{relevanceTest=TRUE}.
#' @param alphaMeta numeric in (0, 1), the meta-analysis stops for an effect
#' if the meta e-value is at least 1/alphaMeta. The default 0.05^3 requires
#' much more evidence than the 1/alpha of a single site.
#' @param alphaRelevanceMeta numeric in (0, 1), the meta-analysis stops for
#' an effect smaller than the relevance size if the meta e-relevance value is
#' at most alphaRelevanceMeta. Default alphaMeta.
#' @param nuMin numeric > 0, the minimum degrees of freedom of the t-tests,
#' see \code{\link{saviTTest}()}.
#' @param wantPaths logical, if \code{TRUE} (default) then the sample paths
#' of the e-values are returned.
#' @param nPlanLimit logical, if \code{TRUE} then no more than the planned
#' sample size \code{designObj$nPlan} of each group is used within a site.
#' Default \code{FALSE}.
#' @param siteStop logical, if \code{TRUE} then a site stops as soon as its
#' own e-value is at least 1/alpha, or its own e-relevance value is at most
#' alphaRelevance, and its later participants are ignored. Default
#' \code{FALSE}: the sites continue until the meta-analysis stops.
#' @param metaStop logical, if \code{TRUE} (default) the analysis stops as
#' soon as the meta e-value is at least 1/alphaMeta, or the meta e-relevance
#' value is at most alphaRelevanceMeta. If \code{FALSE} there is no stopping
#' at the level of the meta-analysis, and alphaMeta and alphaRelevanceMeta
#' are not used: all participants are processed, and the meta e-values are
#' the products of the e-values of the sites at the end. Together with
#' \code{siteStop=TRUE} each site is then a sequential study that stops by
#' itself, independently of the other sites.
#' @param analysisType either "auto" (default), "t", "z", "correlation", or
#' "ancova".
#' With "auto" the analysis is a t-test or a z-test depending on the function
#' that made the designObj, and "correlation" if its testName is set to
#' "Correlation".
#' @param nEffMin numeric > 0, for correlations the e-values of a site are 1
#' as long as its effective sample size is smaller than nEffMin. Default 2.
#' @param strataCol character string, the name of a column of dat with two
#' strata, for instance the two versions of a question. Only for a one-sample
#' z-test. The mean of a site is then the unweighted average of the means of
#' its two strata, instead of the mean of all its participants. See the
#' section on strata. \code{NULL} (default) means no strata.
#' @param nStratumMin integer > 0, with strataCol the e-values of a site are
#' 1 as long as one of its strata has fewer than nStratumMin participants.
#' Default 3.
#' @param siteCol,outcomeCol,outcome2Col,groupCol character strings, the names
#' of the columns of dat with the site, the outcome, the second outcome, and
#' the group. Defaults "site", "outcome", "outcome2", and "group".
#' @param covariateCols character vector, the names of the numeric columns
#' of dat to adjust for in the analysisType "ancova". \code{NULL} (default)
#' gives the analysis of variance.
#' @param sigma positive numeric, the known standard deviation for the
#' analysisType "ancova". \code{NULL} (default) means unknown.
#' @param timeCol character string, the name of a column by which the rows
#' are put in order of arrival before the analysis, for instance a date.
#' \code{NULL} (default) means that the rows are already in order of
#' arrival. With timeCol the column index of the paths refers to the ordered
#' rows.
#' @param formula a formula that states the columns of data to use, of which
#' the part after the bar is the site, for instance
#' \code{outcome ~ group | site}. See the section on the two ways to call.
#' @param data a data frame with one row per participant that contains the
#' variables of the formula.
#' @param wantPrepared logical, for internal use by
#' \code{\link{simulateIpdMaOrders}}: if \code{TRUE} the checked data are
#' returned, and no analysis is run. Default \code{FALSE}.
#' @param state for internal use by \code{\link{update.saviIpdMa}}: the
#' state of an earlier analysis, which is then continued with dat. Default
#' \code{NULL}.
#' @param ... for the formula: further arguments as for the data frame, such
#' as alphaMeta, siteStop and analysisType. Otherwise not used.
#'
#' @section Strata (strataCol):
#' This option is for a one-sample z-test in which each participant belongs
#' to one of two strata, and the quantity of interest is the unweighted
#' average of the two stratum means. An example is the choosing or rejecting
#' study of Shafir (1993): one half of the participants is asked which parent
#' to award custody, the other half which parent to deny it, and the
#' hypothesis is on the average of the two shares that pick the same parent.
#'
#' With the stratum means m1 and m2 of a site, and n1 and n2 the number of
#' its participants in the two strata, the average (m1 + m2)/2 has variance
#' sigma^2 (1/n1 + 1/n2)/4 = sigma^2/nEff, with the effective sample size
#' nEff = 4 n1 n2/(n1 + n2). The test statistic is
#' z = sqrt(nEff) ((m1 + m2)/2 - h0)/sigma, and the e-values are those of the
#' one-sample z-test with nEff observations. For equally large strata nEff is
#' the number of participants of the site, and the analysis equals the one
#' without strata. Otherwise nEff is smaller.
#'
#' @returns an object of class 'saviIpdMa', which is a list containing the
#' following components:
#'
#' \describe{
#'   \item{logMetaE}{the logarithm of the meta e-value.}
#'   \item{logMetaERelevance}{the logarithm of the meta e-relevance value,
#'   0 if no relevance test is run.}
#'   \item{logEValues}{the logarithm of the e-values per site.}
#'   \item{logERelevance}{the logarithm of the e-relevance values per site.}
#'   \item{nSamples}{the number of participants used per site.}
#'   \item{stopDecision}{per site 1 if its e-value is at least 1/alpha, -1
#'   if its e-relevance value is at most alphaRelevance (and its e-value is
#'   below 1/alpha), and 0 otherwise. With \code{siteStop=TRUE} this is the
#'   reason for which the site stopped, otherwise the status of the site
#'   when the meta-analysis ended.}
#'   \item{metaStopDecision}{1 if the meta-analysis stopped for an effect,
#'   -1 if it stopped for an effect smaller than the relevance size, and 0 if
#'   it did not stop.}
#'   \item{nUsed}{the number of rows of dat processed until the meta-analysis
#'   stopped.}
#'   \item{paths}{if wantPaths, a data frame with one row for each time the
#'   e-value of a site was updated, with the columns index (the row of dat),
#'   site, logE and logERelevance (of that site after the update), and
#'   logMetaE and logMetaERelevance (after the update). Between two updates
#'   of a site its e-value stays the same.}
#'   \item{settings}{a list with the settings needed to print the result and
#'   to expand and plot the paths, such as the names of the sites, the number
#'   of rows of dat, the thresholds, and the parameter of the designObj.}
#' }
#' @export
#'
#' @examples
#' # Null effect
#' set.seed(1)
#' dat <- generateIpdData(100, 0, nSites=3)
#' designObj <- designSaviT(0.7,
#'                          relevanceTest = TRUE,
#'                          testType="twoSample")
#'
#' # Default is actually alphaMeta=alphaRelevance=0.05^3,
#' # but requires more sampling and 3 powerful studies.
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.02)
#' res$logMetaE
#' res$logMetaERelevance
#' res$nSamples
#'
#' # Alternative: Presence of an effect
#' set.seed(1)
#' dat <- generateIpdData(100, 1, nSites=3)
#' designObj <- designSaviT(0.7,
#'                          relevanceTest = TRUE,
#'                          testType="twoSample")
#'
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.02)
#' res$logMetaE
#' res$nSamples
#'
#' # The meta e-value is the product of the e-values of the sites
#' sum(res$logEValues)
#'
#' # Print and plot the meta-analysis
#' res
#' plot(res)
#'
#' # The paths: one row per update of a site
#' head(res$paths)
#'
#' # Paired t-test
#' set.seed(2)
#' dat <- generateIpdData(20, 1, nSites=2, testType="paired")
#' designObj <- designSaviT(0.7, testType="paired")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.05)
#' exp(res$logMetaE)
#'
#' # One-sample z-test with known sigma
#' set.seed(3)
#' dat <- generateIpdData(20, 1, nSites=2, testType="oneSample", sigma=2)
#' designObj <- designSaviZ(meanDiffMin=1.4, sigma=2, testType="oneSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.05)
#' exp(res$logMetaE)
#'
#' # With a formula: the columns can have any name
#' set.seed(5)
#' trial <- generateIpdData(50, 1, nSites=2)
#' names(trial)[names(trial)=="site"] <- "hospital"
#' names(trial)[names(trial)=="outcome"] <- "sbp"
#' names(trial)[names(trial)=="group"] <- "arm"
#'
#' designObj <- designSaviT(0.7, testType="twoSample")
#' res <- saviIpdMa(sbp ~ arm | hospital, data=trial, designObj=designObj,
#'                  alphaMeta=0.05)
#' res
#'
#' # The same with the names of the columns
#' res2 <- saviIpdMa(trial, designObj, alphaMeta=0.05, siteCol="hospital",
#'                   outcomeCol="sbp", groupCol="arm")
#' all.equal(res$logMetaE, res2$logMetaE)
#'
#' # Correlations: is the correlation between outcome and outcome2 zero?
#' set.seed(4)
#' dat <- generateIpdData(60, 0.6, nSites=2, analysisType="correlation",
#'                        testType="oneSample")
#' designObj <- designSaviZ(meanDiffMin=atanh(0.5), testType="oneSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.05, analysisType="correlation")
#' exp(res$logMetaE)
saviIpdMa <- function(dat, ...) {
  UseMethod("saviIpdMa")
}

#' @rdname saviIpdMa
#' @export
saviIpdMa.default <- function(dat, ...) {
  saviStop("The first argument of saviIpdMa() should be a data frame, or a ",
       "formula such as outcome ~ group | site.")
}

#' @rdname saviIpdMa
#' @export
saviIpdMa.data.frame <- function(
    dat, designObj, alphaMeta=0.05^3,
    alphaRelevanceMeta=alphaMeta, nuMin=3,
    wantPaths=TRUE, nPlanLimit=FALSE, siteStop=FALSE, metaStop=TRUE,
    analysisType=c("auto", "t", "z", "correlation", "ancova"),
    nEffMin=2, strataCol=NULL, nStratumMin=3,
    siteCol="site", outcomeCol="outcome", outcome2Col="outcome2",
    groupCol="group", covariateCols=NULL, sigma=NULL, timeCol=NULL,
    wantPrepared=FALSE, state=NULL, ...) {

  analysisType <- match.arg(analysisType)

  if (!is.logical(metaStop) || length(metaStop) != 1 || is.na(metaStop))
    saviStop("metaStop should be TRUE or FALSE.")

  if (length(list(...)) > 0)
    saviStop("Unused argument(s): ", paste(names(list(...)), collapse=", "))

  # Note: The participants are processed in the order of the rows. With
  # timeCol they are first put in the order of that column
  #
  if (!is.null(timeCol)) {
    if (!is.character(timeCol) || length(timeCol) != 1 ||
        !(timeCol %in% names(dat)))
      saviStop("timeCol should be the name of a column of dat.")

    if (anyNA(dat[[timeCol]]))
      saviStop("The column timeCol has missing values.")

    dat <- dat[order(dat[[timeCol]]), , drop=FALSE]
  }

  ## Check: designObj ----
  #
  testType <- designObj[["testType"]]

  if (is.null(testType) ||
      !(testType %in% c("oneSample", "paired", "twoSample", "oneWay")))
    saviStop('The designObj should have testType "oneSample", "paired", ',
         '"twoSample", or "oneWay".')

  if (analysisType=="auto") {
    testName <- designObj[["testName"]]

    analysisType <- if (is.null(testName)) "none" else
      switch(testName, "T-Test"="t", "Z-Test"="z",
             "Correlation"="correlation", "Anova"="ancova",
             "Ancova"="ancova", "none")

    if (analysisType=="none")
      saviStop("Can't derive the analysisType from the designObj. Please ",
           "provide analysisType.")
  }

  if (analysisType=="correlation" && testType=="paired")
    saviStop('For correlations testType should be "oneSample" or "twoSample".')

  isAncova <- analysisType=="ancova"

  if (isAncova != (testType=="oneWay"))
    saviStop('The analysisType "ancova" needs a designObj made with ',
         "designSaviAnova() or designSaviAncova(), and the other way around.")

  if (!isAncova && !is.null(covariateCols))
    saviStop('covariateCols is only used for the analysisType "ancova".')

  if (isAncova && nPlanLimit)
    saviStop('nPlanLimit=TRUE is not available for the analysisType "ancova".')

  strataAverage <- !is.null(strataCol)

  if (strataAverage) {
    if (!is.character(strataCol) || length(strataCol) != 1)
      saviStop("strataCol should be the name of a column of dat.")

    if (analysisType != "z" || testType != "oneSample")
      saviStop('strataCol is only available for the analysisType "z" with a ',
           'designObj of testType "oneSample".')

    if (nPlanLimit)
      saviStop("nPlanLimit=TRUE is not available with strataCol.")

    if (!is.numeric(nStratumMin) || length(nStratumMin) != 1 ||
        is.na(nStratumMin) || nStratumMin < 1)
      saviStop("nStratumMin should be a number of at least 1.")
  }

  alpha <- designObj[["alpha"]]

  # Note: The relevance test is optional
  #
  alphaRelevance <- designObj[["relevanceTestSim"]][["alpha"]]
  relevanceTest <- isTRUE(designObj[["relevanceTest"]]) && !is.null(alphaRelevance)

  nPlan <- designObj[["nPlan"]]

  if (nPlanLimit && is.null(nPlan))
    saviStop("nPlanLimit=TRUE, but the designObj has no nPlan.")

  nPlan1 <- if (is.null(nPlan)) Inf else nPlan[1]
  nPlan2 <- if (length(nPlan) < 2 || is.na(nPlan[2])) Inf else nPlan[2]

  ## Check: Data ----
  #
  wantOutcome2 <- analysisType=="correlation" || testType=="paired"

  neededColumns <- c(siteCol, outcomeCol,
                     if (wantOutcome2) outcome2Col,
                     if (testType=="twoSample" || isAncova) groupCol,
                     strataCol, covariateCols)
  missingColumns <- setdiff(neededColumns, names(dat))

  if (length(missingColumns) > 0)
    saviStop("dat misses the column(s): ", paste(missingColumns, collapse=", "))

  nTotal <- nrow(dat)

  # Note: Sites are tracked by an integer index that is matched on their
  # names. Indexing with a factor would use its integer codes instead,
  # which need not match the order of the names.
  #
  siteVector <- as.character(dat[[siteCol]])
  allSites <- if (is.factor(dat[[siteCol]]))
    intersect(levels(dat[[siteCol]]), siteVector)
  else
    unique(siteVector)

  # Note: A continued analysis keeps its sites, and adds the new ones
  if (!is.null(state))
    allSites <- union(state[["sites"]], allSites)

  nSites <- length(allSites)
  siteIndex <- match(siteVector, allSites)

  # The groups of a continued analysis are those of its start, thus, a
  # batch may hold one group only
  checkStateLevels <- function(values, levels, what) {
    isUnknown <- !is.na(values) & !(values %in% levels)

    if (any(isUnknown))
      saviStop("The new rows have ", what, " that the analysis does not have: ",
               paste(unique(values[isUnknown]), collapse=", "), ".")
  }

  if (isAncova) {
    # Note: Any number of groups. The first level is the reference, which
    # does not influence the e-value.
    #
    groupVector <- as.character(dat[[groupCol]])
    groupLevels <- if (is.factor(dat[[groupCol]]))
      levels(droplevels(dat[[groupCol]]))
    else
      sort(unique(groupVector))

    if (!is.null(state)) {
      groupLevels <- state[["groupLevels"]]
      checkStateLevels(groupVector, groupLevels, "groups")
    }

    nGroups <- length(groupLevels)

    if (nGroups < 2L)
      saviStop("The group should have at least 2 levels.")

    if (!is.null(designObj[["K"]]) && designObj[["K"]] != nGroups)
      warning("The designObj is made for ", designObj[["K"]],
              " groups, but the data have ", nGroups, ".")

    groupIndex <- match(groupVector, groupLevels)
    isFirstGroup <- !is.na(groupIndex)
    isFirstGroup[is.na(groupIndex)] <- NA

    covariateMat <- if (is.null(covariateCols))
      matrix(0, nrow=nTotal, ncol=0L)
    else
      as.matrix(dat[, covariateCols, drop=FALSE])

    if (!is.numeric(covariateMat))
      saviStop("The covariates should be numeric.")

    nCovariates <- ncol(covariateMat)
  } else if (testType=="twoSample") {
    groupVector <- as.character(dat[[groupCol]])
    groupLevels <- if (is.factor(dat[[groupCol]]))
      levels(droplevels(dat[[groupCol]]))
    else
      sort(unique(groupVector))

    if (!is.null(state)) {
      groupLevels <- state[["groupLevels"]]
      checkStateLevels(groupVector, groupLevels, "groups")
    }

    if (length(groupLevels) != 2L)
      saviStop("For a two-sample test the group should have exactly 2 levels.")

    isFirstGroup <- groupVector==groupLevels[1]
  } else if (strataAverage) {
    # Note: The two strata use the running sums of the two groups
    #
    strataVector <- as.character(dat[[strataCol]])
    strataLevels <- if (is.factor(dat[[strataCol]]))
      levels(droplevels(dat[[strataCol]]))
    else
      sort(unique(strataVector))

    if (!is.null(state)) {
      strataLevels <- state[["strataLevels"]]
      checkStateLevels(strataVector, strataLevels, "strata")
    }

    if (length(strataLevels) != 2L)
      saviStop("strataCol should have exactly 2 levels.")

    isFirstGroup <- strataVector==strataLevels[1]
  } else {
    isFirstGroup <- rep(TRUE, times=nTotal)
  }

  xVector <- as.numeric(dat[[outcomeCol]])
  yVector <- if (wantOutcome2) as.numeric(dat[[outcome2Col]]) else NULL

  # Note: A paired test is the one-sample test on the differences
  #
  if (testType=="paired") {
    xVector <- xVector-yVector
    yVector <- NULL
  }

  isMissing <- is.na(xVector) | is.na(siteIndex) | is.na(isFirstGroup)

  if (analysisType=="correlation")
    isMissing <- isMissing | is.na(yVector)

  if (isAncova && nCovariates > 0L)
    isMissing <- isMissing | !stats::complete.cases(covariateMat)

  # Note: For simulateIpdMaOrders(), which needs the checked data, but not
  # the analysis
  if (isTRUE(wantPrepared))
    return(list(
      "nTotal"=nTotal, "allSites"=allSites, "nSites"=nSites,
      "siteIndex"=siteIndex, "xVector"=xVector, "yVector"=yVector,
      "isFirstGroup"=isFirstGroup, "isMissing"=isMissing,
      "analysisType"=analysisType, "testType"=testType,
      "relevanceTest"=relevanceTest, "alpha"=alpha,
      "alphaRelevance"=alphaRelevance, "alphaMeta"=alphaMeta,
      "alphaRelevanceMeta"=alphaRelevanceMeta, "nPlan1"=nPlan1,
      "nPlan2"=nPlan2, "nPlanLimit"=nPlanLimit, "siteStop"=siteStop,
      "nuMin"=nuMin, "nEffMin"=nEffMin, "hasTimeCol"=!is.null(timeCol),
      "strataAverage"=strataAverage, "nStratumMin"=nStratumMin,
      "metaStop"=metaStop,
      "designObj"=designObj[c("parameter", "eType", "alternative", "h0",
                              "sigma", "varEqual", "relevanceTestSim",
                              "testName", "testType", "esMin")]))

  ## Init: State per site ----
  #
  # Running sums per site and group, so an update does not depend on the
  # number of participants seen so far. The outcomes are centred at the
  # first value of the site, which keeps the sums of squares accurate.
  #
  statsMat <- matrix(0, nrow=nSites, ncol=12,
                     dimnames=list(allSites, c(
                       "n1", "sx1", "sxx1", "sy1", "syy1", "sxy1",
                       "n2", "sx2", "sxx2", "sy2", "syy2", "sxy2")))

  centreX <- centreY <- rep(NA_real_, times=nSites)

  # For the ancova: per site the running cross-product matrix of
  # (1, covariates, indicators of groups 2 to K, outcome), with the
  # covariates and the outcome centred at the first values of the site.
  #
  if (isAncova) {
    crossDim <- 1L+nCovariates+(nGroups-1L)+1L
    crossList <- rep(list(matrix(0, nrow=crossDim, ncol=crossDim)), nSites)
    centreCovariates <- matrix(NA_real_, nrow=nSites, ncol=nCovariates)
  }

  nSamples <- integer(length=nSites)
  names(nSamples) <- allSites
  stopDecision <- nSamples

  logETracker <- numeric(length=nSites)
  names(logETracker) <- allSites
  logERelevanceTracker <- logETracker

  # Note: The paths are stored as one row per update of a site
  #
  if (wantPaths) {
    pathIndex <- pathSite <- integer(nTotal)
    pathLogE <- pathLogERelevance <- pathLogMetaE <- pathLogMetaERelevance <-
      numeric(nTotal)
  }

  nPath <- 0L

  # meta eValues are all 1 at the start
  #
  logMetaENow <- logMetaERelevanceNow <- 0

  logThreshold <- log(1/alpha)
  logThresholdRelevance <- if (relevanceTest) log(alphaRelevance) else -Inf
  # Note: Without stopping at the level of the meta-analysis the thresholds
  # can't be reached
  #
  logThresholdMeta <- if (metaStop) log(1/alphaMeta) else Inf
  logThresholdRelevanceMeta <- if (metaStop) log(alphaRelevanceMeta) else -Inf

  nUsed <- nTotal
  metaStopDecision <- 0L

  ## Continue: the state of an earlier analysis ----
  #
  nOffset <- 0L
  isAlreadyStopped <- FALSE

  if (!is.null(state)) {
    oldIndex <- seq_along(state[["sites"]])

    statsMat[oldIndex, ] <- state[["statsMat"]]
    centreX[oldIndex] <- state[["centreX"]]
    centreY[oldIndex] <- state[["centreY"]]
    nSamples[oldIndex] <- state[["nSamples"]]
    stopDecision[oldIndex] <- state[["stopDecision"]]
    logETracker[oldIndex] <- state[["logEValues"]]
    logERelevanceTracker[oldIndex] <- state[["logERelevance"]]

    if (isAncova) {
      crossList[oldIndex] <- state[["crossList"]]
      centreCovariates[oldIndex, ] <- state[["centreCovariates"]]
    }

    logMetaENow <- state[["logMetaE"]]
    logMetaERelevanceNow <- state[["logMetaERelevance"]]
    nOffset <- state[["nTotal"]]
    nUsed <- nOffset+nTotal

    # Note: A meta-analysis that stopped, does not analyse further data
    if (metaStop && state[["metaStopDecision"]] != 0L) {
      isAlreadyStopped <- TRUE
      metaStopDecision <- state[["metaStopDecision"]]
      nUsed <- state[["nUsed"]]
    }
  }

  for (j in seq_len(if (isAlreadyStopped) 0L else nTotal)) {
    if (isMissing[j])
      next()

    s <- siteIndex[j]

    # Skip if already stopped within trial. Only if the sites are asked to
    # stop by themselves
    #
    if (siteStop && stopDecision[s] != 0L)
      next()

    firstGroup <- isFirstGroup[j]
    offset <- if (firstGroup) 0L else 6L

    # Skip if the sample size limit of the group is reached within the trial
    #
    if (nPlanLimit && statsMat[s, offset+1L] >= (if (firstGroup) nPlan1 else nPlan2))
      next()

    ## Update: Running sums ----
    #
    if (is.na(centreX[s])) {
      centreX[s] <- xVector[j]

      if (analysisType=="correlation")
        centreY[s] <- yVector[j]

      if (isAncova)
        centreCovariates[s, ] <- covariateMat[j, ]
    }

    x <- xVector[j]-centreX[s]

    if (isAncova) {
      someRow <- c(1, covariateMat[j, ]-centreCovariates[s, ],
                   (2:nGroups==groupIndex[j])+0, x)
      crossList[[s]] <- crossList[[s]]+tcrossprod(someRow)
    } else if (analysisType=="correlation") {
      y <- yVector[j]-centreY[s]
      statsMat[s, offset+1:6] <- statsMat[s, offset+1:6] + c(1, x, x^2, y, y^2, x*y)
    } else {
      statsMat[s, offset+1:3] <- statsMat[s, offset+1:3] + c(1, x, x^2)
    }

    nSamples[s] <- nSamples[s] + 1L

    ## Compute: e-values of the site ----
    #
    tempRes <- if (isAncova) {
      computeIpdMaAncovaEValue(
        "crossMat"=crossList[[s]], "nCovariates"=nCovariates,
        "parameter"=designObj[["parameter"]], "sigma"=sigma)
    } else {
      computeIpdMaSiteEValues(
        "siteStats"=statsMat[s, ], "centreX"=centreX[s],
        "designObj"=designObj, "analysisType"=analysisType,
        "testType"=testType, "relevanceTest"=relevanceTest,
        "nuMin"=nuMin, "nEffMin"=nEffMin,
        "strataAverage"=strataAverage, "nStratumMin"=nStratumMin)
    }

    if (is.null(tempRes))
      next()

    logEValueNow <- log(tempRes[["eValue"]])

    logMetaENow <- logMetaENow + logEValueNow - logETracker[[s]]
    logETracker[s] <- logEValueNow

    # Note: Without site stopping the decision of a site is its current
    # status, which can change with the next participant
    #
    if (!siteStop)
      stopDecision[s] <- 0L

    if (logEValueNow >= logThreshold)
      stopDecision[s] <- 1L

    if (relevanceTest) {
      logERelevanceNow <- log(tempRes[["eRelevance"]])

      logMetaERelevanceNow <- logMetaERelevanceNow +
        logERelevanceNow - logERelevanceTracker[[s]]
      logERelevanceTracker[s] <- logERelevanceNow

      if (logERelevanceNow <= logThresholdRelevance && stopDecision[s]==0L)
        stopDecision[s] <- -1L
    }

    if (wantPaths) {
      nPath <- nPath + 1L
      pathIndex[nPath] <- nOffset+j
      pathSite[nPath] <- s
      pathLogE[nPath] <- logEValueNow
      pathLogERelevance[nPath] <- logERelevanceTracker[[s]]
      pathLogMetaE[nPath] <- logMetaENow
      pathLogMetaERelevance[nPath] <- logMetaERelevanceNow
    }

    if (logMetaENow >= logThresholdMeta) {
      metaStopDecision <- 1L
    } else if (relevanceTest && logMetaERelevanceNow <= logThresholdRelevanceMeta) {
      metaStopDecision <- -1L
    }

    if (metaStopDecision != 0L) {
      nUsed <- nOffset+j
      break()
    }
  }

  paths <- NULL

  if (wantPaths) {
    keep <- seq_len(nPath)

    paths <- data.frame(
      "index"=pathIndex[keep],
      "site"=factor(allSites[pathSite[keep]], levels=allSites),
      "logE"=pathLogE[keep],
      "logERelevance"=pathLogERelevance[keep],
      "logMetaE"=pathLogMetaE[keep],
      "logMetaERelevance"=pathLogMetaERelevance[keep])
  }

  # Note: Only the parts of the designObj that print and plot need, as a
  # designObj can carry large simulation results
  #
  # Note: The paths of a continued analysis follow those of its start
  if (!is.null(state) && is.data.frame(state[["paths"]]) && wantPaths) {
    oldPaths <- state[["paths"]]
    oldPaths[["site"]] <- factor(as.character(oldPaths[["site"]]), levels=allSites)
    paths <- rbind(oldPaths, paths)
  }

  nTotal <- nOffset+nTotal

  settings <- list("sites"=allSites, "nTotal"=nTotal,
                   "alpha"=alpha, "alphaRelevance"=alphaRelevance,
                   "alphaMeta"=alphaMeta,
                   "alphaRelevanceMeta"=alphaRelevanceMeta,
                   "relevanceTest"=relevanceTest,
                   "analysisType"=analysisType, "testType"=testType,
                   "eType"=designObj[["eType"]],
                   "parameter"=designObj[["parameter"]],
                   "relevanceParameter"=designObj[["relevanceTestSim"]][["parameter"]],
                   "alternative"=designObj[["alternative"]],
                   "h0"=designObj[["h0"]],
                   "sigma"=if (analysisType=="z") designObj[["sigma"]] else
                     if (isAncova) sigma,
                   "groups"=if (isAncova) groupLevels,
                   "strata"=if (strataAverage) strataLevels,
                   "covariates"=if (isAncova) covariateCols,
                   "esMin"=designObj[["esMin"]],
                   "siteStop"=siteStop, "metaStop"=metaStop,
                   "nPlanLimit"=nPlanLimit,
                   "pilot"=isTRUE(designObj[["pilot"]]))

  res <- list(logMetaE=logMetaENow, logMetaERelevance=logMetaERelevanceNow,
              logERelevance=logERelevanceTracker,
              logEValues=logETracker,
              nSamples=nSamples,
              stopDecision=stopDecision,
              metaStopDecision=metaStopDecision,
              nUsed=nUsed,
              paths=paths,
              settings=settings)

  # Note: For update(): the sums per site, and the arguments of this call.
  # Only the parts of the designObj that the analysis uses are kept.
  res[["state"]] <- list(
    "sites"=allSites, "statsMat"=statsMat, "centreX"=centreX,
    "centreY"=centreY, "nSamples"=nSamples, "stopDecision"=stopDecision,
    "logEValues"=logETracker, "logERelevance"=logERelevanceTracker,
    "crossList"=if (isAncova) crossList,
    "centreCovariates"=if (isAncova) centreCovariates,
    "groupLevels"=if (isAncova || testType=="twoSample") groupLevels,
    "strataLevels"=if (strataAverage) strataLevels,
    "logMetaE"=logMetaENow, "logMetaERelevance"=logMetaERelevanceNow,
    "metaStopDecision"=metaStopDecision, "nUsed"=nUsed, "nTotal"=nTotal)

  res[["updateArgs"]] <- list(
    "designObj"=designObj[intersect(
      names(designObj),
      c("alpha", "relevanceTest", "relevanceTestSim", "nPlan", "testType",
        "testName", "parameter", "eType", "alternative", "h0", "sigma",
        "varEqual", "esMin", "K", "pilot", "note", "exact"))],
    "alphaMeta"=alphaMeta, "alphaRelevanceMeta"=alphaRelevanceMeta,
    "nuMin"=nuMin, "wantPaths"=wantPaths, "nPlanLimit"=nPlanLimit,
    "siteStop"=siteStop, "metaStop"=metaStop, "analysisType"=analysisType,
    "nEffMin"=nEffMin, "strataCol"=strataCol, "nStratumMin"=nStratumMin,
    "siteCol"=siteCol, "outcomeCol"=outcomeCol, "outcome2Col"=outcome2Col,
    "groupCol"=groupCol, "covariateCols"=covariateCols, "sigma"=sigma,
    "timeCol"=timeCol)

  class(res) <- "saviIpdMa"
  return(res)
}

#' Updates an individual participant data meta-analysis with new data
#'
#' Continues a \code{\link{saviIpdMa}} analysis with the participants that
#' came in since. Only the new rows are needed: the object keeps the sums of
#' each site. The result is the same as the analysis of all rows at once.
#'
#' The settings of the first call hold: the design, the thresholds, the
#' columns or the formula, siteStop and metaStop. The new rows may belong to
#' sites that the analysis does not have yet. The groups are those of the
#' first call. A meta-analysis that has stopped (with the default
#' \code{metaStop=TRUE}) does not analyse further data.
#'
#' @param object a 'saviIpdMa' object.
#' @param data a data frame with the new rows, with the same columns as the
#' data of the first call.
#' @param ... not used.
#'
#' @returns the updated 'saviIpdMa' object.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(c(40, 50, 45), 0.5, nSites=3)
#' dat <- dat[sample(nrow(dat)), ]
#' designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
#'
#' res <- saviIpdMa(dat[1:60, ], designObj, alphaMeta=1e-6)
#' res <- update(res, data=dat[61:150, ])
#' res <- update(res, data=dat[151:270, ])
#' res
#'
#' # The same as all rows at once
#' saviIpdMa(dat, designObj, alphaMeta=1e-6)$logMetaE
update.saviIpdMa <- function(object, data, ...) {
  if (length(list(...)) > 0)
    saviStop("Unused argument(s): ", paste(names(list(...)), collapse=", "))

  updateArgs <- object[["updateArgs"]]

  if (is.null(object[["state"]]) || is.null(updateArgs))
    saviStop("The object has no state. Please run saviIpdMa() again with ",
             "this version of the package, after which update() can be used.")

  if (missing(data) || !is.data.frame(data))
    saviStop("The new rows are given as a data frame: update(object, data=newRows).")

  state <- object[["state"]]
  state[["paths"]] <- object[["paths"]]

  formulaArgs <- object[["formulaArgs"]]

  if (is.null(formulaArgs)) {
    result <- do.call(saviIpdMa.data.frame,
                      c(list("dat"=data, "state"=state), updateArgs))
  } else {
    # Note: The formula builds the columns, thus, their names are not passed
    columnArgs <- c("siteCol", "outcomeCol", "outcome2Col", "groupCol",
                    "covariateCols", "timeCol", "strataCol")

    result <- do.call(saviIpdMa.formula, c(
      list("formula"=formulaArgs[["formula"]], "data"=data, "state"=state),
      updateArgs[setdiff(names(updateArgs), columnArgs)],
      formulaArgs[setdiff(names(formulaArgs), "formula")]))
  }

  return(result)
}

#' @rdname saviIpdMa
#' @export
saviIpdMa.formula <- function(formula, data, designObj, ..., siteCol="site",
                              timeCol=NULL) {
  if (missing(data) || !is.data.frame(data))
    saviStop("Please provide data, a data frame with the variables of the formula.")

  if (missing(designObj))
    saviStop("Please provide a designObj.")

  dots <- list(...)
  columnArgs <- c("outcomeCol", "outcome2Col", "groupCol", "covariateCols")

  if (any(names(dots) %in% columnArgs))
    saviStop("With a formula the columns are given by the formula, and not by ",
         paste(intersect(names(dots), columnArgs), collapse=", "), ".")

  parts <- parseIpdMaFormula(formula)
  formulaEnv <- environment(formula)

  getPart <- function(expr) {
    value <- eval(expr, data, formulaEnv)

    if (length(value) != nrow(data))
      saviStop("The term ", deparse(expr), " of the formula does not have one ",
           "value per row of data.")

    value
  }

  ## Check: The formula against the designObj ----
  #
  testType <- designObj[["testType"]]
  testName <- designObj[["testName"]]

  analysisType <- if (is.null(dots[["analysisType"]])) "auto" else
    dots[["analysisType"]]

  isCorrelation <- is.null(parts[["outcome"]])

  if (isCorrelation && identical(analysisType, "auto"))
    dots[["analysisType"]] <- "correlation"

  if (isCorrelation && !(dots[["analysisType"]] %in% "correlation"))
    saviStop("A formula without a left-hand side, ~ x + y | site, is for the ",
         'analysisType "correlation".')

  if (!isCorrelation && identical(analysisType, "correlation"))
    saviStop("For correlations use a formula without a left-hand side: ",
         "~ x + y | site, or ~ x + y + group | site for two groups.")

  nTerms <- length(parts[["terms"]])
  isOneWay <- identical(testType, "oneWay")

  internal <- list()

  if (isCorrelation) {
    nNeeded <- if (identical(testType, "twoSample")) 3 else 2

    if (nTerms != nNeeded)
      saviStop("For correlations with a ", testType, " designObj the formula ",
           "should be ", if (nNeeded==2) "~ x + y | site." else
             "~ x + y + group | site.")

    internal[["outcome"]] <- getPart(parts[["terms"]][[1]])
    internal[["outcome2"]] <- getPart(parts[["terms"]][[2]])

    if (nNeeded==3)
      internal[["group"]] <- getPart(parts[["terms"]][[3]])
  } else {
    internal[["outcome"]] <- getPart(parts[["outcome"]])

    isPairedFormula <- !is.null(parts[["outcome2"]])

    if (isPairedFormula != identical(testType, "paired"))
      saviStop('A designObj with testType "paired" needs a formula with ',
           "Pair(outcome, outcome2) ~ 1 | site, and the other way around.")

    if (isPairedFormula)
      internal[["outcome2"]] <- getPart(parts[["outcome2"]])

    needsGroup <- identical(testType, "twoSample") || isOneWay

    if (needsGroup && nTerms==0)
      saviStop("The designObj compares groups, but the formula has no group: ",
           "use outcome ~ group | site.")

    if (!needsGroup && nTerms > 0)
      saviStop('The designObj has testType "', testType, '", so the right-hand ',
           "side of the formula should be 1: outcome ~ 1 | site.")

    if (!isOneWay && nTerms > 1)
      saviStop("Covariates are only available with a designObj of ",
           "designSaviAncova(): the formula should be outcome ~ group | site.")

    if (needsGroup)
      internal[["group"]] <- getPart(parts[["terms"]][[1]])
  }

  ## The site and the time ----
  #
  if (!is.null(parts[["site"]])) {
    internal[["site"]] <- getPart(parts[["site"]])
  } else {
    if (!is.character(siteCol) || length(siteCol) != 1 ||
        !(siteCol %in% names(data)))
      saviStop("The formula has no site: use outcome ~ group | site, or let ",
           "siteCol be the name of the column with the site.")

    internal[["site"]] <- data[[siteCol]]
  }

  dat <- as.data.frame(internal, stringsAsFactors=FALSE)

  ## The covariates ----
  #
  covariateCols <- NULL

  if (isOneWay && nTerms > 1) {
    covariateTerms <- parts[["terms"]][-1]
    covariateCols <- vapply(covariateTerms, function(expr) {
      paste(deparse(expr), collapse="")
    }, character(1))

    for (i in seq_along(covariateTerms)) {
      value <- getPart(covariateTerms[[i]])

      if (!is.numeric(value))
        saviStop("The covariate ", covariateCols[i], " is not numeric.")

      dat[[covariateCols[i]]] <- value
    }
  }

  if (!is.null(timeCol)) {
    if (!is.character(timeCol) || length(timeCol) != 1 ||
        !(timeCol %in% names(data)))
      saviStop("timeCol should be the name of a column of data.")

    dat[[".time"]] <- data[[timeCol]]
  }

  # Note: The strata are a column of data, which is not part of the formula
  #
  originalStrataCol <- dots[["strataCol"]]

  if (!is.null(dots[["strataCol"]])) {
    strataCol <- dots[["strataCol"]]

    if (!is.character(strataCol) || length(strataCol) != 1 ||
        !(strataCol %in% names(data)))
      saviStop("strataCol should be the name of a column of data.")

    dat[[".strata"]] <- data[[strataCol]]
    dots[["strataCol"]] <- ".strata"
  }

  res <- do.call(saviIpdMa.data.frame,
                 c(list("dat"=dat, "designObj"=designObj,
                        "siteCol"="site", "outcomeCol"="outcome",
                        "outcome2Col"="outcome2", "groupCol"="group",
                        "covariateCols"=covariateCols,
                        "timeCol"=if (!is.null(timeCol)) ".time"),
                   dots))

  res[["settings"]][["formula"]] <- formula

  # Note: For update(), which builds the new rows with the same formula
  res[["formulaArgs"]] <- c(
    list("formula"=formula, "siteCol"=siteCol),
    if (!is.null(timeCol)) list("timeCol"=timeCol),
    if (!is.null(originalStrataCol)) list("strataCol"=originalStrataCol))
  res
}

#' Helper function: Splits the formula of saviIpdMa into its parts
#'
#' @param formula a formula of the form \code{outcome ~ group | site},
#' \code{outcome ~ 1 | site}, \code{Pair(outcome, outcome2) ~ 1 | site},
#' \code{outcome ~ group + covariate | site}, or \code{~ x + y | site}.
#'
#' @returns a list with the unevaluated expressions outcome, outcome2
#' (\code{NULL} if absent), terms (a list with the terms of the right-hand
#' side before the bar), and site (\code{NULL} if there is no bar).
#' @keywords internal
#'
#' @examples
#' safestats:::parseIpdMaFormula(sbp ~ arm + age | hospital)
#' safestats:::parseIpdMaFormula(Pair(pre, post) ~ 1 | hospital)
#' safestats:::parseIpdMaFormula(~ height + weight | hospital)
parseIpdMaFormula <- function(formula) {
  if (!inherits(formula, "formula"))
    saviStop("formula should be a formula, such as outcome ~ group | site.")

  hasLhs <- length(formula)==3
  rhs <- formula[[length(formula)]]

  site <- NULL

  if (is.call(rhs) && identical(rhs[[1]], as.name("|"))) {
    site <- rhs[[3]]
    rhs <- rhs[[2]]
  }

  outcome <- outcome2 <- NULL

  if (hasLhs) {
    lhs <- formula[[2]]

    if (is.call(lhs) && (identical(lhs[[1]], as.name("Pair")) ||
                         identical(lhs[[1]], as.name("cbind")))) {
      if (length(lhs) != 3)
        saviStop("For paired data use Pair(outcome, outcome2) ~ 1 | site.")

      outcome <- lhs[[2]]
      outcome2 <- lhs[[3]]
    } else {
      outcome <- lhs
    }
  }

  # Note: The terms of the right-hand side in the order in which they are
  # written, split at the top-level plus signs
  #
  splitPlus <- function(expr) {
    if (is.call(expr) && identical(expr[[1]], as.name("+")) && length(expr)==3)
      return(c(splitPlus(expr[[2]]), splitPlus(expr[[3]])))

    if (is.call(expr) && identical(expr[[1]], as.name("(")))
      return(splitPlus(expr[[2]]))

    list(expr)
  }

  termList <- splitPlus(rhs)
  isIntercept <- vapply(termList, function(expr) {
    is.numeric(expr) && length(expr)==1 && expr==1
  }, logical(1))

  termList <- termList[!isIntercept]

  isBad <- vapply(termList, function(expr) {
    is.numeric(expr) || (is.call(expr) && as.character(expr[[1]])[1] %in%
                           c("*", ":", "-", "|", "%in%", "^"))
  }, logical(1))

  if (any(isBad))
    saviStop("The right-hand side of the formula should be 1, or terms that are ",
         "joined by +, followed by | site. Interactions are not available.")

  list("outcome"=outcome, "outcome2"=outcome2, "terms"=termList, "site"=site)
}

#' Expands the paths of a savi IPD meta-analysis to a matrix
#'
#' \code{\link{saviIpdMa}()} stores the sample paths as one row per update of
#' a site. This function expands them to a matrix with one row for each site
#' (and one for the meta-analysis) and one column for each row of the data,
#' in which a value is repeated until the next update.
#'
#' @param x an object of class 'saviIpdMa' obtained from
#' \code{\link{saviIpdMa}()} with \code{wantPaths=TRUE}.
#' @param type either "eValue" (default) or "eRelevance".
#' @param wantMeta logical, if \code{TRUE} (default) then the last row, named
#' "meta", is the path of the meta e-value.
#'
#' @returns a matrix with the logarithm of the e-values. After the
#' meta-analysis stopped the paths stay at their last value.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(20, 1, nSites=2)
#' designObj <- designSaviT(0.7, testType="twoSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.05)
#'
#' logSamplePaths <- expandIpdMaPaths(res)
#' dim(logSamplePaths)
#' round(logSamplePaths[, 1:8], 2)
expandIpdMaPaths <- function(x, type=c("eValue", "eRelevance"), wantMeta=TRUE) {
  type <- match.arg(type)

  paths <- x[["paths"]]

  if (is.null(paths))
    saviStop("No paths available. Please run saviIpdMa() with wantPaths=TRUE.")

  sites <- x[["settings"]][["sites"]]
  nTotal <- x[["settings"]][["nTotal"]]

  siteColumn <- if (type=="eValue") "logE" else "logERelevance"
  metaColumn <- if (type=="eValue") "logMetaE" else "logMetaERelevance"

  fillForward <- function(index, values) {
    # Position of the last update at or before each column, 0 if none
    #
    lastUpdate <- findInterval(seq_len(nTotal), index)
    c(0, values)[lastUpdate+1L]
  }

  result <- matrix(0, nrow=length(sites)+wantMeta, ncol=nTotal,
                   dimnames=list(c(sites, if (wantMeta) "meta"), NULL))

  for (i in seq_along(sites)) {
    someRows <- which(as.integer(paths[["site"]])==i)
    result[i, ] <- fillForward(paths[["index"]][someRows],
                               paths[[siteColumn]][someRows])
  }

  if (wantMeta)
    result[length(sites)+1L, ] <- fillForward(paths[["index"]], paths[[metaColumn]])

  return(result)
}

# S3 methods ----

#' Print Method for Savi IPD Meta-Analysis Objects
#'
#' Printing objects of class 'saviIpdMa' modelled after
#' \code{\link{print.saviTest}()}. The focus is on the meta e-value and the
#' meta e-relevance value.
#'
#' @param x an object of class 'saviIpdMa' obtained from
#' \code{\link{saviIpdMa}()}.
#' @param digits number of significant digits to be used.
#' @param prefix string, passed to strwrap for displaying the method
#' components.
#' @param maxSites integer, the results per site are only printed if there
#' are at most maxSites sites. Default 10.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return No returned value, called for side effects.
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(100, 1, nSites=3)
#' designObj <- designSaviT(0.7, relevanceTest=TRUE, testType="twoSample")
#' saviIpdMa(dat, designObj, alphaMeta=0.02)
print.saviIpdMa <- function(x, digits = getOption("digits"), prefix = "\t",
                            maxSites=10, ...) {
  settings <- x[["settings"]]

  if (is.null(settings)) {
    print.default(x)
    return(invisible(x))
  }

  someDigits <- max(1L, digits - 2L)
  formatNumber <- function(value) format(value, digits = someDigits)

  analysisType <- settings[["analysisType"]]
  testType <- settings[["testType"]]
  relevanceTest <- isTRUE(settings[["relevanceTest"]])

  sites <- settings[["sites"]]
  nSites <- length(sites)

  if (analysisType=="ancova") {
    analysisName <- paste("Savi One-Way",
                          if (length(settings[["covariates"]]) > 0) "Ancova" else "Anova",
                          "IPD Meta-Analysis")
  } else {
    testName <- switch(analysisType, "t"="T-Test", "z"="Z-Test",
                       "correlation"="Correlation Test")

    analysisName <- paste(getNameTestType("testType"=testType, "testName"=testName),
                          "IPD Meta-Analysis")
  }

  cat("\n")
  cat(strwrap(analysisName, prefix = prefix), sep = "\n")
  cat("\n")

  ## Data ----
  #
  if (!is.null(settings[["formula"]]))
    cat("formula: ", paste(deparse(settings[["formula"]]), collapse=""),
        "\n", sep="")

  cat("data:  ", nSites, " sites, ", sum(x[["nSamples"]]), " of ",
      settings[["nTotal"]], " participants used\n", sep="")

  if (analysisType=="ancova")
    cat("groups: ", paste(settings[["groups"]], collapse=", "),
        if (length(settings[["covariates"]]) > 0)
          paste0("; covariates: ", paste(settings[["covariates"]], collapse=", ")),
        "\n", sep="")

  if (!is.null(settings[["strata"]]))
    cat("strata: ", paste(settings[["strata"]], collapse=", "),
        " (unweighted average of their means)\n", sep="")

  cat("\n")

  ## Meta-analysis ----
  #
  out <- character()

  parameter <- settings[["parameter"]]

  if (!is.null(parameter))
    out <- c(out, paste(names(parameter), "=", formatNumber(parameter)))

  if (!is.null(settings[["eType"]]))
    out <- c(out, paste("type", "=", settings[["eType"]]))

  if (!is.null(settings[["sigma"]]))
    out <- c(out, paste("sigma", "=", formatNumber(settings[["sigma"]])))

  cat(paste0("test: ", paste(out, collapse = ", "), sep="\n"))

  metaE <- exp(x[["logMetaE"]])
  metaThreshold <- 1/settings[["alphaMeta"]]

  cat("meta e-value =", formatNumber(metaE), ">= 1/alphaMeta =",
      formatNumber(metaThreshold), ":", metaE >= metaThreshold)
  cat("\n")

  if (relevanceTest) {
    metaERelevance <- exp(x[["logMetaERelevance"]])
    metaThresholdRelevance <- settings[["alphaRelevanceMeta"]]

    cat("meta e-relevance =", formatNumber(metaERelevance),
        "<= alphaRelevanceMeta =", formatNumber(metaThresholdRelevance), ":",
        metaERelevance <= metaThresholdRelevance)
    cat("\n")
  }

  cat("\n")

  if (analysisType=="ancova") {
    alternativeName <- paste(
      "at least one pairwise difference in",
      if (length(settings[["covariates"]]) > 0) "adjusted means" else "means",
      "is not equal to 0")
  } else if (analysisType=="correlation") {
    alternativeName <- paste(
      if (testType=="twoSample")
        "true difference in correlations ('x' minus 'y') is"
      else
        "true correlation is",
      switch(settings[["alternative"]],
             "twoSided"="not equal to 0",
             "greater"="greater than 0",
             "less"="less than 0"))
  } else {
    alternativeName <- getNameAlternative(
      "alternative"=settings[["alternative"]],
      "testType"=testType, "h0"=settings[["h0"]])
  }

  cat("alternative hypothesis:", alternativeName, "\n")

  if (relevanceTest && !is.null(settings[["relevanceParameter"]]))
    cat("relevance hypothesis: effect size at least",
        formatNumber(abs(settings[["relevanceParameter"]])), "\n")

  metaDecision <- switch(as.character(x[["metaStopDecision"]]),
                         "1"="stopped in favour of the alternative",
                         "-1"="stopped as the effect is smaller than relevant",
                         "0"=if (isFALSE(settings[["metaStop"]]))
                           "no stopping at the level of the meta-analysis (metaStop=FALSE),"
                         else "did not stop")

  cat("meta-analysis: ", metaDecision, " after ", x[["nUsed"]],
      " of ", settings[["nTotal"]], " participants\n", sep="")

  cat("\n")

  ## Sites ----
  #
  stopDecision <- x[["stopDecision"]]

  out <- paste("e-value >= 1/alpha =", formatNumber(1/settings[["alpha"]]), "at",
               sum(stopDecision==1), "of", nSites)

  if (relevanceTest)
    out <- paste0(out, ", e-relevance <= alphaRelevance = ",
                  formatNumber(settings[["alphaRelevance"]]), " at ",
                  sum(stopDecision==-1), " of ", nSites)

  cat("sites: ", out, "\n", sep="")

  if (nSites <= maxSites) {
    siteTable <- data.frame("n"=x[["nSamples"]],
                            "eValue"=exp(x[["logEValues"]]))

    if (relevanceTest)
      siteTable[["eRelevance"]] <- exp(x[["logERelevance"]])

    # Note: Only with siteStop=TRUE a site that reaches a threshold stops
    #
    statusName <- if (isTRUE(settings[["siteStop"]])) "stopped" else "threshold"
    siteTable[[statusName]] <- c("no relevant effect", "no", "effect")[stopDecision+2L]
    rownames(siteTable) <- sites

    print(siteTable, digits = someDigits)
  }

  cat("\n")

  return(invisible(x))
}

#' Plots the sample paths of a savi IPD meta-analysis
#'
#' Plots the evidence, that is, the meta e-value and the e-values of the
#' sites, as a function of the number of participants that came in, in the
#' style of \code{\link{plot.saviTest}()} and \code{\link{plot.saviDesign}()}.
#' If a relevance test was run, then by default the meta e-relevance value and
#' the e-relevance values of the sites are shown in a second panel below the
#' first.
#'
#' The thick line is the meta e-value (meta e-relevance value), and the solid
#' horizontal line its threshold 1/alphaMeta (alphaRelevanceMeta). The thin
#' lines are the sites, and the dotted horizontal line their threshold 1/alpha
#' (alphaRelevance). The paths are step functions, as an e-value only changes
#' when a participant of that site comes in.
#'
#' As in \code{\link{plot.saviDesign}()} the colour of a path shows its
#' outcome, not which quantity it is. A path that does not reach its threshold
#' is green. An e-value that reaches its threshold is blue, and an e-relevance
#' value that falls to its threshold is yellow. The first time a path reaches
#' its threshold is marked with a square, as in \code{\link{plot.saviDesign}()}.
#' Only an e-value that is large, and an e-relevance value that is small lead
#' to a conclusion. Hence, a large e-relevance value, and a small e-value are
#' not emphasised: these paths stay green, and their panels have no threshold
#' on that side. The shaded region is the region in which the meta-analysis
#' leads to a conclusion.
#'
#' With many sites, by default more than 12, the sites that do not reach their
#' threshold are summarised by a band, which runs from the smallest to the
#' largest of their values. The sites that do reach their threshold are still
#' shown as lines, with their names.
#'
#' The plot is drawn by the code that also draws \code{\link{plot.saviMa}()},
#' and its look is set by \code{\link{saviMetaPlotStyle}()}.
#'
#' As \code{\link{plot.saviTest}()} the function sets the 'safestats' plot
#' options, see \code{\link{setSafeStatsPlotOptionsAndReturnOldOnes}()}. With
#' two panels it sets \code{par(mfrow=c(2, 1))}, which is reset afterwards.
#'
#' @param x an object of class 'saviIpdMa' obtained from
#' \code{\link{saviIpdMa}()} with \code{wantPaths=TRUE}.
#' @param type either "both" (default), "eValue", or "eRelevance". Without a
#' relevance test "both" equals "eValue". With a relevance test "both" yields
#' two panels.
#' @param main character string for the title of plot
#' @param xlab character string for the x-axis
#' @param ylab character string for the y-axis
#' @param xlim vector of length 2 specifying the range of the x-axis
#' @param log a character string as in \code{\link[graphics]{plot.default}()}:
#' "y" (default) if the vertical axis is to be logarithmic, "x" if the
#' horizontal axis is to be logarithmic, "xy" or "yx" if both are, and "" if
#' neither is.
#' @param ylim vector of length 2 specifying the range of the vertical axis,
#' in terms of the e-values. With two panels it is used for both.
#' @param lwd The line width of the paths of the sites that reach their
#' threshold, a positive number, defaulting to 2. The meta paths are twice as
#' wide, the other site paths are thinner.
#' @param cex size of the labels
#' @param pch An integer specifying the symbol that marks where a path
#' reaches its threshold, by default a square.
#' @param overColour,overColourBorder,underColour,underColourBorder,continueColour,continueColourBorder
#' colours, see \code{\link{saviMetaPlotStyle}()}. Default \code{NULL} takes
#' them from the style.
#' @param style a list obtained from \code{\link{saviMetaPlotStyle}()}.
#' Default \code{NULL} uses \code{getOption("safestats.metaPlotStyle")}, and
#' if that is not set the default style.
#' @param sitePaths how the sites are shown: "lines" for a line per site,
#' "band" for a band that summarises the sites that do not reach their
#' threshold, with lines for the sites that do, "none" for the meta paths
#' only, and "auto" (default) for "band" if there are many sites and "lines"
#' otherwise.
#' @param wantSitePaths logical, if \code{FALSE} then the sites are not shown,
#' as \code{sitePaths="none"}. Default \code{TRUE}.
#' @param wantSiteThresholds logical, if \code{TRUE} (default) then the
#' threshold of the sites is shown as a dotted line.
#' @param wantSiteLabels logical, if \code{TRUE} then the names of the sites
#' are shown at the end of their paths, if \code{FALSE} none are. Default
#' \code{NULL} shows all names if there are at most 12 sites, and otherwise
#' only those of the sites that reach their threshold.
#' @param wantRegions logical, if \code{TRUE} (default) then the region in
#' which the meta-analysis leads to a conclusion is shaded.
#' @param wantLegend logical, if \code{TRUE} (default) then the meta e-value
#' (meta e-relevance value) and whether its threshold was reached at any time
#' are shown above each panel.
#' @param legendAdj no longer used.
#' @param legendCexFactor numeric, size of the legend relative to cex.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns nothing just plots
#' @export
#'
#' @examples
#' set.seed(1)
#' dat <- generateIpdData(100, 1, nSites=3)
#' designObj <- designSaviT(0.7, relevanceTest=TRUE, testType="twoSample")
#' res <- saviIpdMa(dat, designObj, alphaMeta=0.02)
#'
#' plot(res)
#' plot(res, type="eValue")
#' plot(res, type="eValue", log="xy")
#' plot(res, wantSitePaths=FALSE)
#'
#' # Many sites: a band, and lines for the sites that reach their threshold
#' set.seed(2)
#' datMany <- generateIpdData(100, 0.3, nSites=20)
#' resMany <- saviIpdMa(datMany, designObj, alphaMeta=0.001)
#' plot(resMany, type="eValue")
plot.saviIpdMa <- function(x, type=c("both", "eValue", "eRelevance"),
                           main=NULL, xlab=NULL, ylab=NULL,
                           xlim=NULL, ylim=NULL, log="y",
                           lwd=2, cex=1.3, pch=15,
                           overColour=NULL, overColourBorder=NULL,
                           underColour=NULL, underColourBorder=NULL,
                           continueColour=NULL, continueColourBorder=NULL,
                           style=NULL,
                           sitePaths=c("auto", "lines", "band", "none"),
                           wantSitePaths=TRUE, wantSiteThresholds=TRUE,
                           wantSiteLabels=NULL, wantRegions=TRUE,
                           wantLegend=TRUE,
                           legendAdj=NULL, legendCexFactor=0.85,
                           ...) {
  type <- match.arg(type)
  sitePaths <- match.arg(sitePaths)

  paths <- x[["paths"]]

  if (is.null(paths)) {
    warning("Can't plot. No paths available, please run saviIpdMa() with wantPaths=TRUE.")
    return(invisible(NULL))
  }

  settings <- x[["settings"]]
  relevanceTest <- isTRUE(settings[["relevanceTest"]])

  if (type=="eRelevance" && !relevanceTest) {
    warning("Can't plot. No relevance test was run.")
    return(invisible(NULL))
  }

  checkSaviMetaPlotLog(log)

  if (!isTRUE(wantSitePaths))
    sitePaths <- "none"

  style <- resolveSaviMetaPlotStyle(
    style, "overColour"=overColour, "overColourBorder"=overColourBorder,
    "underColour"=underColour, "underColourBorder"=underColourBorder,
    "continueColour"=continueColour,
    "continueColourBorder"=continueColourBorder)

  wantE <- type %in% c("both", "eValue")
  wantRelevance <- relevanceTest && type %in% c("both", "eRelevance")

  siteNames <- as.character(settings[["sites"]])
  siteIndex <- as.integer(paths[["site"]])

  # Note: The paths are stored on the log scale and shown as e-values
  #
  makePanel <- function(siteColumn, metaColumn, ...) {
    siteValues <- logEToPlotValue(paths[[siteColumn]])

    units <- lapply(seq_along(siteNames), function(i) {
      someRows <- which(siteIndex==i)
      list("name"=siteNames[i], "x"=paths[["index"]][someRows],
           "y"=siteValues[someRows])
    })

    list("metaX"=paths[["index"]],
         "metaY"=logEToPlotValue(paths[[metaColumn]]),
         "units"=units, "unitType"="paths", "unitWord"="site", ...)
  }

  panels <- list()

  if (wantE)
    panels[["eValue"]] <- makePanel(
      "logE", "logMetaE",
      "metaThreshold"=1/settings[["alphaMeta"]],
      "unitThreshold"=1/settings[["alpha"]], "upper"=TRUE,
      "metaValue"=exp(x[["logMetaE"]]),
      "ylab"="e-value", "metaName"="Meta e-value",
      "thresholdName"="1/alphaMeta", "conclusionLabel"="reject the null")

  if (wantRelevance)
    panels[["eRelevance"]] <- makePanel(
      "logERelevance", "logMetaERelevance",
      "metaThreshold"=settings[["alphaRelevanceMeta"]],
      "unitThreshold"=settings[["alphaRelevance"]], "upper"=FALSE,
      "metaValue"=exp(x[["logMetaERelevance"]]),
      "ylab"="e-relevance", "metaName"="Meta e-relevance",
      "thresholdName"="alphaRelevanceMeta", "conclusionLabel"="not relevant")

  plotSaviMetaPanels(
    panels, "xEnd"=x[["nUsed"]], "log"=log, "main"=main, "xlab"=xlab,
    "ylab"=ylab, "xlim"=xlim, "ylim"=ylim, "lwd"=lwd, "cex"=cex, "pch"=pch,
    "style"=style, "unitDisplay"=sitePaths,
    "wantUnitThresholds"=wantSiteThresholds,
    "wantUnitLabels"=wantSiteLabels, "wantRegions"=wantRegions,
    "wantLegend"=wantLegend, "legendCexFactor"=legendCexFactor, ...)

  return(invisible(NULL))
}
