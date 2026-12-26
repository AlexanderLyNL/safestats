# Design fnts for the savi one-way anova and ancova -------

#' First-order optimal scaling g of the Gaussian mixed savi anova and ancova
#'
#' Computes the (approximately) growth-rate optimal parameter g of the
#' labelling-invariant Gaussian prior \eqn{N(0, g J)} from the first-order
#' optimality results of Ly, Boehm and Koolen (preprint), that is, Eq. (23)
#' when sigma is known and Eq. (34) when sigma is unknown:
#' \deqn{g = \frac{2}{K} \delta' A \delta (1 + \frac{2}{n}) + \frac{4}{K n}
#' \left( tr[A Q^{-1}] - (K-1) \frac{\delta' A Q^{-1} A \delta}{\delta' A \delta} \right),}
#' where the factor \eqn{1 + 2/n} is only present when sigma is unknown. With
#' p nuisance covariates the factor is \eqn{1 + 2/(n-p)}, because the ancova
#' e-value is that of an anova with n replaced by n-p: the exponent is
#' (n-p-1)/2 and the residual degrees of freedom are n-p-K. The matrix nQ is
#' then the adjusted \eqn{L' M L}, which at the design stage is approximated
#' by (n-p)Q, with Q the unadjusted matrix implied by nPlan. This is the
#' expected value of \eqn{L' M L}, up to O(1), when the covariates are
#' unrelated to the groups. Hence, n is replaced by n-p throughout.
#'
#' The leading term \eqn{\frac{2}{K} \delta' A \delta} equals the mean of the
#' squared standardised pairwise mean differences
#' \eqn{((\mu_k - \mu_l)/\sigma)^2} over all K(K-1)/2 pairs of groups. Hence,
#' for K=2 it is deltaMin^2, the parameter of the savi eGauss z- and t-test. The
#' leading term is used on its own when nPlan is not given. It is exact when sigma
#' is known and the design is balanced.
#'
#' @section A single number for deltaMin:
#' If deltaMin is specified as a single number, then it is interpreted
#' as the K-1 vector \code{c(deltaMin, 0,..,0)} and \deqn{g = \frac{2}{K} deltaMin^2},
#' thus, optimised to the case where only one pair differs by deltaMin. If specific
#' differences are expected, provide deltaMin as a vector with the standardised
#' differences of group 1 with the other groups. For instance, \code{deltaMin=c(0.5, 1)}
#' states that group 1 differs 0.5 from group 2 and 1 from group 3. The parameter
#' g is then the mean squared pairwise difference of that configuration, here
#' \code{(0.25 + 1 + 0.25)/3 = 0.5}.
#'
#' Back to the case with deltaMin > 0 a single number. The position
#' of the single non-zero entry does not matter: We get the same g for
#' \code{c(0, deltaMin,..,0)}. In fact, we get \eqn{g = 2 deltaMin^2/K}
#' for all deltaMin vectors on an ellipsoid that passes through deltaMin on
#' every axis, that is, through each point at which a single
#' \eqn{\delta_k} is plus or minus deltaMin and the others are zero, for
#' every K. Under the prior each pairwise standardised difference is
#' marginally normal with mean zero and standard deviation \eqn{deltaMin \sqrt{2/K}}.
#'
#' If the number of groups can change during the experiment, compute g
#' once for the largest number of groups that is planned, and keep it
#' fixed. A group without observations does not contribute to the e-value,
#' so that with a fixed g groups can be added or stopped.
#'
#' Previously a single number was the root mean square of all pairwise
#' standardised differences, \eqn{g = deltaMin^2}. The two agree
#' for K=2. The vignette on network meta-analysis has a figure of both.
#'
#' @param deltaMin either (1) a single number > 0, the minimal relevant
#' standardised mean difference of one group with the other groups, see the
#' section on a single number below, which requires K, or (2) a numeric
#' vector of length
#' K-1 with the standardised mean differences
#' \eqn{(\mu_1 - \mu_k)/\sigma} of group 1 with the groups k=2, ..., K.
#' @param K integer >= 2, the number of groups. Only needed when deltaMin is a
#' single number.
#' @param nPlan optional vector of K planned sample sizes, one per group, or
#' a single number representing the planned total sample size of a balanced
#' design. Default \code{NULL} yields the leading term only.
#' @param sigmaKnown logical, \code{TRUE} if the population standard deviation
#' is taken to be known. Default \code{FALSE}.
#' @param deltaMinRule what a single number for deltaMin means when there
#' are more than two groups. With "worstCase" (default) g is tuned to the
#' weakest signal among all configurations in which at least one pair of
#' groups differs by deltaMin: one group at 0, one at deltaMin and the
#' other K-2 groups halfway, so that g = deltaMin^2/(K-1). The latter is the
#' conservative choice if deltaMin is the smallest pairwise difference worth
#' detecting; it is the same as deltaMin=deltaMin*c(1, 1/2, ..., 1/2).
#' With "oneGroup" one group differs by deltaMin from all the others, which
#' are equal, so that g = 2*deltaMin^2/K. Ignored if deltaMin is a vector.
#' @param p integer >= 0, the number of nuisance covariates (without the
#' constant) of an ancova. Default 0 for the anova.
#'
#' @returns a list with the parameter g, its leading term gLeading, the root
#' mean square pairwise standardised mean difference deltaRms, the vector
#' deltaVec (\code{NULL} if deltaMin is a single number), K, and a note.
#' @export
#'
#' @examples
#' # One of 3 groups differs 0.5 standard deviations from the other two:
#' # g = 2/3*0.5^2
#' computeGAnova(0.5, K=3)
#'
#' # Group 1 differs 0.5 from group 2 and 1 from group 3
#' computeGAnova(c(-0.5, -1))
#'
#' # With the finite sample correction for an unbalanced design
#' computeGAnova(c(-0.5, -1), nPlan=c(20, 30, 50))
computeGAnova <- function(deltaMin, K=NULL, nPlan=NULL, sigmaKnown=FALSE, p=0L,
                          deltaMinRule=c("worstCase", "oneGroup")) {
  deltaMinRule <- match.arg(deltaMinRule)

  if (!is.numeric(deltaMin) || length(deltaMin) < 1L || anyNA(deltaMin))
    saviStop("deltaMin should be a number, or a numeric vector of length K-1")

  note <- NULL
  deltaVec <- NULL

  if (length(deltaMin)==1L && (is.null(K) || K > 2L)) {
    if (is.null(K))
      saviStop("Please provide the number of groups K, or provide deltaMin as ",
           "a vector of length K-1")

    if (deltaMinRule=="worstCase") {
      # Note: Among all configurations in which at least one pair of groups
      # differs by deltaMin, the one with the smallest signal has one group
      # at 0, one at deltaMin and the K-2 others halfway. This yields
      # g = deltaMin^2/(K-1), and is treated as the corresponding vector
      #
      deltaVec <- as.vector(deltaMin)*c(1, rep(1/2, K-2L))
    }

    # Note: A single number is the standardised difference of one group
    # with all the other groups, which are equal to each other. K-1 of the
    # K(K-1)/2 pairs then differ by deltaMin, so the mean squared pairwise
    # difference is 2/K*deltaMin^2. The same as deltaMin*c(1, 0, ..., 0)
    # and deltaMin*c(1, 1, ..., 1)
    #
    deltaRms <- abs(deltaMin)*sqrt(2/K)
  } else {
    if (is.null(K))
      K <- length(deltaMin)+1L

    if (length(deltaMin) != K-1L)
      saviStop("deltaMin has length ", length(deltaMin), ", but K-1=", K-1L)

    deltaVec <- as.vector(deltaMin)
  }

  if (K < 2L)
    saviStop("The number of groups K should be at least 2")

  # A: ones on the diagonal and -1/(K-1) elsewhere
  #
  A <- K/(K-1)*diag(K-1L) - matrix(1/(K-1), nrow=K-1L, ncol=K-1L)

  if (!is.null(deltaVec)) {
    # (also for the least favourable configuration of a single deltaMin)
    deltaADelta <- as.numeric(t(deltaVec) %*% A %*% deltaVec)
    deltaRms <- sqrt(2/K*deltaADelta)
  }

  if (deltaRms <= 0)
    saviStop("deltaMin should describe at least one non-zero mean difference")

  # Leading term: 2/K delta' A delta, mean squared pairwise difference
  #
  gLeading <- deltaRms^2
  g <- gLeading

  if (!is.null(nPlan)) {
    if (length(nPlan)==1L)
      nPlan <- rep(nPlan/K, K)

    if (length(nPlan) != K)
      saviStop("nPlan should be the total sample size, or a vector of K=", K,
           " sample sizes")

    if (any(nPlan <= 0))
      saviStop("All planned sample sizes should be positive")

    nPlus <- sum(nPlan)
    qVec <- nPlan/nPlus
    isBalanced <- isTRUE(all.equal(qVec, rep(1/K, K), check.attributes=FALSE))

    # Note: The ancova with p covariates is the anova with n replaced by
    # n - p: exponent (n-p-1)/2 and residual degrees of freedom n-p-K
    #
    if (nPlus - p <= 0)
      saviStop("The planned total sample size should exceed the number of ",
           "covariates p")

    if (!isTRUE(sigmaKnown))
      g <- gLeading*(1+2/(nPlus-p))

    if (!isBalanced) {
      if (is.null(deltaVec)) {
        note <- paste("The correction for the unbalanced design depends on",
                      "the direction of the effect, and is not included.",
                      "Provide deltaMin as a vector of length K-1 to include it.")
      } else {
        qRest <- qVec[-1L]
        Q <- diag(qRest, nrow=K-1L) - qRest %*% t(qRest)
        AQInv <- A %*% solve(Q)

        # Note: The adjusted L'ML is approximated by (n-p) Q, its value (up
        # to O(1)) for covariates that are unrelated to the groups
        #
        correctionTerm <- 4/(K*(nPlus-p))*
          (sum(diag(AQInv)) -
             (K-1)*as.numeric(t(deltaVec) %*% AQInv %*% A %*% deltaVec)/deltaADelta)

        g <- g + correctionTerm
      }
    }

    if (g <= 0) {
      g <- gLeading
      note <- paste("The finite sample correction resulted in a non-positive",
                    "g. The leading term is used instead.")
    }
  }

  result <- list("parameter"=g, "gLeading"=gLeading, "deltaRms"=deltaRms,
                 "deltaVec"=deltaVec, "K"=K, "note"=note)
  return(result)
}

#' Design a Safe Anytime-Valid One-Way Anova
#'
#' Sets the parameter g of the labelling-invariant Gaussian mixed savi anova
#' of \code{\link{saviAnovaOne}()} with the first-order optimality results of
#' Ly, Boehm and Koolen (preprint), see \code{\link{computeGAnova}()}. Still in
#' beta stage.
#'
#' The design follows the scenarios of \code{\link{designSaviT}()}:
#' \describe{
#'   \item{Scenario 1.a}{Goal: the planned sample size. Given: deltaMin and
#'   power. Studies are simulated under deltaMin, and the planned total
#'   sample size is the power-quantile of the total sample sizes at which
#'   the e-value first reaches 1/alpha, see
#'   \code{\link{sampleStoppingTimesSaviAnova}()}.}
#'   \item{Scenario 1.b}{Goal: an optimal E-variable. Given: deltaMin only.}
#'   \item{Scenario 2}{Goal: the power. Given: deltaMin and nPlan. The power
#'   is the proportion of simulated studies that stop within nPlan. nPlan is
#'   also used for the finite sample correction of g.}
#'   \item{Scenario 3}{Goal: the minimal effect size. Given: nPlan and power.
#'   The standardised effect at which nPlan gives the power, in the sense of
#'   deltaMinRule, found by simulation.}
#'   \item{Scenario 3.b}{Goal: an E-variable. Given: nPlan only. The parameter
#'   g that gives the narrowest confidence intervals of the pairwise
#'   differences at nPlan, see \code{\link{computeGAnovaNPlan}()}.}
#' }
#' The minimal effect size can be given as deltaMin, as Cohen's f
#' (\code{cohensF}) or as eta squared (\code{etaSq}), see
#' \code{\link{computeAnovaEffectSizes}()} for how they relate. The design
#' holds and prints all of them, and the plot shows the one that was given.
#' The sample sizes refer to the total over the groups: participants arrive
#' one by one, are assigned to a group at random, and the e-value is computed
#' after each of them. \code{nPlan} holds the planned sample size per group.
#' Each simulated study draws its own allocation sequence, so the power is
#' that of the design averaged over the random assignment.
#'
#' With \code{wantSampling=FALSE} nothing is simulated: the design then only
#' sets g (scenario 1.b), with the finite sample correction if nPlan is given.
#'
#' @inheritParams computeGAnova
#' @inheritParams designSaviT
#' @param power numeric in (0, 1), the targeted power, see the scenarios.
#' @param cohensF numeric > 0, the minimal effect size as Cohen's f, instead
#' of deltaMin.
#' @param etaSq numeric in (0, 1), the minimal effect size as eta squared,
#' for the ancova partial eta squared, instead of deltaMin.
#' @param ratio numeric vector of length K, the relative sizes of the
#' groups in scenario 1.a, that is, the allocation probabilities up to a
#' constant. Default \code{NULL} for equal allocation. With nPlan the sizes
#' follow from nPlan.
#' @param allocation "simple" (default): each simulated participant is
#' assigned independently with the allocation probabilities. "block":
#' permuted blocks of K participants, one of each group, for equal
#' allocation.
#' @param nSim integer > 0, the number of simulated studies.
#' @param seed optional seed for the simulations. The state of the random
#' number generator of the session is restored afterwards.
#' @param pb logical, if \code{TRUE} (default) a progress bar is shown for
#' long computations.
#' @param wantSamplePaths logical, if \code{TRUE} (default) the e-values of
#' the simulated studies are kept in the design, for \code{plot()}.
#' @param deltaTrue the true standardised effect with which the studies are
#' simulated, as in \code{\link{generateAnovaData}()}. Default \code{NULL}
#' for deltaMin.
#' @param nBoot integer > 0, the number of bootstrap samples for the
#' standard errors of the simulated quantities.
#' @param wantSampling logical, if \code{FALSE} no studies are simulated.
#' Default \code{TRUE}.
#' @param highN integer, the largest total sample size that is tried in
#' scenario 1.a.
#' @param lowDelta,highDelta numeric, the range in which the minimal effect
#' size is searched in scenario 3.
#' @param parameter optional numeric > 0, the parameter g. Default \code{NULL}
#' sets g based on deltaMin.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return Returns an object of class 'saviDesign', a list containing at least
#' the following components:
#'
#' \describe{
#'   \item{parameter}{the savi test defining parameter g.}
#'   \item{esMin}{the root mean square of the standardised pairwise mean
#'   differences implied by deltaMin. For a single number deltaMin this is
#'   \code{deltaMin*sqrt(2/K)}.}
#'   \item{deltaMinVec}{deltaMin if provided as a vector of length K-1.}
#'   \item{K}{the number of groups.}
#'   \item{alpha}{the tolerable type I error provided by the user.}
#'   \item{testName}{"Anova".}
#'   \item{call}{the expression with which this function is called.}
#' }
#'
#' @export
#'
#' @examples
#' # Scenario 1.b: Goal: an E-variable
#' designObj <- designSaviAnova(deltaMin=0.5, K=3)
#' designObj
#'
#' # Scenario 1.a: Goal: the planned sample size
#' designObj <- designSaviAnova(deltaMin=0.8, K=3, power=0.8, nSim=100, seed=1)
#' designObj
#' plot(designObj)
#'
#' # Scenario 2: Goal: the power of 30 participants per group
#' designSaviAnova(deltaMin=0.8, nPlan=c(30, 30, 30), nSim=100, seed=1)
#'
#' # Scenario 3: Goal: the effect that 30 per group detect with 80% power
#' designSaviAnova(nPlan=c(30, 30, 30), power=0.8, nSim=100, seed=1)
#'
#' # Scenario 3.b: Goal: an E-variable for 30 per group
#' designSaviAnova(nPlan=c(30, 30, 30))
#'
#' # The effect as Cohen's f, or as eta squared
#' designSaviAnova(cohensF=0.25, K=3)
#' designSaviAnova(etaSq=0.06, K=3, power=0.8, nSim=100, seed=1)
#'
#' # Group 1 differs 0.5 from group 2 and 1 from group 3
#' designObj <- designSaviAnova(deltaMin=c(-0.5, -1))
#'
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   height = c(
#'     c(12, 14, 11, 13, 12, 15, 13, 11, 14, 12), # Control group
#'     c(18, 20, 19, 22, 21, 20, 17, 19, 21, 23), # Fertiliser A group
#'     c(15, 17, 16, 15, 18, 14, 16, 17, 15, 16)  # Fertiliser B group
#'   )
#' )
#'
#' saviAnovaOne(height ~ treatment, data = plantData,
#'               designObj=designObj)
designSaviAnova <- function(
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05,
    K=NULL, sigmaKnown=FALSE, parameter=NULL,
    deltaMinRule=c("worstCase", "oneGroup"),
    deltaTrue=NULL, ratio=NULL, allocation=c("simple", "block"),
    nSim=1e3L, nBoot=nSim, seed=NULL, pb=TRUE, wantSamplePaths=TRUE,
    wantSampling=TRUE, highN=1e4L, lowDelta=0.01, highDelta=3, cohensF=NULL, etaSq=NULL, ...) {

  deltaMinRule <- match.arg(deltaMinRule)
  allocation <- match.arg(allocation)

  result <- designSaviAnovaHelper(
    "deltaMinRule"=deltaMinRule,
    "deltaMin"=deltaMin, "power"=power, "nPlan"=nPlan, "alpha"=alpha,
    "K"=K, "sigmaKnown"=sigmaKnown, "parameter"=parameter,
    "testName"="Anova", "p"=0L, "deltaTrue"=deltaTrue, "ratio"=ratio,
    "allocation"=allocation, "nSim"=nSim, "nBoot"=nBoot, "seed"=seed,
    "pb"=pb, "wantSamplePaths"=wantSamplePaths, "wantSampling"=wantSampling,
    "highN"=highN, "lowDelta"=lowDelta, "highDelta"=highDelta, "cohensF"=cohensF, "etaSq"=etaSq)

  result[["call"]] <- sys.call()
  return(result)
}

#' Design a Safe Anytime-Valid One-Way Ancova
#'
#' Sets the parameter g of the labelling-invariant Gaussian mixed savi ancova
#' of \code{\link{saviAncovaOne}()} with the first-order optimality results of
#' Ly, Boehm and Koolen (preprint), see \code{\link{computeGAnova}()}. By
#' Theorem 4.2 the approximately optimal g of the ancova is that of the anova
#' with n replaced by n-p in the finite sample factor, and with the mean
#' differences standardised by the residual standard deviation, that is, the
#' standard deviation given the covariates. Still in beta stage.
#'
#' The scenarios are those of \code{\link{designSaviAnova}()}: 1.a (deltaMin
#' and power give nPlan), 1.b (deltaMin only), 2 (deltaMin and nPlan give the
#' power), 3 (nPlan and power give deltaMin) and 3.b (nPlan only). The simulated studies have p
#' covariates. Their slopes and correlation do not matter for the design, see
#' \code{\link{sampleStoppingTimesSaviAncova}()}.
#'
#' @inheritParams designSaviAnova
#' @param deltaMin as in \code{\link{computeGAnova}()}, but with the mean
#' differences adjusted for the covariates, and standardised by the residual
#' standard deviation.
#' @param p integer >= 0, the number of nuisance covariates (without the
#' constant). Default 1. Only affects g when nPlan is given.
#'
#' @return Returns an object of class 'saviDesign', see
#' \code{\link{designSaviAnova}()}, with testName "Ancova" and in addition p.
#' @export
#'
#' @examples
#' # Scenario 1.b: Goal: an E-variable
#' designObj <- designSaviAncova(deltaMin=0.5, K=3, p=2)
#' designObj
#'
#' # Scenario 1.a: Goal: the planned sample size
#' designSaviAncova(deltaMin=0.8, K=3, p=2, power=0.8, nSim=100, seed=1)
#'
#' set.seed(1)
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   sunHours = round(runif(30, 4, 10), 1)
#' )
#' plantData[["height"]] <- 10 + c(0, 6, 3)[plantData[["treatment"]]] +
#'   0.8*plantData[["sunHours"]] + rnorm(30)
#'
#' saviAncovaOne(height ~ treatment + sunHours, data = plantData,
#'                designObj=designObj)
designSaviAncova <- function(
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05,
    K=NULL, p=1L, sigmaKnown=FALSE, parameter=NULL,
    deltaMinRule=c("worstCase", "oneGroup"),
    deltaTrue=NULL, ratio=NULL, allocation=c("simple", "block"),
    nSim=1e3L, nBoot=nSim, seed=NULL, pb=TRUE, wantSamplePaths=TRUE,
    wantSampling=TRUE, highN=1e4L, lowDelta=0.01, highDelta=3, cohensF=NULL, etaSq=NULL, ...) {

  deltaMinRule <- match.arg(deltaMinRule)
  allocation <- match.arg(allocation)

  if (length(p) != 1L || p < 0)
    saviStop("The number of covariates p should be a non-negative integer")

  result <- designSaviAnovaHelper(
    "deltaMinRule"=deltaMinRule,
    "deltaMin"=deltaMin, "power"=power, "nPlan"=nPlan, "alpha"=alpha,
    "K"=K, "sigmaKnown"=sigmaKnown, "parameter"=parameter,
    "testName"="Ancova", "p"=p, "deltaTrue"=deltaTrue, "ratio"=ratio,
    "allocation"=allocation, "nSim"=nSim, "nBoot"=nBoot, "seed"=seed,
    "pb"=pb, "wantSamplePaths"=wantSamplePaths, "wantSampling"=wantSampling,
    "highN"=highN, "lowDelta"=lowDelta, "highDelta"=highDelta, "cohensF"=cohensF, "etaSq"=etaSq)

  result[["call"]] <- sys.call()
  return(result)
}

#' Helper function to design a savi one-way anova or ancova
#'
#' @inheritParams designSaviAncova
#' @param testName character string, either "Anova" or "Ancova".
#'
#' @return an object of class 'saviDesign'
designSaviAnovaHelper <- function(
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05, K=NULL, sigmaKnown=FALSE, parameter=NULL,
    testName=c("Anova", "Ancova"), p=0L, deltaMinRule="worstCase", deltaTrue=NULL, ratio=NULL,
    allocation="simple", nSim=1e3L, nBoot=nSim, seed=NULL, pb=TRUE, wantSamplePaths=TRUE,
    wantSampling=TRUE, highN=1e4L, lowDelta=0.01, highDelta=3, cohensF=NULL, etaSq=NULL) {

  checkSaviInput(alpha > 0, alpha < 1)
  testName <- match.arg(testName)
  p <- as.integer(p)

  if (!is.null(power))
    checkSaviInput(power > 0, power < 1)

  ## The scenario ----
  #
  nMinEffects <- sum(!is.null(deltaMin), !is.null(cohensF), !is.null(etaSq))

  if (nMinEffects > 1L)
    saviStop("Please provide the minimal effect size in one way only: ",
             "deltaMin, cohensF or etaSq.")

  hasMinEffect <- nMinEffects==1L
  hasEffect <- hasMinEffect || !is.null(parameter)
  esType <- if (!is.null(cohensF)) "cohensF" else if (!is.null(etaSq)) "etaSq" else "deltaMin"

  if (hasMinEffect && !is.null(power) && !is.null(nPlan))
    saviStop("Can't design: a minimal effect size, power and nPlan are all given. Please ",
             "provide at most two of them, the third follows from the design.")

  designScenario <- if (hasEffect && !is.null(power) && isTRUE(wantSampling)) {
    "1a"
  } else if (hasMinEffect && !is.null(nPlan) && isTRUE(wantSampling)) {
    "2"
  } else if (hasEffect) {
    "1b"
  } else if (!is.null(power) && !is.null(nPlan)) {
    "3"
  } else if (!is.null(nPlan)) {
    "3b"
  } else {
    saviStop("Can't design: Please provide this function with either: \n",
             "(1.a) a minimal effect size, non-null power and NULL nPlan, or \n",
             "(1.b) a minimal effect size, NULL power, and NULL nPlan, or \n",
             "(2) a minimal effect size, NULL power and non-null nPlan, or \n",
             "(3) no minimal effect size, non-null power, and non-null nPlan, or \n",
             "(3.b) no minimal effect size, NULL power, and non-null nPlan. \n",
             "The minimal effect size is deltaMin, cohensF or etaSq.")
  }

  if (designScenario=="1a" && !hasMinEffect && is.null(deltaTrue))
    saviStop("To compute the planned sample size please provide a minimal ",
             "effect size, or deltaTrue next to the parameter.")

  result <- constructSaviDesignObj(testName)

  note <- NULL
  esMin <- NULL
  deltaMinVec <- NULL
  simResult <- NULL
  effectSizes <- NULL

  ## Check: The number of groups and the planned sample sizes ----
  #
  if (is.null(K) && length(nPlan) > 1L)
    K <- length(nPlan)

  if (is.null(K) && length(deltaMin) > 1L)
    K <- length(deltaMin)+1L

  if (is.null(K) && length(ratio) > 1L)
    K <- length(ratio)

  if (!is.null(nPlan)) {
    if (is.null(K))
      saviStop("Please provide the number of groups K, or nPlan as a vector ",
               "with the planned sample size of each group.")

    if (length(nPlan)==1L)
      nPlan <- rep(nPlan/K, K)

    if (length(nPlan) != K || any(nPlan <= 0))
      saviStop("nPlan should be the total sample size, or a vector of K=", K,
               " positive sample sizes")

    if (!is.null(ratio))
      saviStop("With nPlan the sizes of the groups follow from nPlan. ",
               "Please do not provide ratio.")

    if (allocation=="block" && length(unique(nPlan)) > 1L)
      saviStop('allocation="block" needs equal planned sample sizes.')
  }

  # The allocation probabilities, which Cohen's f weights the groups with
  prob <- if (!is.null(nPlan)) nPlan/sum(nPlan) else if (!is.null(K))
    checkOneWayAllocation(ratio, "K"=K, "allocation"=allocation)

  # Note: Sampling changes the state of the random number generator only
  # for the duration of this function if a seed is given
  if (designScenario %in% c("1a", "2", "3")) {
    preserveSeedOnExit(seed)

    if (!is.null(seed))
      set.seed(seed)
  }

  ## Scenario 3: the minimal effect size from nPlan and power ----
  #
  if (designScenario=="3") {
    simResult <- computeEsMinSaviOneWay(
      "nPlan"=nPlan, "power"=power, "p"=p, "alpha"=alpha, "sigmaKnown"=sigmaKnown,
      "deltaMinRule"=deltaMinRule, "allocation"=allocation, "nSim"=nSim, "nBoot"=nBoot,
      "lowDelta"=lowDelta, "highDelta"=highDelta, "wantSamplePaths"=wantSamplePaths, "pb"=pb)

    deltaMin <- simResult[["deltaMin"]]

    note <- c(note, paste0(
      "deltaMin is the standardised effect (", deltaMinRule, ") at which ",
      "the planned sample sizes give the targeted power, found by simulation."))
  }

  ## Scenario 3.b: the parameter from nPlan alone ----
  #
  if (designScenario=="3b") {
    parameter <- computeGAnovaNPlan("nPlan"=nPlan, "alpha"=alpha, "sigmaKnown"=sigmaKnown,
                                    "p"=p)[["parameter"]]

    # Note: The effect for which this g is the leading term of the design
    deltaMin <- if (deltaMinRule=="worstCase") sqrt(parameter*(K-1)) else sqrt(parameter*K/2)

    note <- c(note, paste(
      "g gives the narrowest confidence intervals of the pairwise differences at the",
      "planned sample sizes (smallest mean squared half-width). The effect sizes are",
      "those for which this g would be designed, and no power is attached to them."))
  }

  ## The minimal effect size on all scales, and the parameter ----
  #
  if (!is.null(deltaMin) || esType != "deltaMin") {
    if (is.null(K) && esType != "deltaMin")
      saviStop("Please provide the number of groups K.")

    effectSizes <- computeAnovaEffectSizes(
      "deltaMin"=deltaMin, "cohensF"=cohensF, "etaSq"=etaSq, "K"=K,
      "deltaMinRule"=deltaMinRule, "prob"=prob)

    # Note: Cohen's f and eta squared are turned into a vector of
    # standardised differences, which sets g as a vector deltaMin does
    tempResult <- computeGAnova(
      "deltaMin"=if (esType=="deltaMin") deltaMin else effectSizes[["deltaVec"]],
      "K"=effectSizes[["K"]], "nPlan"=nPlan, "sigmaKnown"=sigmaKnown, "p"=p,
      "deltaMinRule"=deltaMinRule)

    K <- tempResult[["K"]]
    esMin <- tempResult[["deltaRms"]]
    names(esMin) <- "rms pairwise standardised mean difference"
    deltaMinVec <- if (esType=="deltaMin") tempResult[["deltaVec"]]
    note <- c(note, tempResult[["note"]])

    if (is.null(parameter))
      parameter <- tempResult[["parameter"]]

    if (is.null(prob))
      prob <- checkOneWayAllocation(ratio, "K"=K, "allocation"=allocation)
  }

  if (length(parameter) != 1L || parameter <= 0)
    saviStop("The parameter g must be positive")

  parameter <- unname(parameter)
  names(parameter) <- "g"

  ## Scenarios 1.a and 2: sampling under the true effect ----
  #
  standardisedMeans <- NULL
  trueSizes <- effectSizes

  if (designScenario %in% c("1a", "2", "3")) {
    if (!is.null(deltaTrue))
      trueSizes <- computeAnovaEffectSizes("deltaMin"=deltaTrue, "K"=K,
                                           "deltaMinRule"=deltaMinRule, "prob"=prob)

    standardisedMeans <- trueSizes[["standardisedMeans"]]

    if (is.null(K))
      K <- length(standardisedMeans)

    if (length(standardisedMeans) != K)
      saviStop("deltaTrue describes ", length(standardisedMeans), " groups, but K=", K, ".")

    if (is.null(prob))
      prob <- checkOneWayAllocation(ratio, "K"=K, "allocation"=allocation)
  }

  if (designScenario=="1a") {
    simResult <- computeNPlanSaviOneWay(
      "standardisedMeans"=standardisedMeans, "parameter"=unname(parameter), "power"=power,
      "p"=p, "alpha"=alpha, "sigmaKnown"=sigmaKnown, "prob"=prob, "allocation"=allocation,
      "nSim"=nSim, "nBoot"=nBoot, "highN"=highN, "wantSamplePaths"=wantSamplePaths, "pb"=pb)

    nPlan <- simResult[["nPlan"]]
  } else if (designScenario=="2") {
    simResult <- computePowerSaviOneWay(
      "standardisedMeans"=standardisedMeans, "parameter"=unname(parameter), "nPlan"=nPlan,
      "p"=p, "alpha"=alpha, "sigmaKnown"=sigmaKnown, "allocation"=allocation, "nSim"=nSim,
      "nBoot"=nBoot, "wantSamplePaths"=wantSamplePaths, "pb"=pb)

    power <- simResult[["power"]]
  }

  if (designScenario=="1b" && !is.null(power))
    note <- c(note, paste("The power argument is not used: no planned",
                          "sample size is computed (wantSampling=FALSE)."))

  if (!is.null(nPlan)) {
    names(nPlan) <- paste0("n", seq_along(nPlan), "Plan")

    if (designScenario=="1b")
      note <- c(note, paste("nPlan is only used for the finite sample",
                            "correction of g. The power is not computed."))
  }

  h0 <- 0
  names(h0) <- "all pairwise mean differences"

  result[["parameter"]] <- parameter
  result[["esMin"]] <- esMin
  result[["esType"]] <- if (!is.null(effectSizes)) esType
  result[["deltaMin"]] <- deltaMin
  result[["deltaMinVec"]] <- deltaMinVec
  result[["deltaMinRule"]] <- if (length(deltaMin)==1L || esType != "deltaMin") deltaMinRule
  result[["cohensF"]] <- effectSizes[["cohensF"]]
  result[["etaSq"]] <- effectSizes[["etaSq"]]
  result[["nPlan"]] <- nPlan
  result[["power"]] <- if (designScenario %in% c("1a", "2", "3")) power
  result[["alpha"]] <- alpha
  result[["alternative"]] <- "twoSided"
  result[["h0"]] <- h0
  result[["eType"]] <- "eGauss"
  result[["testType"]] <- "oneWay"
  result[["testName"]] <- testName
  result[["K"]] <- K
  result[["sigmaKnown"]] <- sigmaKnown
  result[["relevanceTest"]] <- FALSE
  result[["designScenario"]] <- designScenario
  result[["note"]] <- note

  if (testName=="Ancova")
    result[["p"]] <- p

  if (!is.null(simResult)) {
    for (item in c("nPlanTotal", "nPlanTwoSe", "nMean", "nMeanTwoSe",
                   "powerTwoSe", "powerSimulated", "logImpliedTarget",
                   "logImpliedTargetTwoSe", "nPlanBatch", "bootObjN1Plan",
                   "bootObjN1Mean", "bootObjPower", "bootObjLogImpliedTarget",
                   "samplePaths", "breakVector", "allocation",
                   "groupCountsStopped"))
      result[[item]] <- simResult[[item]]

    # Note: The true effect on the scale of esMin, and as the plot shows it:
    # on the scale on which the effect was given
    result[["esTrue"]] <- trueSizes[["rms"]]
    result[["standardisedMeans"]] <- standardisedMeans
    result[["nSim"]] <- nSim

    ruleText <- if (isTRUE(K > 2L))
      paste0(" (", if (deltaMinRule=="worstCase") "worst case" else "one group differs", ")")

    result[["plotSubtitle"]] <- if (!is.null(deltaTrue)) {
      if (length(deltaTrue)==1L)
        paste0("True standardised mean difference = ", round(deltaTrue, 3), ruleText)
    } else if (esType=="cohensF") {
      paste0("True Cohen's f = ", round(trueSizes[["cohensF"]], 3))
    } else if (esType=="etaSq") {
      paste0("True ", if (testName=="Ancova") "partial ", "eta squared = ", round(trueSizes[["etaSq"]], 3))
    } else if (length(deltaMin)==1L) {
      paste0("True standardised mean difference = ", round(deltaMin, 3), ruleText)
    }
  }

  result <- Filter(Negate(is.null), result)
  class(result) <- "saviDesign"

  result <- completeSaviObj(result)
  return(result)
}
