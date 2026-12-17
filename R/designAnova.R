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
#' are more than two groups. With "oneGroup" (default) one group differs by
#' deltaMin from all the others, which are equal, so that
#' g = 2*deltaMin^2/K. With "leastFavourable" g is tuned to the weakest
#' signal among all configurations in which at least one pair of groups
#' differs by deltaMin: one group at 0, one at deltaMin and the other K-2
#' groups halfway, so that g = deltaMin^2/(K-1). The latter is the
#' conservative choice if deltaMin is the smallest pairwise difference worth
#' detecting; it is the same as deltaMin=deltaMin*c(1, 1/2, ..., 1/2).
#' Ignored if deltaMin is a vector.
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
                          deltaMinRule=c("oneGroup", "leastFavourable")) {
  deltaMinRule <- match.arg(deltaMinRule)

  if (!is.numeric(deltaMin) || length(deltaMin) < 1L || anyNA(deltaMin))
    saviStop("deltaMin should be a number, or a numeric vector of length K-1")

  note <- NULL
  deltaVec <- NULL

  if (length(deltaMin)==1L && (is.null(K) || K > 2L)) {
    if (is.null(K))
      saviStop("Please provide the number of groups K, or provide deltaMin as ",
           "a vector of length K-1")

    if (deltaMinRule=="leastFavourable") {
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
#' of \code{\link{saviAnovaOneB}()} with the first-order optimality results of
#' Ly, Boehm and Koolen (preprint), see \code{\link{computeGAnova}()}. Still in
#' beta stage.
#'
#' Currently, only the following scenario is implemented:
#' \describe{
#'   \item{Scenario 1.b}{Goal: an optimal E-variable. Given: deltaMin only.}
#' }
#' If in addition nPlan is given, then nPlan is only used for the finite
#' sample correction of g. The power is not computed.
#'
#' @inheritParams computeGAnova
#' @inheritParams designSaviT
#' @param power currently not used, see the scenario above.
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
#' saviAnovaOneB(height ~ treatment, data = plantData,
#'               designObj=designObj)
designSaviAnova <- function(
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05,
    K=NULL, sigmaKnown=FALSE, parameter=NULL,
    deltaMinRule=c("oneGroup", "leastFavourable"), ...) {

  deltaMinRule <- match.arg(deltaMinRule)

  result <- designSaviAnovaHelper(
    "deltaMinRule"=deltaMinRule,
    "deltaMin"=deltaMin, "power"=power, "nPlan"=nPlan, "alpha"=alpha,
    "K"=K, "sigmaKnown"=sigmaKnown, "parameter"=parameter,
    "testName"="Anova", "p"=0L)

  result[["call"]] <- sys.call()
  return(result)
}

#' Design a Safe Anytime-Valid One-Way Ancova
#'
#' Sets the parameter g of the labelling-invariant Gaussian mixed savi ancova
#' of \code{\link{saviAncovaOneB}()} with the first-order optimality results of
#' Ly, Boehm and Koolen (preprint), see \code{\link{computeGAnova}()}. By
#' Theorem 4.2 the approximately optimal g of the ancova is that of the anova
#' with n replaced by n-p in the finite sample factor, and with the mean
#' differences standardised by the residual standard deviation, that is, the
#' standard deviation given the covariates. Still in beta stage.
#'
#' Currently, only the following scenario is implemented:
#' \describe{
#'   \item{Scenario 1.b}{Goal: an optimal E-variable. Given: deltaMin only.}
#' }
#' If in addition nPlan is given, then nPlan is only used for the finite
#' sample correction of g. The power is not computed.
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
#' set.seed(1)
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   sunHours = round(runif(30, 4, 10), 1)
#' )
#' plantData[["height"]] <- 10 + c(0, 6, 3)[plantData[["treatment"]]] +
#'   0.8*plantData[["sunHours"]] + rnorm(30)
#'
#' saviAncovaOneB(height ~ treatment + sunHours, data = plantData,
#'                designObj=designObj)
designSaviAncova <- function(
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05,
    K=NULL, p=1L, sigmaKnown=FALSE, parameter=NULL,
    deltaMinRule=c("oneGroup", "leastFavourable"), ...) {

  deltaMinRule <- match.arg(deltaMinRule)

  if (length(p) != 1L || p < 0)
    saviStop("The number of covariates p should be a non-negative integer")

  result <- designSaviAnovaHelper(
    "deltaMinRule"=deltaMinRule,
    "deltaMin"=deltaMin, "power"=power, "nPlan"=nPlan, "alpha"=alpha,
    "K"=K, "sigmaKnown"=sigmaKnown, "parameter"=parameter,
    "testName"="Ancova", "p"=p)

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
    deltaMin=NULL, power=NULL, nPlan=NULL, alpha=0.05,
    K=NULL, sigmaKnown=FALSE, parameter=NULL,
    testName=c("Anova", "Ancova"), p=0L, deltaMinRule="oneGroup") {

  checkSaviInput(alpha > 0, alpha < 1)
  testName <- match.arg(testName)

  if (is.null(deltaMin) && is.null(parameter))
    saviStop("Can't design: Please provide this function with a non-null ",
         "deltaMin (scenario 1.b). The scenarios with a non-null power or ",
         "based on nPlan alone are not implemented yet.")

  result <- constructSaviDesignObj(testName)

  note <- NULL
  esMin <- NULL
  deltaMinVec <- NULL

  if (!is.null(deltaMin)) {
    tempResult <- computeGAnova("deltaMinRule"=deltaMinRule,
                                "deltaMin"=deltaMin, "K"=K, "nPlan"=nPlan,
                                "sigmaKnown"=sigmaKnown, "p"=p)

    K <- tempResult[["K"]]
    esMin <- tempResult[["deltaRms"]]
    names(esMin) <- "rms pairwise standardised mean difference"
    deltaMinVec <- tempResult[["deltaVec"]]
    note <- tempResult[["note"]]

    if (is.null(parameter))
      parameter <- tempResult[["parameter"]]
  }

  if (length(parameter) != 1L || parameter <= 0)
    saviStop("The parameter g must be positive")

  parameter <- unname(parameter)
  names(parameter) <- "g"

  if (!is.null(power))
    note <- c(note, paste("The power argument is not used yet: no planned",
                          "sample size is computed."))

  if (!is.null(nPlan)) {
    if (!is.null(K) && length(nPlan)==1L)
      nPlan <- rep(nPlan/K, K)

    names(nPlan) <- paste0("n", seq_along(nPlan), "Plan")

    note <- c(note, paste("nPlan is only used for the finite sample",
                          "correction of g. The power is not computed."))
  }

  h0 <- 0
  names(h0) <- "all pairwise mean differences"

  result[["parameter"]] <- parameter
  result[["esMin"]] <- esMin
  result[["deltaMinVec"]] <- deltaMinVec
  result[["nPlan"]] <- nPlan
  result[["alpha"]] <- alpha
  result[["alternative"]] <- "twoSided"
  result[["h0"]] <- h0
  result[["eType"]] <- "eGauss"
  result[["testType"]] <- "oneWay"
  result[["testName"]] <- testName
  result[["K"]] <- K
  result[["sigmaKnown"]] <- sigmaKnown
  result[["relevanceTest"]] <- FALSE
  result[["designScenario"]] <- "1b"
  result[["note"]] <- note

  if (testName=="Ancova")
    result[["p"]] <- p

  result <- Filter(Negate(is.null), result)
  class(result) <- "saviDesign"

  result <- completeSaviObj(result)
  return(result)
}
