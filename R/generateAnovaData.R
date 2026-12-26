# Data generators for the one-way anova and ancova -----

#' Helper function: The group means of a one-way design from a standardised
#' effect
#'
#' Turns deltaTrue into the standardised means of the K groups, with the
#' rules that \code{\link{computeGAnova}()} uses for deltaMin, so that
#' simulated data and design agree.
#'
#' @inheritParams generateAnovaData
#'
#' @returns numeric vector of length K, the means of the groups in units of
#' sigma, with that of the first group equal to zero.
#' @keywords internal
#'
#' @examples
#' safestats:::computeAnovaStandardisedMeans(0.5, K=4)
#' safestats:::computeAnovaStandardisedMeans(0.5, K=4, deltaMinRule="oneGroup")
#' safestats:::computeAnovaStandardisedMeans(c(-0.5, -1))
computeAnovaStandardisedMeans <- function(deltaTrue, K=NULL,
                                          deltaMinRule=c("worstCase", "oneGroup")) {
  deltaMinRule <- match.arg(deltaMinRule)

  if (!is.numeric(deltaTrue) || length(deltaTrue) < 1L || anyNA(deltaTrue))
    saviStop("deltaTrue should be a number, or a numeric vector of length K-1.")

  if (length(deltaTrue)==1L && (is.null(K) || K > 2L)) {
    if (is.null(K))
      saviStop("Please provide the number of groups K, or provide deltaTrue ",
               "as a vector of length K-1.")

    if (K < 2L)
      saviStop("The number of groups K should be at least 2.")

    # Note: The last group differs by deltaTrue from the first group. With
    # "oneGroup" the other groups equal the first, with "worstCase"
    # they are halfway.
    between <- if (deltaMinRule=="worstCase") deltaTrue/2 else 0
    return(c(0, rep(between, K-2L), deltaTrue))
  }

  if (is.null(K))
    K <- length(deltaTrue)+1L

  if (length(deltaTrue) != K-1L)
    saviStop("deltaTrue has length ", length(deltaTrue), ", but K-1=", K-1L, ".")

  # Note: As for deltaMin, the vector holds (mu_1 - mu_k)/sigma
  return(c(0, -as.vector(deltaTrue)))
}

#' Generates data for the one-way anova and ancova
#'
#' Generates normally distributed outcomes of K groups in the order of
#' arrival of the participants, optionally with covariates that have the
#' same effect in every group. The result can be analysed directly with
#' \code{\link{saviAnovaOne}()} and \code{\link{saviAncovaOne}()}.
#' \code{generateAncovaData()} is the same function with one covariate by
#' default.
#'
#' The model is
#' \deqn{outcome = \mu_{group} + \sigma (\beta' covariates + \epsilon),}
#' with standard normal \eqn{\epsilon}, standard normal covariates, and
#' \eqn{\beta} the covariateSlope. Thus, sigma is the residual standard
#' deviation, the one by which the test standardises the mean differences.
#' Covariates increase the marginal variance of the outcome, and leave the
#' standardised effect of the ancova unchanged.
#'
#' @section The effect:
#' The means of the groups are given in one of two ways.
#' \describe{
#'   \item{groupMeans}{the K means on the scale of the outcome. baseLineMean
#'   is then not used.}
#'   \item{deltaTrue}{a standardised effect, which is turned into means with
#'   the rules of the design, see \code{\link{computeGAnova}()}. A single
#'   number needs K: with \code{deltaMinRule="worstCase"} the last group
#'   differs by deltaTrue  from the first and the other groups are halfway.
#'   With \code{deltaMinRule="oneGroup"} the last group differs by deltaTrue
#'   from all the others, which are equal. A vector of length K-1 holds the
#'   standardised differences \eqn{(\mu_1 - \mu_k)/\sigma} of group 1 with
#'   the groups k=2, ..., K, as deltaMin does. \code{deltaTrue=0} gives data
#'   under the null. The mean of the first group is baseLineMean.}
#' }
#' The effect can also be given as Cohen's f (\code{cohensF}) or as eta
#' squared (\code{etaSq}), see \code{\link{computeAnovaEffectSizes}()}: the
#' pattern of deltaMinRule is then scaled to that effect, with the groups
#' weighted by their sizes n.
#'
#' Data generated with \code{deltaTrue=d} thus have the root mean square
#' pairwise standardised difference \code{esMin} of the design made with
#' \code{deltaMin=d} and the same rule.
#'
#' @section Order of arrival:
#' The rows are in the order of arrival, and allocation states how the
#' groups are spread over that order.
#' \describe{
#'   \item{"random"}{(default) the group sizes are exactly n, in random
#'   order.}
#'   \item{"simple"}{each participant is assigned independently, with
#'   probabilities proportional to n. The total is sum(n), and the group
#'   sizes are random.}
#'   \item{"block"}{permuted blocks of K participants, one of each group.
#'   Only for equal group sizes.}
#'   \item{"sorted"}{first all of group 1, then all of group 2, and so on.}
#' }
#'
#' @section Many data sets:
#' With \code{nSim > 1} the result is an object of class 'saviSimData' that
#' stores the data sets as arrays, which is the fast form for simulations:
#' outcome and group are nSim by sum(n) matrices and covariates is an nSim
#' by sum(n) by nCovariates array. \code{as.data.frame(x, sim=i)} gives data
#' set i as a data frame, and \code{as.list(x)} all of them as a list of
#' data frames.
#'
#' @param n integer, the sample size per group, or a vector of length K with
#' the sample size of each group.
#' @param K integer >= 2, the number of groups. Not needed if it follows
#' from groupMeans, a vector deltaTrue, a vector n, or groupNames.
#' @param deltaTrue the true standardised effect: a single number, or a
#' vector of length K-1, see the section on the effect.
#' @param cohensF,etaSq the true effect as Cohen's f or as (partial) eta
#' squared, instead of deltaTrue or groupMeans.
#' @param groupMeans numeric vector of length K, the means of the groups on
#' the scale of the outcome. If named, the names are the group names.
#' @param deltaMinRule what a single number for deltaTrue means with more
#' than two groups, "worstCase" (default) or "oneGroup", as in
#' \code{\link{designSaviAnova}()}.
#' @param sigma numeric > 0, the residual standard deviation. Default 1.
#' @param baseLineMean numeric, the mean of the first group when the effect
#' is given by deltaTrue. Default 0.
#' @param groupNames character vector of length K, the names of the groups.
#' Default "group1", ..., "groupK".
#' @param nCovariates integer >= 0, the number of covariates. Default 0,
#' and 1 for \code{generateAncovaData()}.
#' @param covariateSlope numeric, the increase of the mean in units of sigma
#' per unit of a covariate: a single number, or one per covariate. Default
#' 0.5.
#' @param covariateCor the correlation between the covariates: a single
#' number for all pairs, or an nCovariates by nCovariates correlation
#' matrix. Default 0, independent covariates.
#' @param allocation character, how the groups are spread over the order of
#' arrival, see the section on the order of arrival.
#' @param nSim integer >= 1, the number of data sets. Default 1.
#' @param seed optional seed. The state of the random number generator of
#' the session is restored afterwards.
#' @param ... for \code{generateAncovaData()}: the arguments of
#' \code{generateAnovaData()}.
#'
#' @returns For \code{nSim=1} a data frame with one row per participant in
#' the order of arrival, and the columns outcome, group (a factor with all K
#' levels) and covariate1, ..., if any. The attribute "truth" holds the
#' group means, sigma, the standardised means, the slopes and the
#' correlation matrix of the covariates. For \code{nSim > 1} an object of
#' class 'saviSimData', see the section on many data sets.
#' @export
#'
#' @examples
#' # Three groups of 20, of which the last differs 0.8 standard deviations
#' dat <- generateAnovaData(n=20, K=3, deltaTrue=0.8, seed=1)
#' head(dat)
#' attr(dat, "truth")$groupMeans
#'
#' designObj <- designSaviAnova(deltaMin=0.8, K=3)
#' saviAnovaOne(outcome ~ group, data=dat, designObj=designObj)
#'
#' # Given means, unequal group sizes, and two correlated covariates
#' dat <- generateAncovaData(n=c(30, 20, 20),
#'                           groupMeans=c(placebo=10, low=11, high=12),
#'                           sigma=2, nCovariates=2, covariateCor=0.4, seed=2)
#' designObj <- designSaviAncova(deltaMin=0.5, K=3, p=2)
#' saviAncovaOne(outcome ~ group + covariate1 + covariate2, data=dat,
#'               designObj=designObj)
#'
#' # Many data sets, stored as arrays
#' sims <- generateAnovaData(n=20, K=3, deltaTrue=0.8, nSim=50, seed=3)
#' sims
#' dim(sims$outcome)
#' head(as.data.frame(sims, sim=7))
#' length(as.list(sims))
generateAnovaData <- function(n, K=NULL, deltaTrue=NULL, groupMeans=NULL,
                              deltaMinRule=c("worstCase", "oneGroup"),
                              sigma=1, baseLineMean=0, groupNames=NULL,
                              nCovariates=0L, covariateSlope=0.5,
                              covariateCor=0,
                              allocation=c("random", "simple", "block", "sorted"),
                              nSim=1L, seed=NULL, cohensF=NULL, etaSq=NULL) {
  deltaMinRule <- match.arg(deltaMinRule)
  allocation <- match.arg(allocation)

  ## Check: Input ----
  #
  if (sum(!is.null(deltaTrue), !is.null(groupMeans), !is.null(cohensF), !is.null(etaSq)) != 1L)
    saviStop("Please provide exactly one of deltaTrue, groupMeans, cohensF and etaSq.")

  if (!is.numeric(n) || length(n) < 1L || anyNA(n) || any(n < 1) || any(n != round(n)))
    saviStop("n should be a positive integer, or a vector of K positive integers.")

  checkSaviInput(sigma > 0, length(sigma)==1, nSim >= 1, nCovariates >= 0,
                 length(baseLineMean)==1)

  nSim <- as.integer(nSim)
  nCovariates <- as.integer(nCovariates)

  ## The groups and their means ----
  #
  if (!is.null(groupMeans)) {
    if (!is.numeric(groupMeans) || length(groupMeans) < 2L || anyNA(groupMeans))
      saviStop("groupMeans should be a numeric vector with the means of at ",
               "least two groups.")

    if (!is.null(K) && K != length(groupMeans))
      saviStop("groupMeans has length ", length(groupMeans), ", but K=", K, ".")

    K <- length(groupMeans)

    if (is.null(groupNames))
      groupNames <- names(groupMeans)

    standardisedMeans <- (as.vector(groupMeans)-groupMeans[[1L]])/sigma
    groupMeans <- as.vector(groupMeans)
  } else {
    # Note: K can also follow from n or from the names of the groups
    if (is.null(K) && length(deltaTrue) <= 1L) {
      if (length(n) > 1L)
        K <- length(n)
      else if (!is.null(groupNames))
        K <- length(groupNames)
    }

    # Note: Cohen's f weights the groups with their share of the sample
    standardisedMeans <- computeAnovaEffectSizes(
      "deltaMin"=deltaTrue, "cohensF"=cohensF, "etaSq"=etaSq, "K"=K, "deltaMinRule"=deltaMinRule,
      "prob"=if (length(n) > 1L && isTRUE(length(n)==K)) n/sum(n))[["standardisedMeans"]]

    K <- length(standardisedMeans)
    groupMeans <- baseLineMean+sigma*standardisedMeans
  }

  if (is.null(groupNames))
    groupNames <- paste0("group", seq_len(K))

  groupNames <- as.character(groupNames)

  if (length(groupNames) != K || anyDuplicated(groupNames) > 0L)
    saviStop("groupNames should hold K=", K, " different names.")

  if (!(length(n) %in% c(1L, K)))
    saviStop("n should be a single number, or a vector of length K=", K, ".")

  nVec <- rep(as.integer(n), length.out=K)
  nTotal <- sum(nVec)

  if (allocation=="block" && length(unique(nVec)) > 1L)
    saviStop('allocation="block" needs equal group sizes.')

  ## The covariates ----
  #
  covariateSlope <- as.numeric(covariateSlope)

  if (nCovariates > 0L) {
    if (!(length(covariateSlope) %in% c(1L, nCovariates)))
      saviStop("covariateSlope should be a single number, or one per covariate.")

    covariateSlope <- rep(covariateSlope, length.out=nCovariates)

    corMatrix <- if (is.matrix(covariateCor)) covariateCor else {
      if (length(covariateCor) != 1L)
        saviStop("covariateCor should be a single number, or a correlation matrix.")

      tempMatrix <- matrix(covariateCor, nrow=nCovariates, ncol=nCovariates)
      diag(tempMatrix) <- 1
      tempMatrix
    }

    if (nrow(corMatrix) != nCovariates || ncol(corMatrix) != nCovariates ||
        !isTRUE(all.equal(corMatrix, t(corMatrix), check.attributes=FALSE)) ||
        !isTRUE(all.equal(unname(diag(corMatrix)), rep(1, nCovariates))))
      saviStop("covariateCor should be an nCovariates by nCovariates ",
               "correlation matrix: symmetric with ones on the diagonal.")

    cholFactor <- tryOrFailWithNA(chol(corMatrix), value=NULL)

    if (is.null(cholFactor))
      saviStop("covariateCor is not a valid correlation matrix: it is not ",
               "positive definite. For one number for all pairs it has to ",
               "be larger than -1/(nCovariates-1) and smaller than 1.")

    covariateNames <- paste0("covariate", seq_len(nCovariates))
    dimnames(corMatrix) <- list(covariateNames, covariateNames)
  } else {
    covariateSlope <- numeric(0)
    corMatrix <- NULL
    covariateNames <- character(0)
  }

  ## Sampling ----
  #
  preserveSeedOnExit(seed)

  if (!is.null(seed))
    set.seed(seed)

  # The groups in the order of arrival: nSim by nTotal
  groupMatrix <- switch(
    allocation,
    "sorted"=matrix(rep(seq_len(K), times=nVec), nrow=nSim, ncol=nTotal, byrow=TRUE),
    "random"={
      baseGroups <- rep(seq_len(K), times=nVec)
      uniforms <- matrix(stats::runif(nSim*nTotal), nrow=nSim, ncol=nTotal)
      matrix(baseGroups[t(apply(uniforms, 1L, order))], nrow=nSim, ncol=nTotal)
    },
    "simple"=matrix(sample.int(K, size=nSim*nTotal, replace=TRUE, prob=nVec/nTotal),
                    nrow=nSim, ncol=nTotal),
    "block"={
      # Note: Each column of the uniforms is one block, of which the order
      # is a random permutation of the K groups
      uniforms <- matrix(stats::runif(K*nVec[1L]*nSim), nrow=K)
      matrix(apply(uniforms, 2L, order), nrow=nSim, ncol=nTotal, byrow=TRUE)
    })

  storage.mode(groupMatrix) <- "integer"

  linearPart <- matrix(0, nrow=nSim, ncol=nTotal)
  covariateArray <- NULL

  if (nCovariates > 0L) {
    covariateMatrix <- matrix(stats::rnorm(nSim*nTotal*nCovariates),
                              ncol=nCovariates) %*% cholFactor
    linearPart[] <- covariateMatrix %*% covariateSlope

    covariateArray <- array(covariateMatrix, dim=c(nSim, nTotal, nCovariates),
                            dimnames=list(NULL, NULL, covariateNames))
  }

  outcomeMatrix <- matrix(groupMeans[groupMatrix], nrow=nSim, ncol=nTotal) +
    sigma*(linearPart + matrix(stats::rnorm(nSim*nTotal), nrow=nSim, ncol=nTotal))

  ## Fill: Result ----
  #
  weightedMean <- sum(nVec*standardisedMeans)/nTotal
  cohensFTrue <- sqrt(sum(nVec*(standardisedMeans-weightedMean)^2)/nTotal)

  truth <- list(
    "groupMeans"=stats::setNames(groupMeans, groupNames), "sigma"=sigma,
    "cohensF"=cohensFTrue, "etaSq"=cohensFTrue^2/(1+cohensFTrue^2),
    "standardisedMeans"=stats::setNames(standardisedMeans, groupNames),
    "covariateSlope"=stats::setNames(covariateSlope, covariateNames),
    "covariateCor"=corMatrix, "allocation"=allocation,
    "n"=stats::setNames(nVec, groupNames))

  result <- list("outcome"=outcomeMatrix, "group"=groupMatrix,
                 "covariates"=covariateArray, "groupNames"=groupNames,
                 "nSim"=nSim, "nTotal"=nTotal, "truth"=truth)
  class(result) <- "saviSimData"

  if (nSim==1L)
    return(as.data.frame(result, "sim"=1L))

  return(result)
}

#' @rdname generateAnovaData
#' @export
generateAncovaData <- function(n, ..., nCovariates=1L) {
  generateAnovaData("n"=n, ..., "nCovariates"=nCovariates)
}

#' Simulated data sets as data frames
#'
#' Converts the array form of the simulated data sets of
#' \code{\link{generateAnovaData}()} with \code{nSim > 1} to data frames.
#'
#' @param x a 'saviSimData' object.
#' @param row.names,optional not used, part of the generic.
#' @param sim integer, the data set to convert. Default 1.
#' @param ... further arguments to be passed to or from methods.
#'
#' @returns \code{as.data.frame()} gives one data set as a data frame with the
#' columns outcome, group and the covariates, and the attribute "truth".
#' \code{as.list()} gives a list with all data sets as such data frames.
#' @export
#'
#' @examples
#' sims <- generateAncovaData(n=10, K=3, deltaTrue=0.5, nSim=5, seed=1)
#' head(as.data.frame(sims, sim=2))
#' simList <- as.list(sims)
#' length(simList)
as.data.frame.saviSimData <- function(x, row.names=NULL, optional=FALSE,
                                      sim=1L, ...) {
  if (length(sim) != 1L || !(sim %in% seq_len(x[["nSim"]])))
    saviStop("sim should be one number between 1 and ", x[["nSim"]], ".")

  nTotal <- x[["nTotal"]]

  columns <- list(
    "outcome"=x[["outcome"]][sim, ],
    "group"=structure(x[["group"]][sim, ], "levels"=x[["groupNames"]],
                      "class"="factor"))

  covariates <- x[["covariates"]]

  if (!is.null(covariates)) {
    for (j in seq_len(dim(covariates)[3L]))
      columns[[dimnames(covariates)[[3L]][j]]] <- covariates[sim, , j]
  }

  # Note: Built directly, which is much faster than data.frame() when
  # converting many data sets
  result <- structure(columns, "class"="data.frame",
                      "row.names"=.set_row_names(nTotal))
  attr(result, "truth") <- x[["truth"]]

  return(result)
}

#' @rdname as.data.frame.saviSimData
#' @export
as.list.saviSimData <- function(x, ...) {
  lapply(seq_len(x[["nSim"]]), function(i) as.data.frame(x, "sim"=i))
}

#' Print method for simulated data sets
#'
#' @param x a 'saviSimData' object of \code{\link{generateAnovaData}()}.
#' @param digits number of significant digits to be used.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return x, invisibly. Called for side effects.
#' @export
#'
#' @examples
#' generateAnovaData(n=10, K=3, deltaTrue=0.5, nSim=5, seed=1)
print.saviSimData <- function(x, digits=max(3L, getOption("digits") - 3L), ...) {
  truth <- x[["truth"]]
  nCovariates <- length(truth[["covariateSlope"]])

  cat("\n\t", x[["nSim"]], " simulated data sets for the one-way ",
      if (nCovariates > 0L) "ancova" else "anova", "\n\n", sep="")
  cat("participants per data set: ", x[["nTotal"]], ", in order of arrival (",
      'allocation = "', truth[["allocation"]], '")\n', sep="")
  cat("sigma = ", format(truth[["sigma"]], digits=digits), sep="")

  if (nCovariates > 0L)
    cat(", covariate slopes (in units of sigma): ",
        paste(format(truth[["covariateSlope"]], digits=digits), collapse=", "),
        sep="")

  cat("\n\n")

  groupTable <- data.frame(
    "n"=truth[["n"]], "mean"=truth[["groupMeans"]],
    "standardised"=truth[["standardisedMeans"]],
    row.names=x[["groupNames"]])

  print(groupTable, digits=digits)

  cat("\nUse as.data.frame(x, sim=i) for data set i, or as.list(x) for all.\n")

  invisible(x)
}
