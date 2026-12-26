# Effect sizes of the one-way anova and ancova -----

#' Effect sizes of a one-way design: standardised differences, Cohen's f and
#' eta squared
#'
#' Converts between the ways to state the effect of a one-way anova or
#' ancova, and gives the configuration of group means that goes with it.
#' Exactly one of deltaMin, cohensF and etaSq is given.
#'
#' With group means \eqn{\mu_k}, residual standard deviation \eqn{\sigma} and
#' allocation probabilities \eqn{\pi_k},
#' \deqn{f^2 = \sum_k \pi_k (\mu_k - \bar\mu)^2/\sigma^2, \quad
#' \eta^2 = f^2/(1+f^2),}
#' where \eqn{\bar\mu = \sum_k \pi_k \mu_k}. For the ancova \eqn{\sigma} is
#' the standard deviation given the covariates, so that \eqn{\eta^2} is the
#' partial eta squared. With equal allocation
#' \deqn{f^2 = \frac{K-1}{2K} rms^2,}
#' where rms is the root mean square of the pairwise standardised
#' differences, the scale of \code{esMin} of the design, and the leading
#' term of the parameter of the test is \eqn{g = rms^2 = 2 K f^2/(K-1)}. For
#' a single number deltaMin this gives \eqn{f = deltaMin/\sqrt{2K}} with
#' \code{deltaMinRule="worstCase"}, which is the pattern of minimum
#' variability of Cohen (1988), and \eqn{f = deltaMin \sqrt{K-1}/K} with
#' "oneGroup".
#'
#' Cohen's f and eta squared describe all groups together, and not which
#' groups differ. To turn them into group means a pattern is needed, for
#' which that of deltaMinRule is taken, scaled to the given f. With equal
#' allocation the power of the test depends on the means only through f, so
#' that the pattern does not matter.
#'
#' @inheritParams computeGAnova
#' @param cohensF numeric >= 0, Cohen's f.
#' @param etaSq numeric in [0, 1), (partial) eta squared.
#' @param prob numeric vector of length K, the allocation probabilities.
#' Default \code{NULL} for equal allocation.
#'
#' @returns a list with standardisedMeans (the K means in units of sigma,
#' with that of the first group equal to zero), deltaVec (the standardised
#' differences of group 1 with the other groups, as deltaMin), rms, cohensF,
#' etaSq, K, and esType: which of the three was given.
#' @export
#'
#' @references
#' Cohen, J. (1988). Statistical power analysis for the behavioral sciences
#' (2nd ed.). Lawrence Erlbaum Associates.
#'
#' @examples
#' # Two of three groups differ by half a standard deviation, the third is
#' # halfway
#' computeAnovaEffectSizes(deltaMin=0.5, K=3)
#'
#' # A medium effect in the sense of Cohen
#' computeAnovaEffectSizes(cohensF=0.25, K=3)$rms
#' computeAnovaEffectSizes(etaSq=0.06, K=3)$cohensF
computeAnovaEffectSizes <- function(deltaMin=NULL, cohensF=NULL, etaSq=NULL, K=NULL,
                                    deltaMinRule=c("worstCase", "oneGroup"), prob=NULL) {
  deltaMinRule <- match.arg(deltaMinRule)

  nGiven <- sum(!is.null(deltaMin), !is.null(cohensF), !is.null(etaSq))

  if (nGiven != 1L)
    saviStop("Please provide exactly one of deltaMin (or deltaTrue), cohensF and etaSq.")

  esType <- if (!is.null(deltaMin)) "deltaMin" else if (!is.null(cohensF)) "cohensF" else "etaSq"

  if (esType=="deltaMin") {
    standardisedMeans <- computeAnovaStandardisedMeans(deltaMin, "K"=K, "deltaMinRule"=deltaMinRule)
  } else {
    if (is.null(K))
      saviStop("Please provide the number of groups K.")

    if (esType=="etaSq") {
      if (!is.numeric(etaSq) || length(etaSq) != 1L || is.na(etaSq) || etaSq < 0 || etaSq >= 1)
        saviStop("etaSq should be a number of at least 0 and smaller than 1.")

      cohensF <- sqrt(etaSq/(1-etaSq))
    }

    if (!is.numeric(cohensF) || length(cohensF) != 1L || is.na(cohensF) || cohensF < 0)
      saviStop("cohensF should be a non-negative number.")

    standardisedMeans <- computeAnovaStandardisedMeans(1, "K"=K, "deltaMinRule"=deltaMinRule)
  }

  K <- length(standardisedMeans)

  if (is.null(prob))
    prob <- rep(1/K, K)

  if (length(prob) != K || any(prob <= 0))
    saviStop("prob should hold K=", K, " positive allocation probabilities.")

  prob <- prob/sum(prob)

  computeF <- function(someMeans) sqrt(sum(prob*(someMeans-sum(prob*someMeans))^2))

  # Note: The pattern is scaled to the given f
  if (esType != "deltaMin")
    standardisedMeans <- standardisedMeans*cohensF/computeF(standardisedMeans)

  fNow <- computeF(standardisedMeans)

  list("standardisedMeans"=standardisedMeans, "deltaVec"=-standardisedMeans[-1L],
       "rms"=sqrt(mean(stats::dist(standardisedMeans)^2)), "cohensF"=fNow,
       "etaSq"=fNow^2/(1+fNow^2), "K"=K, "esType"=esType)
}

#' The parameter g that gives the narrowest confidence intervals at the
#' planned sample sizes
#'
#' For a one-way design of which only the planned sample sizes are given
#' (scenario 3.b). The parameter g is chosen such that at nPlan the
#' confidence ellipsoid of the mean differences is smallest, where its size
#' is the mean of the squared half-widths of the confidence intervals of all
#' pairwise differences, see \code{\link{saviContrasts}()}.
#'
#' For equal planned sample sizes g only scales the ellipsoid, so that the
#' same g also minimises its volume and its largest pairwise half-width.
#' With known sigma and N the total sample size, \eqn{g = 2 K x/N} where x
#' solves
#' \deqn{x - \log(1+x) = 2 \log(1/\alpha)/(K-1).}
#' For K=2 this is the well-known choice of the Gaussian mixture that is
#' tightest at one sample size. For unequal sizes and for unknown sigma g is
#' found numerically. With p covariates the adjusted information matrix is
#' approximated by its value for covariates that are unrelated to the groups,
#' as in \code{\link{computeGAnova}()}.
#'
#' This g is the best choice for the precision of the estimates at nPlan. It
#' is not the g with the largest power at nPlan, for which a minimal effect
#' size is needed.
#'
#' @inheritParams computeGAnova
#' @param nPlan numeric vector of length K, the planned sample sizes of the
#' groups.
#' @param alpha numeric in (0, 1), the tolerable type I error.
#'
#' @returns a list with the parameter g, and the mean squared half-width in
#' units of sigma^2 (known sigma) or of the residual sum of squares (unknown
#' sigma) that it attains.
#' @export
#'
#' @examples
#' computeGAnovaNPlan(nPlan=c(50, 50, 50))
#'
#' # The closed form for known sigma and equal sample sizes
#' x <- uniroot(function(x) x - log1p(x) - 2*log(1/0.05)/2, c(1e-6, 100))$root
#' c(computeGAnovaNPlan(nPlan=c(50, 50, 50), sigmaKnown=TRUE)$parameter, 2*3*x/150)
computeGAnovaNPlan <- function(nPlan, alpha=0.05, sigmaKnown=FALSE, p=0L) {
  K <- length(nPlan)

  if (K < 2L || any(nPlan <= 0))
    saviStop("nPlan should hold the positive planned sample sizes of at least two groups.")

  checkSaviInput(alpha > 0, alpha < 1, p >= 0)

  nTotal <- sum(nPlan)
  df <- nTotal - p - 1

  if (df < K)
    saviStop("The planned total sample size is too small for K=", K, " groups and p=", p, " covariates.")

  qRest <- nPlan[-1L]/nTotal
  info <- (nTotal-p)*(diag(qRest, nrow=K-1L) - qRest %*% t(qRest))
  infoInverse <- solve(info)

  J <- matrix(1/2, nrow=K-1L, ncol=K-1L)
  diag(J) <- 1

  # All pairwise differences as contrasts of the differences with group 1
  pairs <- t(utils::combn(K, 2L))
  contrastMatrix <- matrix(0, nrow=nrow(pairs), ncol=K)
  contrastMatrix[cbind(seq_len(nrow(pairs)), pairs[, 2L])] <- 1
  contrastMatrix[cbind(seq_len(nrow(pairs)), pairs[, 1L])] <- -1
  contrastMatrix <- contrastMatrix[, -1L, drop=FALSE]

  computeMeanSquaredHalfWidth <- function(logG) {
    g <- exp(logG)
    threshold <- 2*log(1/alpha) +
      as.numeric(determinant(diag(K-1L) + g*(J %*% info), logarithm=TRUE)[["modulus"]])

    if (sigmaKnown) {
      shapeInverse <- infoInverse + infoInverse %*% solve(J, infoInverse)/g
      radiusSquared <- threshold
    } else {
      kappa <- exp(threshold/df)
      shapeMatrix <- info - kappa*solve(infoInverse + g*J)
      shapeMatrix <- (shapeMatrix + t(shapeMatrix))/2

      # Note: An unbounded ellipsoid
      if (min(eigen(shapeMatrix, symmetric=TRUE, only.values=TRUE)[["values"]]) <= 0)
        return(Inf)

      shapeInverse <- solve(shapeMatrix)
      radiusSquared <- kappa - 1
    }

    radiusSquared*mean(rowSums((contrastMatrix %*% shapeInverse)*contrastMatrix))
  }

  # Note: A coarse grid first, as the criterion is infinite for g at which
  # the ellipsoid is unbounded
  logGrid <- seq(log(1e-6), log(1e3), length.out=200L)
  gridValues <- vapply(logGrid, computeMeanSquaredHalfWidth, numeric(1))

  if (all(!is.finite(gridValues)))
    saviStop("The planned sample sizes are too small: the confidence intervals are unbounded for every g.")

  iBest <- which.min(gridValues)
  searchRange <- logGrid[c(max(1L, iBest-1L), min(length(logGrid), iBest+1L))]
  optimum <- stats::optimize(computeMeanSquaredHalfWidth, interval=searchRange, tol=1e-10)

  list("parameter"=exp(optimum[["minimum"]]), "meanSquaredHalfWidth"=optimum[["objective"]])
}
