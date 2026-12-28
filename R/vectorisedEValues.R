# Vectorised e-values along a sample path
#
# The functions in this file compute the e-values of a whole sequence of
# test statistics at once. They are used by the sequential analyses and by
# the simulations of the designs, which need the running sums and the
# running sums of squares of the data only: these yield the sequence of z-
# or t-statistics, and the functions below turn that sequence into e-values.

# Note: Package-level cache, used for the quadrature rule
saviCache <- new.env(parent=emptyenv())

#' Helper function: Nodes and weights of a Gauss-Legendre quadrature rule
#'
#' Computed once per session with the Golub-Welsch algorithm and stored.
#'
#' @param nNodes integer > 1, the number of nodes.
#'
#' @return list with the nodes on (-1, 1) and the weights.
#' @export
#'
#' @examples
#' rule <- computeGaussLegendreRule(5)
#' sum(rule$weights*rule$nodes^2)   # integral of x^2 over (-1, 1): 2/3
computeGaussLegendreRule <- function(nNodes=200L) {
  key <- paste0("gaussLegendre", nNodes)

  if (is.null(saviCache[[key]])) {
    # Note: Golub-Welsch, the nodes are the eigenvalues of the Jacobi matrix
    k <- seq_len(nNodes-1)
    offDiagonal <- k/sqrt(4*k^2-1)
    jacobi <- matrix(0, nNodes, nNodes)
    jacobi[cbind(k, k+1)] <- offDiagonal
    jacobi[cbind(k+1, k)] <- offDiagonal
    eigenResult <- eigen(jacobi, symmetric=TRUE)
    someOrder <- order(eigenResult[["values"]])

    saviCache[[key]] <- list(
      "nodes"=eigenResult[["values"]][someOrder],
      "weights"=2*eigenResult[["vectors"]][1, someOrder]^2)
  }

  return(saviCache[[key]])
}

#' Log of the ratio of a noncentral and a central t-density
#'
#' Computes log(f(t; nu, ncp)/f(t; nu, 0)), where f(t; nu, ncp) is the
#' density of a t-distribution with nu degrees of freedom and noncentrality
#' parameter ncp, for vectors of t, nu and ncp. This ratio is the one-sided
#' "grow" e-value of the t-test, and the building block of its relevance test.
#'
#' The ratio is computed by numerical integration of
#' \deqn{H(c) = \int_0^\infty y^\nu \exp(-(y-c)^2/2) dy, \quad c = ncp \, t/\sqrt{\nu+t^2},}
#' as f(t; nu, ncp)/f(t; nu, 0) = exp(-ncp^2 nu/(2(nu+t^2))) H(c)/H(0). The
#' integrand is log-concave, and is integrated around its mode with a
#' Gauss-Legendre rule. Unlike \code{stats::dt} with a noncentrality
#' parameter, and unlike the representation in terms of confluent
#' hypergeometric functions, this remains accurate in the tails and for large
#' noncentrality parameters.
#'
#' @param t numeric vector, the t-statistics.
#' @param nu numeric vector > 0, the degrees of freedom.
#' @param ncp numeric vector, the noncentrality parameters.
#' @param nNodes integer, the number of nodes of the quadrature rule.
#' @param logDrop numeric > 0, the integration runs up to where the log of
#' the integrand is logDrop below its maximum.
#'
#' @return numeric vector, \code{NA} where t, nu or ncp is not finite.
#' @export
#'
#' @examples
#' computeLogNoncentralTRatio(t=c(-1, 0.5, 2.3), nu=c(10, 10, 28), ncp=1.5)
#'
#' # Agrees with the densities where these are accurate
#' dt(2.3, df=28, ncp=1.5, log=TRUE)-dt(2.3, df=28, log=TRUE)
computeLogNoncentralTRatio <- function(t, nu, ncp, nNodes=64L, logDrop=38) {
  nTotal <- max(length(t), length(nu), length(ncp))
  t <- rep_len(t, nTotal)
  nu <- rep_len(nu, nTotal)
  ncp <- rep_len(ncp, nTotal)

  result <- rep(NA_real_, nTotal)
  good <- which(is.finite(t) & is.finite(nu) & is.finite(ncp) & nu > 0)

  if (length(good)==0)
    return(result)

  t <- t[good]
  nu <- nu[good]
  ncp <- ncp[good]

  # Note: f(t; nu, ncp) is proportional to
  #   (nu/(nu+t^2))^((nu+1)/2) exp(-ncp^2 nu/(2(nu+t^2))) H(shift), with
  #   H(shift) = int_0^Inf y^nu exp(-(y-shift)^2/2) dy
  # and shift = ncp t/sqrt(nu+t^2). The integrand is log-concave, and is
  # integrated around its mode yMode.
  #
  shift <- ncp*t/sqrt(nu+t^2)
  logIntegrand <- function(y, nu, shift) nu*log(y)-(y-shift)^2/2

  yMode <- (shift+sqrt(shift^2+4*nu))/2
  logMax <- logIntegrand(yMode, nu, shift)
  modeSd <- 1/sqrt(nu/yMode^2+1)

  # Left of the mode the integrand falls faster than a normal density with
  # sd modeSd. Right of it slower, there the bound is found by Newton
  lower <- pmax(yMode-sqrt(2*logDrop)*modeSd, 0)
  upper <- yMode+sqrt(2*logDrop)*modeSd

  for (i in 1:12) {
    gap <- logIntegrand(upper, nu, shift)-logMax+logDrop
    slope <- nu/upper-(upper-shift)
    upper <- pmax(upper-gap/slope, yMode+modeSd)
  }

  rule <- computeGaussLegendreRule(nNodes)
  halfWidth <- (upper-lower)/2

  # Note: One column per element and one row per node. The values are laid
  # out as one long vector, which is faster than building matrices.
  nGood <- length(good)
  yLong <- rep(lower, each=nNodes)+rep(halfWidth, each=nNodes)*
    rep(rule[["nodes"]]+1, times=nGood)

  integrandMatrix <- matrix(
    exp(logIntegrand(yLong, rep(nu, each=nNodes), rep(shift, each=nNodes))-
          rep(logMax, each=nNodes)),
    nrow=nNodes, ncol=nGood)

  logH <- logMax+log(halfWidth*colSums(rule[["weights"]]*integrandMatrix))

  logHNull <- (nu-1)/2*log(2)+lgamma((nu+1)/2)

  result[good] <- -ncp^2*nu/(2*(nu+t^2))+logH-logHNull
  return(result)
}

#' Vectorised e-values of the z-test
#'
#' Computes the e-values of \code{\link{saviZTestStat}} for a vector of
#' z-statistics at once, for the e-variables that are available in closed
#' form: "grow", "eGauss" and "mom" for all alternatives. For the other e-variables, which need one numerical
#' integration per e-value, \code{NULL} is returned.
#'
#' @inheritParams saviZTestStat
#' @param z numeric vector of z-statistics.
#' @param nEff numeric vector, the effective sample sizes: n1 for one-sample
#' and paired tests, and (1/n1+1/n2)^(-1) for two-sample tests.
#'
#' @return numeric vector of e-values, or \code{NULL} if the e-variable is
#' not available in vectorised form.
#' @export
#'
#' @examples
#' computeZEValuePath(z=c(0.2, 1.1, 2.5), nEff=c(5, 10, 15), parameter=0.3,
#'                    alternative="twoSided", eType="mom")
#' saviZTestStat(z=2.5, n1=15, parameter=0.3, eType="mom")$eValue
computeZEValuePath <- function(
    z, nEff, parameter,
    alternative=c("twoSided", "less", "greater"), sigma=1,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow")) {

  alternative <- match.arg(alternative)
  eType <- match.arg(eType)

  if (eType=="grow") {
    phiS <- checkAndReturnEsMinParameterSide(
      "paramToCheck"=parameter, "alternative"=alternative,
      "esMinName"="phiS")

    if (alternative=="twoSided") {
      # log(cosh(x)) = |x| + log(1+exp(-2|x|)) - log(2)
      absArgument <- abs(sqrt(nEff)*phiS/sigma*z)
      logEValue <- -nEff*phiS^2/(2*sigma^2) +
        absArgument+log1p(exp(-2*absArgument))-log(2)
    } else {
      logEValue <- sqrt(nEff)*phiS/sigma*z-nEff*phiS^2/(2*sigma^2)
    }

    return(exp(logEValue))
  }

  if (eType=="eGauss") {
    g <- parameter
    logResult <- -1/2*log(1+nEff*g)+nEff*g*z^2/(2*(1+nEff*g))

    if (alternative=="twoSided")
      return(exp(logResult))

    return(2*exp(logResult)*
             stats::pnorm(-sqrt(g*nEff/(1+nEff*g))*z,
                          lower.tail=(alternative=="less")))
  }

  if (eType=="mom") {
    g <- parameter

    if (alternative=="twoSided") {
      logResult <- - 3/2*log(1+nEff*g) +
        log(1+nEff*g/(1+nEff*g)*z^2) + nEff*g/(1+nEff*g)*z^2/2

      return(exp(logResult))
    }

    # Note: One-sided. With a = nEff+1/g, m = sqrt(nEff) z/a and s = a^(-1/2)
    # the integral of 2 delta^2/g exp(sqrt(nEff) z delta - nEff delta^2/2)
    # against the normal density with variance g over delta > 0 equals
    #   2 g^(-3/2) s exp(m^2/(2 s^2)) s^2 ((u^2+1) Phi(u) + u phi(u)),
    # where u = m/s. For "less" the sign of z is flipped.
    #
    zSide <- if (alternative=="greater") z else -z

    a <- nEff+1/g
    s <- 1/sqrt(a)
    u <- sqrt(nEff)*zSide/a/s

    logBracket <- computeLogMomBracket(u)

    logResult <- log(2)-3/2*log(g)+3*log(s)+u^2/2+logBracket

    return(exp(logResult))
  }

  return(NULL)
}

#' Helper function: Log of the bracket of the one-sided mom e-values
#'
#' Computes log((u^2+1) Phi(u) + u phi(u)), with Phi and phi the standard
#' normal distribution function and density. For u far below zero the two
#' terms cancel, there the log is computed from the tail of the normal
#' distribution.
#'
#' @param u numeric vector.
#'
#' @return numeric vector.
#' @export
#'
#' @examples
#' computeLogMomBracket(c(-100, -5, 0, 3))
computeLogMomBracket <- function(u) {
  # log((u^2+1) Phi(u) + u phi(u)), stable for u far below zero
  result <- suppressWarnings(log((u^2+1)*stats::pnorm(u)+u*stats::dnorm(u)))

  middle <- which(u < -2 & u >= -50)

  if (length(middle) > 0) {
    uMiddle <- u[middle]
    logFirst <- log(uMiddle^2+1)+stats::pnorm(uMiddle, log.p=TRUE)
    logSecond <- log(-uMiddle)+stats::dnorm(uMiddle, log=TRUE)
    result[middle] <- logSecond+log(expm1(logFirst-logSecond))
  }

  far <- which(u < -50)

  if (length(far) > 0) {
    uFar <- u[far]
    result[far] <- stats::dnorm(uFar, log=TRUE)+log(2)-3*log(-uFar) +
      log1p(-6/uFar^2+45/uFar^4-420/uFar^6)
  }

  return(result)
}

#' Helper function: Derivative of computeLogMomBracket
#'
#' Only used to locate the mode of an integrand, for which a moderate
#' accuracy suffices.
#'
#' @inheritParams computeLogMomBracket
#'
#' @return numeric vector.
#' @export
#'
#' @examples
#' computeMomBracketLogDerivative(c(-100, -5, 0, 3))
computeMomBracketLogDerivative <- function(u) {
  # d/du of computeLogMomBracket(u), only used to locate a mode
  result <- 2*u/(u^2+1)

  middle <- which(u <= 5 & u >= -50)

  if (length(middle) > 0) {
    uMiddle <- u[middle]
    millsRatio <- exp(stats::pnorm(uMiddle, log.p=TRUE)-stats::dnorm(uMiddle, log=TRUE))
    result[middle] <- 2*(uMiddle*millsRatio+1)/((uMiddle^2+1)*millsRatio+uMiddle)
  }

  far <- which(u < -50)

  if (length(far) > 0)
    result[far] <- -u[far]-3/u[far]

  return(result)
}

#' Log of the one-sided mom and eGauss e-values of the t-test
#'
#' Computes the log of the "mom" or the "eGauss" e-value of the t-test for
#' the alternative "greater", for vectors of t-statistics, effective sample
#' sizes and degrees of freedom. For the alternative "less" use -t.
#'
#' The e-value is the average of the ratio of a noncentral over a central
#' t-density with respect to a prior on delta > 0: for "mom" the prior
#' 2 delta^2/g N(delta; 0, g), and for "eGauss" the prior 2 N(delta; 0, g).
#' With the integral representation of the noncentral t-density, see
#' \code{\link{computeLogNoncentralTRatio}}, the integral over delta is
#' available in closed form: it is the corresponding one-sided e-value of the
#' z-test. What remains is
#' \deqn{\frac{1}{H(0)} \int_0^\infty y^\nu e^{-y^2/2} M(\kappa y) dy, \quad \kappa = \sqrt{n_{eff}} \, t/\sqrt{\nu+t^2},}
#' where M(b) is the integral of the prior against exp(b delta - nEff
#' delta^2/2). The integrand is log-concave, and is integrated around its
#' mode with a Gauss-Legendre rule. As the degrees of freedom grow, the
#' result tends to the one-sided e-value of the z-test.
#'
#' @inheritParams computeLogNoncentralTRatio
#' @param nEff numeric vector, the effective sample sizes.
#' @param g numeric > 0, the parameter of the prior.
#' @param prior either "mom" or "eGauss".
#'
#' @return numeric vector, the log of the e-values.
#' @export
#'
#' @examples
#' exp(computeLogTMomOneSided(t=c(-1, 0.5, 2.3), nEff=c(5, 10, 15),
#'                            nu=c(4, 9, 14), g=0.125))
#'
#' # For many degrees of freedom this is the e-value of the z-test
#' exp(computeLogTMomOneSided(t=2.3, nEff=15, nu=1e7, g=0.125))
#' saviZTestStat(z=2.3, n1=15, parameter=0.125, alternative="greater")$eValue
#'
#' exp(computeLogTEGaussOneSided(t=2.3, nEff=15, nu=1e7, g=0.125))
#' saviZTestStat(z=2.3, n1=15, parameter=0.125, alternative="greater",
#'               eType="eGauss")$eValue
computeLogTOneSidedMixture <- function(t, nEff, nu, g,
                                       prior=c("mom", "eGauss"),
                                       nNodes=64L, logDrop=38) {
  prior <- match.arg(prior)

  # Note: The inner integral over delta > 0 of the prior against
  # exp(b delta - nEff delta^2/2) equals, with s = (nEff+1/g)^(-1/2) and
  # u = b s,
  #   mom:    2 g^(-3/2) s^3 exp(u^2/2) ((u^2+1) Phi(u) + u phi(u))
  #   eGauss: 2 g^(-1/2) s   exp(u^2/2) Phi(u)
  #
  if (prior=="mom") {
    computeLogBracket <- computeLogMomBracket
    computeBracketLogDerivative <- computeMomBracketLogDerivative
  } else {
    computeLogBracket <- function(u) stats::pnorm(u, log.p=TRUE)
    computeBracketLogDerivative <- function(u)
      exp(stats::dnorm(u, log=TRUE)-stats::pnorm(u, log.p=TRUE))
  }

  nTotal <- length(t)
  nEff <- rep_len(nEff, nTotal)
  nu <- rep_len(nu, nTotal)

  kappa <- sqrt(nEff)*t/sqrt(nu+t^2)
  s <- 1/sqrt(nEff+1/g)
  rate <- kappa*s

  logIntegrand <- function(y) {
    u <- rate*y
    nu*log(y)-y^2/2+u^2/2+computeLogBracket(u)
  }

  slope <- function(y) {
    u <- rate*y
    nu/y-y+rate*(u+computeBracketLogDerivative(u))
  }

  # Mode: the integrand is log-concave, its slope decreases from Inf
  lower <- rep(0, nTotal)
  upper <- sqrt(nu)+1

  for (i in 1:60) {
    tooSmall <- which(slope(upper) > 0)

    if (length(tooSmall)==0)
      break()

    lower[tooSmall] <- upper[tooSmall]
    upper[tooSmall] <- 2*upper[tooSmall]
  }

  for (i in 1:26) {
    middle <- (lower+upper)/2
    isPositive <- slope(middle) > 0
    lower[isPositive] <- middle[isPositive]
    upper[!isPositive] <- middle[!isPositive]
  }

  yMode <- (lower+upper)/2
  logMax <- logIntegrand(yMode)

  # Bounds: about where the log of the integrand is logDrop below its
  # maximum, a moderate accuracy suffices here
  left <- rep(0, nTotal)
  leftUpper <- yMode

  for (i in 1:12) {
    middle <- (left+leftUpper)/2
    isLow <- logIntegrand(middle) < logMax-logDrop
    left[isLow] <- middle[isLow]
    leftUpper[!isLow] <- middle[!isLow]
  }

  rightLower <- yMode
  right <- yMode+1

  for (i in 1:60) {
    tooSmall <- which(logIntegrand(right) > logMax-logDrop)

    if (length(tooSmall)==0)
      break()

    rightLower[tooSmall] <- right[tooSmall]
    right[tooSmall] <- yMode[tooSmall]+2*(right[tooSmall]-yMode[tooSmall])
  }

  for (i in 1:12) {
    middle <- (rightLower+right)/2
    isLow <- logIntegrand(middle) < logMax-logDrop
    right[isLow] <- middle[isLow]
    rightLower[!isLow] <- middle[!isLow]
  }

  rule <- computeGaussLegendreRule(nNodes)
  halfWidth <- (right-left)/2

  total <- numeric(nTotal)

  for (k in seq_len(nNodes))
    total <- total+rule[["weights"]][k]*
      exp(logIntegrand(left+halfWidth*(rule[["nodes"]][k]+1))-logMax)

  logHNull <- (nu-1)/2*log(2)+lgamma((nu+1)/2)

  logConstant <- if (prior=="mom") log(2)-3/2*log(g)+3*log(s) else
    log(2)-1/2*log(g)+log(s)

  logConstant+logMax+log(halfWidth*total)-logHNull
}

#' @rdname computeLogTOneSidedMixture
#' @export
computeLogTMomOneSided <- function(t, nEff, nu, g, nNodes=64L, logDrop=38) {
  computeLogTOneSidedMixture("t"=t, "nEff"=nEff, "nu"=nu, "g"=g,
                             "prior"="mom", "nNodes"=nNodes,
                             "logDrop"=logDrop)
}

#' @rdname computeLogTOneSidedMixture
#' @export
computeLogTEGaussOneSided <- function(t, nEff, nu, g, nNodes=64L, logDrop=38) {
  computeLogTOneSidedMixture("t"=t, "nEff"=nEff, "nu"=nu, "g"=g,
                             "prior"="eGauss", "nNodes"=nNodes,
                             "logDrop"=logDrop)
}

#' Vectorised e-relevance values of the z-test
#'
#' Computes the e-relevance values of \code{\link{saviRelevanceZStat}} for
#' a vector of z-statistics at once.
#'
#' @inheritParams computeZEValuePath
#' @param parameter numeric > 0, the minimal relevant mean difference.
#'
#' @return numeric vector of e-relevance values.
#' @export
#'
#' @examples
#' computeZRelevancePath(z=c(0.2, 1.1, 2.5), nEff=c(5, 10, 15), parameter=0.3)
computeZRelevancePath <- function(
    z, nEff, parameter,
    alternative=c("twoSided", "less", "greater"), sigma=1) {

  alternative <- match.arg(alternative)
  phiS <- parameter

  sPlus0 <- exp(sqrt(nEff)*phiS/sigma*z-nEff*phiS^2/(2*sigma^2))
  sMin0 <- exp(-sqrt(nEff)*phiS/sigma*z-nEff*phiS^2/(2*sigma^2))

  result <- switch(alternative,
                   "twoSided"=pmax(sPlus0, sMin0),
                   "greater"=sPlus0,
                   "less"=sMin0)
  return(result)
}

#' Vectorised e-values of the t-test
#'
#' Computes the e-values of \code{\link{saviTTestStatNEffNu}} for a vector
#' of t-statistics at once, for the e-variables "mom", "eGauss" and "grow"
#' with any alternative. For the other e-variables, which need a numerical
#' integration per e-value, \code{NULL} is returned. The one-sided "mom" and
#' "eGauss" e-values are computed with
#' \code{\link{computeLogTOneSidedMixture}}.
#'
#' As for the scalar function the e-value is 1 if there are at most one
#' degrees of freedom, or if the t-statistic is infinite.
#'
#' @inheritParams saviTTestStatNEffNu
#' @param t numeric vector of t-statistics.
#' @param nEff numeric vector, the effective sample sizes.
#' @param nu numeric vector, the degrees of freedom.
#'
#' @return numeric vector of e-values, or \code{NULL} if the e-variable is
#' not available in vectorised form.
#' @export
#'
#' @examples
#' computeTEValuePath(t=c(0.2, 1.1, 2.5), nEff=c(5, 10, 15), nu=c(4, 9, 14),
#'                    parameter=0.3, alternative="twoSided", eType="mom")
#' saviTTestStatNEffNu(t=2.5, nEff=15, nu=14, parameter=0.3)$eValue
computeTEValuePath <- function(
    t, nEff, nu, parameter,
    alternative=c("twoSided", "less", "greater"), nuMin=2,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow", "lai")) {

  alternative <- match.arg(alternative)
  eType <- match.arg(eType)

  isVectorised <- eType %in% c("grow", "mom", "eGauss", "imom")

  if (!isVectorised)
    return(NULL)

  nTotal <- length(t)
  nEff <- rep_len(nEff, nTotal)
  nu <- rep_len(nu, nTotal)

  result <- rep(1, nTotal)

  noEvidence <- nu < 0 | nEff < 0 | nu <= 1 | is.infinite(t) |
    (is.na(t) & nu <= nuMin)
  noEvidence[is.na(noEvidence)] <- TRUE

  active <- which(!noEvidence)

  if (length(active)==0)
    return(result)

  t <- t[active]
  nEff <- nEff[active]
  nu <- nu[active]

  if (eType %in% c("mom", "eGauss") && alternative != "twoSided") {
    result[active] <- pmax(
      exp(computeLogTOneSidedMixture(
        "t"=if (alternative=="greater") t else -t,
        "nEff"=nEff, "nu"=nu, "g"=parameter, "prior"=eType)),
      .Machine[["double.xmin"]])
  } else if (eType=="mom") {
    g <- parameter

    logTerm <- -3/2*log(1+nEff*g) +
      (1+(nu+1)/2)*(log((1+t^2/nu))-log(1+t^2/(nu*(1+nEff*g))))
    hypTerm <- exp(log(1+(1+nEff*g*(nu+1))/(nu*(1+nEff*g))*t^2)-log(1+t^2/nu))

    result[active] <- exp(logTerm)*hypTerm
  } else if (eType=="eGauss") {
    g <- parameter

    result[active] <- exp(
      -1/2*log(1+nEff*g)+((nu+1)/2)*(log((1+t^2/nu))-log(1+t^2/(nu*(1+nEff*g))))
    )
  } else if (eType=="imom") {
    result[active] <- pmax(
      exp(computeLogTImomPath("t"=t, "nEff"=nEff, "nu"=nu, "tau"=parameter,
                              "alternative"=alternative)),
      .Machine[["double.xmin"]])
  } else if (eType=="grow") {
    result[active] <- computeTGrowEValuePath(
      "t"=t, "nEff"=nEff, "nu"=nu, "parameter"=parameter,
      "alternative"=alternative)
  }

  return(result)
}

#' Vectorised grow e-values of the t-test
#'
#' The grow e-value of the t-test is the ratio of the density of the
#' t-statistic at the point alternative deltaS over that at the null: a
#' noncentral over a central t-density, see
#' \code{\link{computeLogNoncentralTRatio}}. For a two-sided alternative it
#' is the average of the ratios at deltaS and -deltaS.
#'
#' @inheritParams computeTEValuePath
#' @param parameter numeric, the point alternative deltaS. Only its size is
#' used, the side is set by the alternative.
#'
#' @return numeric vector of e-values.
#' @export
#'
#' @examples
#' computeTGrowEValuePath(t=c(0.2, 1.1, 2.5), nEff=c(5, 10, 15),
#'                        nu=c(4, 9, 14), parameter=0.5, alternative="greater")
computeTGrowEValuePath <- function(
    t, nEff, nu, parameter,
    alternative=c("twoSided", "less", "greater")) {

  alternative <- match.arg(alternative)
  ncp <- sqrt(nEff)*abs(parameter)

  # Note: An e-value that underflows is set to the smallest positive number
  tiny <- .Machine[["double.xmin"]]

  if (alternative=="greater")
    return(pmax(exp(computeLogNoncentralTRatio(t, nu, ncp)), tiny))

  if (alternative=="less")
    return(pmax(exp(computeLogNoncentralTRatio(t, nu, -ncp)), tiny))

  logPlus <- computeLogNoncentralTRatio(t, nu, ncp)
  logMin <- computeLogNoncentralTRatio(t, nu, -ncp)
  logLargest <- pmax(logPlus, logMin)

  return(pmax(
    exp(logLargest)*(exp(logPlus-logLargest)+exp(logMin-logLargest))/2, tiny))
}

#' Vectorised e-relevance values of the t-test
#'
#' Computes the e-relevance values of \code{\link{saviRelevanceTStatNEffNu}}
#' for a vector of t-statistics at once.
#'
#' @inheritParams computeTEValuePath
#' @param parameter numeric > 0, the minimal relevant standardised effect.
#'
#' @return numeric vector of e-relevance values, equal to 1 where the
#' degrees of freedom are below nuMin.
#' @export
#'
#' @examples
#' computeTRelevancePath(t=c(0.2, 1.1, 2.5), nEff=c(5, 10, 15),
#'                       nu=c(4, 9, 14), parameter=0.5)
computeTRelevancePath <- function(
    t, nEff, nu, parameter,
    alternative=c("twoSided", "less", "greater"), nuMin=2) {

  alternative <- match.arg(alternative)

  nTotal <- length(t)
  nEff <- rep_len(nEff, nTotal)
  nu <- rep_len(nu, nTotal)

  result <- rep(1, nTotal)
  active <- which(!(nu <= nuMin) & is.finite(t))

  if (length(active)==0)
    return(result)

  ncp <- sqrt(nEff[active])*abs(parameter)

  if (alternative %in% c("twoSided", "greater"))
    logPlus <- computeLogNoncentralTRatio(t[active], nu[active], ncp)

  if (alternative %in% c("twoSided", "less"))
    logMin <- computeLogNoncentralTRatio(t[active], nu[active], -ncp)

  result[active] <- pmax(exp(switch(alternative,
                                    "twoSided"=pmax(logPlus, logMin),
                                    "greater"=logPlus,
                                    "less"=logMin)),
                         .Machine[["double.xmin"]])
  return(result)
}

#' Helper function: Finds where a simulated experiment stops
#'
#' Mimics the monitoring of an experiment: at each analysis first the
#' e-value is compared to 1/alpha, and then, if there is a relevance test,
#' the e-relevance value to alphaRelevance.
#'
#' @param eValueVec numeric vector, the e-values of the analyses.
#' @param eRelevanceVec numeric vector, the e-relevance values, or
#' \code{NULL} if there is no relevance test.
#' @param alpha numeric in (0, 1), the null is rejected at an e-value of at
#' least 1/alpha.
#' @param alphaRelevance numeric in (0, 1), relevance is rejected at an
#' e-relevance value below alphaRelevance.
#'
#' @return list with the index of the analysis at which the experiment
#' stops, and the decision: 0 if the null is rejected, -1 if relevance is
#' rejected, and 1 if neither happened by the last analysis.
#' @export
#'
#' @examples
#' findStoppingIndex(c(1, 3, 25, 30), NULL, alpha=0.05)
#' findStoppingIndex(c(1, 0.5, 0.2), c(1, 0.3, 0.01), alpha=0.05,
#'                   alphaRelevance=0.05)
findStoppingIndex <- function(eValueVec, eRelevanceVec=NULL, alpha,
                              alphaRelevance=NULL) {
  indexNull <- which(eValueVec >= 1/alpha)[1]

  indexRelevance <- if (is.null(eRelevanceVec)) NA else
    which(eRelevanceVec < alphaRelevance)[1]

  if (!is.na(indexNull) && (is.na(indexRelevance) || indexNull <= indexRelevance))
    return(list("index"=indexNull, "decision"=0))

  if (!is.na(indexRelevance))
    return(list("index"=indexRelevance, "decision"=-1))

  return(list("index"=length(eValueVec), "decision"=1))
}

# Confidence sequences ----

#' Helper function: Roots of increasing functions, for many functions at once
#'
#' Finds the roots of several increasing functions, each between its own
#' lower and upper bound, with the Illinois method: a regula falsi that keeps
#' the root bracketed. All functions are evaluated at once, which is what
#' makes this faster than one call of \code{stats::uniroot} per function.
#'
#' @param f function of a numeric vector of the length of lower, that returns
#' for each entry the value of the corresponding function.
#' @param lower,upper numeric vectors, the brackets. An entry with
#' f(lower) > 0, f(upper) < 0, or a non-finite value at either end has no
#' root in its bracket, and yields \code{NA}.
#' @param tol numeric > 0, the search stops if all brackets are narrower than
#' tol*(1+|root|).
#' @param maxIter integer, the largest number of iterations.
#'
#' @return numeric vector with the roots, \code{NA} where there is none.
#' @export
#'
#' @examples
#' # The square roots of 2, 3 and 4
#' findIncreasingRoots(function(x) x^2-c(2, 3, 4), lower=rep(0, 3),
#'                     upper=rep(5, 3))
findIncreasingRoots <- function(f, lower, upper, tol=1e-12, maxIter=200L) {
  fLower <- f(lower)
  fUpper <- f(upper)

  hasRoot <- is.finite(fLower) & is.finite(fUpper) & fLower <= 0 & fUpper >= 0
  hasRoot[is.na(hasRoot)] <- FALSE

  # Note: Entries without a root are carried along with a dummy function
  a <- ifelse(hasRoot, lower, 0)
  b <- ifelse(hasRoot, upper, 1)
  fa <- ifelse(hasRoot, fLower, -0.5)
  fb <- ifelse(hasRoot, fUpper, 0.5)

  computeValues <- function(x) {
    values <- f(ifelse(hasRoot, x, lower))
    ifelse(hasRoot, values, x-0.5)
  }

  for (i in seq_len(maxIter)) {
    isDone <- abs(b-a) <= tol*(1+abs(b)) | fb==0

    if (all(isDone))
      break()

    proposal <- b-fb*(b-a)/(fb-fa)

    # Note: Bisection if the secant step is not usable
    isBad <- !is.finite(proposal) | proposal <= pmin(a, b) |
      proposal >= pmax(a, b)
    proposal[isBad] <- (a[isBad]+b[isBad])/2
    proposal[isDone] <- b[isDone]

    fProposal <- computeValues(proposal)
    hasSignChange <- fProposal*fb < 0

    # With a sign change the root lies between the proposal and b, thus, b
    # becomes the other end. Without it the value at the other end is
    # halved, which is what keeps both ends moving.
    a <- ifelse(isDone, a, ifelse(hasSignChange, b, a))
    fa <- ifelse(isDone, fa, ifelse(hasSignChange, fb, fa/2))
    fb <- ifelse(isDone, fb, fProposal)
    b <- proposal
  }

  result <- b
  result[!hasRoot] <- NA_real_

  return(result)
}

#' Confidence sequence of the t-test for a sequence of analyses
#'
#' Computes the confidence intervals of \code{\link{computeConfidenceIntervalT}}
#' for vectors of observed means, standard deviations, effective sample
#' sizes and degrees of freedom at once.
#'
#' The interval consists of the values of the mean (difference) for which the
#' two-sided e-value stays below 1/(1-ciValue). For "eGauss" its width is
#' available in closed form. For "mom" and "grow" the width follows from the
#' t-statistic at which the e-value equals this threshold, which is found for
#' all analyses at once with \code{\link{findIncreasingRoots}}. For the other
#' e-variables the intervals are computed one by one with
#' \code{\link{computeConfidenceIntervalTScalar}}.
#'
#' @inheritParams computeConfidenceIntervalT
#' @param meanObs,sdObs,nEff,nu numeric vectors, one entry per analysis.
#'
#' @return matrix with one row per analysis, and the lower and the upper
#' bound in its two columns. The trivial interval, (-Inf, Inf) for a
#' two-sided alternative, where there is no information yet.
#' @export
#'
#' @examples
#' computeConfidenceIntervalTPath(meanObs=c(0.3, 0.25), sdObs=c(2, 1.9),
#'                                nEff=c(12, 13), nu=c(11, 12), parameter=0.4)
computeConfidenceIntervalTPath <- function(
    meanObs, sdObs, nEff, nu, parameter,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow", "lai"),
    alternative=c("twoSided", "greater", "less"),
    ciValue=0.95, maxRoot=11, nuMin=2) {

  eType <- match.arg(eType)
  alternative <- match.arg(alternative)

  nTotal <- length(meanObs)
  sdObs <- rep_len(sdObs, nTotal)
  nEff <- rep_len(nEff, nTotal)
  nu <- rep_len(nu, nTotal)

  trivialConfInt <- switch(alternative,
                           "twoSided"=c(-Inf, Inf),
                           "greater"=c(0, Inf),
                           "less"=c(-Inf, 0))

  result <- matrix(trivialConfInt, nrow=nTotal, ncol=2, byrow=TRUE)

  hasInformation <- is.finite(meanObs) & is.finite(sdObs) & is.finite(nEff) &
    is.finite(nu) & nEff > 0 & !(nu <= 1) & !(sdObs==0 & nu <= nuMin)
  hasInformation[is.na(hasInformation)] <- FALSE

  active <- which(hasInformation)

  if (length(active)==0)
    return(result)

  # Note: The grow parameter is negative for alternative "less", its size
  # is used below
  g <- if (is.numeric(parameter)) abs(parameter) else parameter
  alpha <- 1-ciValue

  nEffActive <- nEff[active]
  nuActive <- nu[active]

  numeratorW <- nuActive*(((1+nEffActive*g)/alpha^2)^(1/(nuActive+1))-1)
  denominatorW <- 1-((1+nEffActive*g)/alpha^2)^(1/(nuActive+1))/(1+nEffActive*g)
  W <- numeratorW/denominatorW

  if (eType=="eGauss" && alternative=="twoSided") {
    tWidth <- suppressWarnings(sqrt(W))
    tWidth[!(W >= 0)] <- NA_real_
  } else {
    # Note: The threshold of the two-sided e-value, of which the one-sided
    # intervals use half the level
    logTarget <- if (alternative=="twoSided") -log(alpha) else -log(2*alpha)

    probe <- computeTEValuePath(
      "t"=1, "nEff"=nEffActive[1], "nu"=nuActive[1], "parameter"=parameter,
      "alternative"="twoSided", "nuMin"=nuMin, "eType"=eType)

    if (is.null(probe)) {
      # Not available in vectorised form: one root search per interval
      for (i in active)
        result[i, ] <- computeConfidenceIntervalTScalar(
          "meanObs"=meanObs[i], "sdObs"=sdObs[i], "nEff"=nEff[i], "nu"=nu[i],
          "parameter"=parameter, "eType"=eType, "alternative"=alternative,
          "ciValue"=ciValue, "maxRoot"=maxRoot, "nuMin"=nuMin)

      return(result)
    }

    logEValueGap <- function(t)
      log(computeTEValuePath(
        "t"=t, "nEff"=nEffActive, "nu"=nuActive, "parameter"=parameter,
        "alternative"="twoSided", "nuMin"=nuMin, "eType"=eType))-logTarget

    # Note: The e-value increases in |t|. The upper end of the bracket is
    # doubled until the e-value is above the threshold. If it never is, for
    # instance, with very few degrees of freedom, then there is no interval.
    upper <- ifelse(is.finite(W) & W > 0, sqrt(pmax(W, 0))+5, maxRoot)
    upper <- pmax(upper, 5)

    for (i in 1:20) {
      tooSmall <- which(!(logEValueGap(upper) >= 0))

      if (length(tooSmall)==0)
        break()

      upper[tooSmall] <- 2*upper[tooSmall]
    }

    tWidth <- findIncreasingRoots(logEValueGap, "lower"=rep(0, length(active)),
                                  "upper"=upper)
  }

  hasWidth <- which(is.finite(tWidth))
  rows <- active[hasWidth]
  width <- sdObs[rows]/sqrt(nEff[rows])*tWidth[hasWidth]

  if (alternative=="twoSided") {
    result[rows, 1] <- meanObs[rows]-width
    result[rows, 2] <- meanObs[rows]+width
  } else if (alternative=="greater") {
    result[rows, 1] <- meanObs[rows]+width
    result[rows, 2] <- Inf
  } else if (alternative=="less") {
    result[rows, 1] <- -Inf
    result[rows, 2] <- meanObs[rows]-width
  }

  return(result)
}

#' Confidence sequence of the z-test for a sequence of analyses
#'
#' Computes the two-sided confidence intervals of
#' \code{\link{computeConfidenceIntervalZ}} for vectors of observed means
#' and effective sample sizes at once. For "mom", "eGauss" and "grow" the
#' width of the interval is available in closed form. For the other
#' e-variables the intervals are computed one by one.
#'
#' @inheritParams computeConfidenceIntervalZ
#' @param nEff,meanObs numeric vectors, one entry per analysis.
#'
#' @return matrix with one row per analysis, and the lower and the upper
#' bound in its two columns. The interval is (-Inf, Inf) where there is no
#' information yet.
#' @export
#'
#' @examples
#' computeConfidenceIntervalZPath(nEff=c(10, 11), meanObs=c(0.3, 0.28),
#'                                parameter=0.125)
computeConfidenceIntervalZPath <- function(
    nEff, meanObs, parameter, sigma=1, ciValue=0.95,
    eType=c("mom", "eGauss", "imom", "eCauchy", "grow"), maxRoot=20) {

  eType <- match.arg(eType)

  nTotal <- length(meanObs)
  nEff <- rep_len(nEff, nTotal)

  result <- matrix(c(-Inf, Inf), nrow=nTotal, ncol=2, byrow=TRUE)

  hasInformation <- is.finite(meanObs) & is.finite(nEff) & nEff > 0
  active <- which(hasInformation)

  if (length(active)==0)
    return(result)

  if (!(eType %in% c("mom", "eGauss", "grow"))) {
    for (i in active)
      result[i, ] <- computeConfidenceIntervalZ(
        "nEff"=nEff[i], "meanObs"=meanObs[i], "parameter"=parameter,
        "sigma"=sigma, "ciValue"=ciValue, "alternative"="twoSided",
        "eType"=eType, "maxRoot"=maxRoot)

    return(result)
  }

  alpha <- 1-ciValue
  n <- nEff[active]

  if (eType=="eGauss") {
    g <- abs(parameter)
    W <- (1+n*g)/(n*g)*(log(1+n*g)-2*log(alpha))
    width <- sigma/sqrt(n)*suppressWarnings(sqrt(W))
    width[!(W >= 0)] <- NA_real_
  } else if (eType=="grow") {
    phiS <- abs(parameter)
    acoshTerm <- acosh(exp(n*phiS^2/(2*sigma^2))/alpha)
    isInfinite <- is.infinite(acoshTerm)
    acoshTerm[isInfinite] <- log(2)+n[isInfinite]*phiS^2/(2*sigma^2)-log(alpha)
    width <- sigma^2/(n*phiS)*acoshTerm
  } else {
    g <- parameter
    width <- sigma/sqrt(n)*
      sqrt((1+1/(n*g))*
             (2*lamW::lambertW0((1+n*g)^(3/2)*exp(1/2)/(2*alpha))-1))
  }

  hasWidth <- which(is.finite(width))
  rows <- active[hasWidth]

  result[rows, 1] <- meanObs[rows]-width[hasWidth]
  result[rows, 2] <- meanObs[rows]+width[hasWidth]

  return(result)
}

# The imom e-value of the t-test -----

#' Helper function: Log of the imom e-value of the t-test
#'
#' The e-value of the t-test for the inverse moment (imom) prior on the
#' standardised effect size delta, with density
#' \deqn{\pi(\delta) = \sqrt{\tau/\pi} \, \delta^{-2} \exp(-\tau/\delta^2),}
#' which is zero at delta = 0 and has its modes at plus and minus the square
#' root of tau. For a one-sided alternative the prior is restricted to that
#' side and doubled. The e-value is the integral over delta of the ratio of
#' the noncentral to the central t-density
#' (\code{\link{computeLogNoncentralTRatio}}) with respect to this prior.
#'
#' The integrand can have two bumps, one where the prior is large (near the
#' square root of tau) and one where the data are (near t over the square
#' root of nEff). The integral is therefore split at these two points, and
#' computed on the log scale relative to the largest value of the integrand.
#'
#' @inheritParams computeLogNoncentralTRatio
#' @param t numeric, the observed t-statistic (a single number).
#' @param nEff numeric > 0, the effective sample size.
#' @param tau numeric > 0, the parameter of the imom prior. The modes of the
#' prior are at plus and minus \code{sqrt(tau)}.
#' @param alternative either "twoSided", "greater" or "less".
#'
#' @return a list with logEValue, and absError, the absolute error of the
#' e-value as estimated by \code{\link[stats]{integrate}}.
#' @export
#'
#' @examples
#' # Modes of the prior at a standardised effect of plus and minus 0.5
#' exp(computeLogTImom(t=2.5, nEff=30, nu=29, tau=0.5^2)$logEValue)
#'
#' # The average of the two one-sided e-values is the two-sided one
#' eGreater <- exp(computeLogTImom(2.5, 30, 29, 0.25, "greater")$logEValue)
#' eLess <- exp(computeLogTImom(2.5, 30, 29, 0.25, "less")$logEValue)
#' (eGreater+eLess)/2
computeLogTImom <- function(t, nEff, nu, tau,
                            alternative=c("twoSided", "greater", "less")) {
  alternative <- match.arg(alternative)

  if (length(t) != 1 || length(nEff) != 1 || length(nu) != 1)
    saviStop("computeLogTImom() takes one t-statistic at a time")

  if (!is.numeric(tau) || length(tau) != 1 || is.na(tau) || tau <= 0)
    saviStop("The imom parameter tau should be a positive number")

  logPriorConstant <- 1/2*log(tau)-lgamma(1/2)

  # The integral over the positive effect sizes of one side: sideSign is +1
  # for delta > 0 and -1 for delta < 0, and u = |delta|
  computeSide <- function(sideSign) {
    tSide <- sideSign*t

    logIntegrand <- function(u) {
      computeLogNoncentralTRatio("t"=tSide, "nu"=nu, "ncp"=sqrt(nEff)*u) +
        logPriorConstant-2*log(u)-tau/u^2
    }

    # Where the prior peaks, and where the data are
    splitPoints <- sqrt(tau)

    if (tSide > 0)
      splitPoints <- sort(unique(c(splitPoints, tSide/sqrt(nEff))))

    searchUpper <- 4*max(splitPoints)+10/sqrt(nEff)
    logMax <- max(
      logIntegrand(splitPoints),
      stats::optimize(logIntegrand, interval=c(0, searchUpper),
                      maximum=TRUE)[["objective"]])

    scaledIntegrand <- function(u) {
      value <- exp(logIntegrand(u)-logMax)
      value[!is.finite(value)] <- 0
      value
    }

    bounds <- c(0, splitPoints, Inf)
    total <- 0
    absError <- 0

    for (i in seq_len(length(bounds)-1)) {
      piece <- stats::integrate(scaledIntegrand, bounds[i], bounds[i+1],
                                rel.tol=1e-10, subdivisions=500L,
                                stop.on.error=FALSE)
      total <- total+piece[["value"]]
      absError <- absError+piece[["abs.error"]]
    }

    list("logValue"=logMax+log(total), "logAbsError"=logMax+log(absError))
  }

  logSum <- function(a, b) max(a, b)+log1p(exp(-abs(a-b)))

  if (alternative=="twoSided") {
    positive <- computeSide(1)
    negative <- computeSide(-1)
    logEValue <- logSum(positive[["logValue"]], negative[["logValue"]])
    logAbsError <- logSum(positive[["logAbsError"]],
                          negative[["logAbsError"]])
  } else {
    oneSide <- computeSide(if (alternative=="greater") 1 else -1)
    logEValue <- log(2)+oneSide[["logValue"]]
    logAbsError <- log(2)+oneSide[["logAbsError"]]
  }

  result <- list("logEValue"=logEValue, "absError"=exp(logAbsError))
  return(result)
}

#' Helper function: Log of the imom e-values of a sequence of t-statistics
#'
#' Vectorised version of \code{\link{computeLogTImom}}, used to compute the
#' e-values of a whole sample path at once. With s = sqrt(tau)/|delta| the
#' imom prior becomes a half-normal distribution on s, so that the one-sided
#' e-value is
#' \deqn{\int_0^\infty \frac{2}{\sqrt{\pi}} e^{-s^2} R(\sqrt{n_{\rm eff} \tau}/s) \, ds,}
#' where R is the ratio of the noncentral to the central t-density as a
#' function of the noncentrality. The integral is computed with
#' Gauss-Legendre rules on up to five pieces, placed such that the bump of
#' the data (the peak of R) and the bump of the prior each have their own.
#'
#' @inheritParams computeLogTImom
#' @param t numeric vector of t-statistics.
#' @param nEff,nu numeric vectors (recycled) with the effective sample sizes
#' and the degrees of freedom.
#' @param nNodes integer, the number of Gauss-Legendre nodes per piece.
#' @param nInnerNodes integer, the number of nodes used for the ratio of the
#' t-densities, see \code{\link{computeLogNoncentralTRatio}}.
#'
#' @return numeric vector with the log of the e-values.
#' @export
#'
#' @examples
#' exp(computeLogTImomPath(t=c(0.5, 1.5, 2.5), nEff=c(10, 20, 30),
#'                         nu=c(9, 19, 29), tau=0.25))
#' exp(computeLogTImom(t=2.5, nEff=30, nu=29, tau=0.25)$logEValue)
computeLogTImomPath <- function(t, nEff, nu, tau,
                                alternative=c("twoSided", "greater", "less"),
                                nNodes=40L, nInnerNodes=32L) {
  alternative <- match.arg(alternative)

  if (!is.numeric(tau) || length(tau) != 1 || is.na(tau) || tau <= 0)
    saviStop("The imom parameter tau should be a positive number")

  nTotal <- length(t)
  nEff <- rep_len(nEff, nTotal)
  nu <- rep_len(nu, nTotal)

  rule <- computeGaussLegendreRule(nNodes)
  nodes <- (rule[["nodes"]]+1)/2
  weights <- rule[["weights"]]/2

  computeSide <- function(tSide) {
    # The peak of R in delta, and its width
    width <- sqrt(1+tSide^2/nu)/sqrt(nEff)
    deltaHat <- pmax(tSide, 0)/sqrt(nEff)
    deltaLow <- deltaHat-8*width
    deltaHigh <- deltaHat+8*width

    # Without a bump of the data the integrand peaks where the half-normal
    # weight exp(-s^2) and the decay of R, about exp(-nEff tau/(2 s^2)),
    # balance: at sStar. Beyond sMax the integrand is negligible
    sStar <- (nEff*tau/2)^(1/4)
    sMax <- sqrt(sStar^2+42+tSide^2/2)
    sLow <- pmin(sqrt(tau)/deltaHigh, sMax)
    sHigh <- ifelse(deltaLow > 0, pmin(sqrt(tau)/pmax(deltaLow, 1e-300), sMax),
                    sMax)

    # Pieces between the sorted break points, so that each bump of the
    # integrand has a piece of its own
    #
    # In s the bump of the data is at sHat, with a long tail towards larger
    # s (smaller effects), which is covered by pieces of growing length
    sHat <- ifelse(deltaHat > 0, pmin(sqrt(tau)/pmax(deltaHat, 1e-300), sMax),
                   sMax)

    breakPoints <- cbind(0, sLow, sHigh, sHat, pmin(5*sHat, sMax),
                         pmin(25*sHat, sMax), pmin(pmax(sStar-5, 0), sMax),
                         pmin(sStar+5, sMax), sMax)
    breakPoints <- matrix(t(apply(breakPoints, 1, sort)), nrow=nTotal)
    nPieces <- ncol(breakPoints)-1

    lower <- breakPoints[, -ncol(breakPoints), drop=FALSE]
    upper <- breakPoints[, -1, drop=FALSE]

    logPieces <- matrix(-Inf, nrow=nTotal, ncol=nPieces)

    for (piece in seq_len(nPieces)) {
      pieceWidth <- upper[, piece]-lower[, piece]
      hasWidth <- which(pieceWidth > 0)

      if (length(hasWidth)==0)
        next()

      sMat <- lower[hasWidth, piece]+outer(pieceWidth[hasWidth], nodes)
      nNow <- length(hasWidth)

      logIntegrand <- matrix(
        computeLogNoncentralTRatio(
          "t"=rep(tSide[hasWidth], times=nNodes),
          "nu"=rep(nu[hasWidth], times=nNodes),
          "ncp"=as.vector(sqrt(nEff[hasWidth]*tau)/sMat),
          "nNodes"=nInnerNodes),
        nrow=nNow)-sMat^2
      logIntegrand[!is.finite(logIntegrand)] <- -Inf

      rowMax <- apply(logIntegrand, 1, max)
      isUsable <- is.finite(rowMax)

      logPieces[hasWidth[isUsable], piece] <- rowMax[isUsable]+
        log(drop(exp(logIntegrand[isUsable, , drop=FALSE]-rowMax[isUsable]) %*%
                   weights))+log(pieceWidth[hasWidth[isUsable]])
    }

    pieceMax <- apply(logPieces, 1, max)
    pieceMax+log(rowSums(exp(logPieces-pieceMax)))+log(2)-1/2*log(pi)
  }

  if (alternative=="twoSided") {
    logPositive <- computeSide(t)
    logNegative <- computeSide(-t)
    result <- pmax(logPositive, logNegative)+
      log1p(exp(-abs(logPositive-logNegative)))-log(2)
  } else {
    result <- computeSide(if (alternative=="greater") t else -t)
  }

  return(result)
}

#' Log of the imom e-value of the z-test
#'
#' The e-value is the integral of the likelihood ratio
#' \code{exp(sqrt(nEff)*z*delta-nEff*delta^2/2)} against the inverse moment
#' prior \code{sqrt(tau/pi)*delta^(-2)*exp(-tau/delta^2)}. The integrand can
#' have two bumps on a side, one of the prior near \code{sqrt(tau)} and one
#' of the data near \code{z/sqrt(nEff)}, and the e-value can be smaller than
#' any tolerance on the natural scale. Therefore, each side is cut into
#' pieces around these bumps, and the integrand is scaled by its largest
#' value, so that the relative accuracy does not depend on the size of the
#' e-value.
#'
#' @param z numeric, the z-statistic.
#' @param nEff numeric > 0, the effective sample size.
#' @param tau numeric > 0, the parameter of the prior on the standardised
#' scale: its modes are at plus and minus \code{sqrt(tau)}.
#' @param alternative "twoSided" (default), "greater" or "less".
#'
#' @return A list with logEValue, and relError, the estimated relative error
#' of the e-value.
#' @keywords internal
#'
#' @examples
#' safestats:::computeLogZImom(z=2.5, nEff=30, tau=0.25)
#'
#' # Strong evidence for the null, on the log scale
#' safestats:::computeLogZImom(z=0, nEff=5000, tau=0.25)
computeLogZImom <- function(z, nEff, tau,
                            alternative=c("twoSided", "greater", "less")) {
  alternative <- match.arg(alternative)

  # Integral over x = |delta| > 0, with b the drift towards the side
  logSide <- function(b) {
    logIntegrand <- function(x)
      b*x-nEff/2*x^2+log(tau)/2-lgamma(1/2)-2*log(x)-tau/x^2

    steps <- c(0, 2^(0:6))

    # Note: The bump of the prior, the bump of the data, and the place where
    # the data and the prior balance if they contradict each other
    breaks <- c(sqrt(tau)*2^(-4:6), b/nEff+c(-steps, steps)/sqrt(nEff),
                (2*tau/nEff)^(1/4)*2^(-3:3))
    breaks <- sort(unique(breaks[is.finite(breaks) & breaks > 0]))
    peak <- max(logIntegrand(breaks))

    scaled <- function(x) {
      value <- exp(logIntegrand(x)-peak)
      value[!is.finite(value)] <- 0
      value
    }

    bounds <- c(0, breaks, Inf)
    pieces <- vapply(seq_len(length(bounds)-1), function(i) {
      piece <- stats::integrate(scaled, bounds[i], bounds[i+1], rel.tol=1e-10,
                                abs.tol=0, subdivisions=200L,
                                stop.on.error=FALSE)
      c(piece[["value"]], piece[["abs.error"]])
    }, numeric(2))

    list("logValue"=peak+log(sum(pieces[1, ])),
         "relError"=sum(pieces[2, ])/sum(pieces[1, ]))
  }

  drift <- sqrt(nEff)*z

  if (alternative != "twoSided") {
    side <- logSide(if (alternative=="greater") drift else -drift)
    return(list("logEValue"=log(2)+side[["logValue"]],
                "relError"=side[["relError"]]))
  }

  plus <- logSide(drift)
  minus <- logSide(-drift)
  top <- max(plus[["logValue"]], minus[["logValue"]])
  shares <- exp(c(plus[["logValue"]], minus[["logValue"]])-top)

  list("logEValue"=top+log(sum(shares)),
       "relError"=sum(shares*c(plus[["relError"]], minus[["relError"]]))/
         sum(shares))
}


#' Helper function: Log of an integral, computed around the peak of the integrand
#'
#' Integrates exp(logIntegrand) piece by piece between the breaks, after
#' dividing by its largest value at the breaks. The result has a relative
#' accuracy, also if the integral is very small or very large, unlike
#' \code{\link[stats]{integrate}()} on the integrand itself, which stops once the
#' absolute error is below 1.2e-4.
#'
#' @param logIntegrand function, the log of the integrand, vectorised.
#' @param breaks numeric vector, points around which the integrand may have
#' its mass. Those outside (lower, upper) are dropped.
#' @param lower,upper numeric, the bounds of the integral.
#'
#' @return list with logValue, the log of the integral, and relError, the
#' estimated relative error.
#'
#' @examples
#' # exp(-50) times the integral of a standard normal density
#' safestats:::computeLogIntegral(function(x) dnorm(x, log=TRUE)-50,
#'                                breaks=c(-1, 0, 1), lower=-Inf)
computeLogIntegral <- function(logIntegrand, breaks, lower=0, upper=Inf) {
  breaks <- sort(unique(breaks[is.finite(breaks) & breaks > lower & breaks < upper]))
  values <- logIntegrand(breaks)
  peak <- max(values[is.finite(values)])

  scaled <- function(x) {
    value <- exp(logIntegrand(x)-peak)
    value[!is.finite(value)] <- 0
    value
  }

  bounds <- c(lower, breaks, upper)
  pieces <- vapply(seq_len(length(bounds)-1), function(i) {
    piece <- stats::integrate(scaled, bounds[i], bounds[i+1], rel.tol=1e-10,
                              abs.tol=0, subdivisions=200L,
                              stop.on.error=FALSE)
    c(piece[["value"]], piece[["abs.error"]])
  }, numeric(2))

  list("logValue"=peak+log(sum(pieces[1, ])),
       "relError"=sum(pieces[2, ])/sum(pieces[1, ]))
}

#' Helper function: Is an e-value computed with integrate() to be mistrusted?
#'
#' \code{\link[stats]{integrate}()} with its default tolerances stops once the
#' estimated absolute error is below 1.2e-4. An e-value below threshold is
#' then not known to any relative accuracy, and neither is one that is not
#' finite, not positive, or of which the reported error is not small
#' relative to the value.
#'
#' @param result list with eValue and eValueApproxError.
#' @param threshold numeric > 0, e-values below this are mistrusted.
#'
#' @return logical.
isMistrustedEValue <- function(result, threshold=1e-2) {
  eValue <- result[["eValue"]]
  error <- result[["eValueApproxError"]]

  !is.finite(eValue) || eValue < threshold ||
    is.null(error) || !is.finite(error) || error > 1e-6*eValue
}
