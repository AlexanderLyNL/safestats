# Reference values for the e-values of the t-test
#
# The values below were computed outside the functions that are tested,
# in R 4.5.3 on 16 December 2026, as follows.
#
# 1. logRatioReference: log(f(t; nu, ncp)/f(t; nu, 0)), the log of the ratio
#    of a noncentral over a central t-density, from the representation
#      f(t; nu, ncp)/f(t; nu, 0) = exp(-ncp^2 nu/(2(nu+t^2))) H(c)/H(0),
#      H(c) = int_0^Inf y^nu exp(-(y-c)^2/2) dy, c = ncp t/sqrt(nu+t^2),
#    with H computed by stats::integrate (adaptive Gauss-Kronrod,
#    rel.tol=1e-13), split at the mode of the integrand.
#
# 2. logMomReference and logEGaussReference: the log of the one-sided
#    ("greater") mom and eGauss e-values with g = 0.2, from their
#    definition: stats::integrate (rel.tol=1e-12) over delta > 0 of the
#    prior 2 delta^2/g N(delta; 0, g) (mom) or 2 N(delta; 0, g) (eGauss)
#    times the ratio under 1 at ncp = sqrt(nEff) delta.
#
# The columns v090 hold what safestats 0.9.0 returned for the same input:
# saviTTestStatNEffNuGrow() (confluent hypergeometric functions),
# and saviTTestStatNEffNu() with eType "mom" (hypergeometric functions) and
# "eGauss" (integral of ratios of stats::dt). They are kept as a record of
# the cases in which the earlier computations were inaccurate, and are not
# tested.
#
# Besides these values the tests below use properties that do not depend
# on any numerical integration:
#   - at t = 0 the log ratio equals -ncp^2/2, and for ncp > 0 the ratio
#     increases in t;
#   - the ratio is at most the largest value of the noncentral density
#     divided by the central density at t;
#   - a likelihood ratio has expectation one under the null;
#   - as nu grows the log ratio tends to the normal one, ncp t - ncp^2/2,
#     and the one-sided mixtures tend to the e-values of the z-test.

logRatioTable <- data.frame(
  t   = c(15, 7.25, -12, -3, 1, -5, 20, 0),
  nu  = c(6, 2, 60, 2, 10, 28, 28, 5),
  ncp = c(23.2, 28.5, 3.9, 10, 2, 14.1, 0.63, 3),
  logRatioReference = c(9.8092982161042, -7.5297093016845,
                        -30.6057601509788, -56.2090510339467,
                        0.0466868255058, -134.2099086331442,
                        3.1468885384250, -4.5),
  # safestats 0.9.0, log of saviTTestStatNEffNuGrow(..., "greater")
  v090 = c(197.369, 326.116, -15.249, -16.594, 0.047, NA, NA, NA))

logMixtureTable <- data.frame(
  t    = c(2.5, -1, 0, 6, -4, 9, 1.5, -10, -13.3),
  nEff = c(30, 12, 3, 100, 200, 400, 60, 300, 16.7),
  nu   = c(20, 8, 5, 40, 30, 3, 1000, 6, 29),
  logMomReference = c(2.024273744153, -2.964528865357, -0.705005443869,
                      11.970802316753, -8.981321652085, 4.584965664192,
                      -1.000223531418, -8.833930789812, -6.373928207626),
  logEGaussReference = c(2.101558239755, -1.150128361440, -0.235001814623,
                         11.468624137134, -3.319711321304, 4.584535279772,
                         0.371123199476, -3.260867901779, -2.477255628977),
  # safestats 0.9.0, log of saviTTestStatNEffNu(..., "greater"), g = 0.2
  v090Mom = c(2.024273744108, -2.964528864186, -0.705005443869,
              11.970802316758, -8.981333682367, 4.584965664206,
              -1.000223531477, -8.833413504388, -693.281285874148),
  v090EGauss = c(2.101558238557, -1.150128361432, -0.235001814623,
                 11.468624137128, -3.319711323247, 4.584535279772,
                 0.371123198903, -3.260867894092, NA))

test_that("The ratio of t-densities equals its reference values", {
  expect_equal(
    computeLogNoncentralTRatio(logRatioTable$t, logRatioTable$nu,
                               logRatioTable$ncp),
    logRatioTable$logRatioReference, tolerance=1e-10)

  # The scalar grow e-value and the relevance test use the same ratio
  for (i in seq_len(nrow(logRatioTable))) {
    someRow <- logRatioTable[i, ]

    eValue <- saviTTestStatNEffNuGrow(
      t=someRow$t, nEff=someRow$ncp^2, nu=someRow$nu, parameter=1,
      alternative="greater")$eValue

    expect_equal(log(eValue), someRow$logRatioReference, tolerance=1e-9)

    eRelevance <- saviRelevanceTStatNEffNu(
      t=someRow$t, nEff=someRow$ncp^2, nu=someRow$nu, parameter=1,
      alternative="greater", nuMin=1)$eValue

    expect_equal(log(eRelevance), someRow$logRatioReference, tolerance=1e-9)
  }
})

test_that("The ratio of t-densities has the properties of a likelihood ratio", {
  # At t = 0 it equals exp(-ncp^2/2)
  ncp <- c(0.5, 2, 7, 23.2)
  nu <- c(3, 12, 60, 6)
  expect_equal(computeLogNoncentralTRatio(0, nu, ncp), -ncp^2/2)

  # For ncp > 0 it increases in t
  tGrid <- seq(-15, 15, by=0.5)

  for (i in seq_along(ncp))
    expect_true(all(diff(computeLogNoncentralTRatio(tGrid, nu[i], ncp[i])) > 0))

  # It is at most the largest noncentral density over the central density
  for (i in seq_len(5)) {
    someRow <- logRatioTable[i, ]

    largestDensity <- suppressWarnings(stats::optimize(
      function(x) stats::dt(x, someRow$nu, ncp=someRow$ncp),
      c(0, 4*someRow$ncp+20), maximum=TRUE)$objective)

    expect_lt(someRow$logRatioReference,
              log(largestDensity)-stats::dt(someRow$t, someRow$nu, log=TRUE))
  }

  # Expectation one under the null
  for (i in c(3, 5)) {
    someRow <- logRatioTable[i, ]

    integrand <- function(x)
      exp(computeLogNoncentralTRatio(x, someRow$nu, someRow$ncp)+
            stats::dt(x, someRow$nu, log=TRUE))

    total <- stats::integrate(integrand, -Inf, 0, rel.tol=1e-10)$value+
      stats::integrate(integrand, 0, 10, rel.tol=1e-10)$value+
      stats::integrate(integrand, 10, Inf, rel.tol=1e-10)$value

    expect_equal(total, 1, tolerance=1e-7)
  }

  # As nu grows it tends to the ratio of normal densities
  expect_equal(computeLogNoncentralTRatio(c(-12, 1, 2.5), 1e8, c(3.9, 2, 6)),
               c(3.9*(-12)-3.9^2/2, 2*1-2^2/2, 6*2.5-6^2/2), tolerance=1e-5)

  # For a finite nu the tails are heavier: less extreme than the normal one
  expect_gt(computeLogNoncentralTRatio(-12, 60, 3.9), 3.9*(-12)-3.9^2/2)
})

test_that("The one-sided mom and eGauss e-values equal their reference values", {
  expect_equal(
    computeLogTMomOneSided(logMixtureTable$t, logMixtureTable$nEff,
                           logMixtureTable$nu, 0.2),
    logMixtureTable$logMomReference, tolerance=1e-9)

  expect_equal(
    computeLogTEGaussOneSided(logMixtureTable$t, logMixtureTable$nEff,
                              logMixtureTable$nu, 0.2),
    logMixtureTable$logEGaussReference, tolerance=1e-9)

  # The scalar functions, and "less" at -t
  for (i in seq_len(nrow(logMixtureTable))) {
    someRow <- logMixtureTable[i, ]

    for (eType in c("mom", "eGauss")) {
      reference <- if (eType=="mom") someRow$logMomReference else
        someRow$logEGaussReference

      eGreater <- saviTTestStatNEffNu(
        t=someRow$t, nEff=someRow$nEff, nu=someRow$nu, parameter=0.2,
        alternative="greater", eType=eType)$eValue
      eLess <- saviTTestStatNEffNu(
        t=-someRow$t, nEff=someRow$nEff, nu=someRow$nu, parameter=0.2,
        alternative="less", eType=eType)$eValue

      expect_equal(log(eGreater), reference, tolerance=1e-8)
      expect_equal(log(eLess), reference, tolerance=1e-8)
    }
  }

  # The two one-sided e-values average to the two-sided one
  for (eType in c("mom", "eGauss")) {
    eGreater <- computeTEValuePath(logMixtureTable$t, logMixtureTable$nEff,
                                   logMixtureTable$nu, 0.2, "greater",
                                   eType=eType)
    eLess <- computeTEValuePath(logMixtureTable$t, logMixtureTable$nEff,
                                logMixtureTable$nu, 0.2, "less", eType=eType)
    eTwoSided <- computeTEValuePath(logMixtureTable$t, logMixtureTable$nEff,
                                    logMixtureTable$nu, 0.2, "twoSided",
                                    eType=eType)

    expect_equal((eGreater+eLess)/2, eTwoSided, tolerance=1e-9)
  }

  # As nu grows they tend to the e-values of the z-test
  for (eType in c("mom", "eGauss"))
    expect_equal(
      computeLogTOneSidedMixture(c(-3, 0, 2, 4), 40, 1e8, 0.2, eType),
      log(computeZEValuePath(c(-3, 0, 2, 4), 40, 0.2, "greater", eType=eType)),
      tolerance=1e-6)
})

test_that("The anova e-value for two groups is the eGauss t e-value", {
  set.seed(2)
  x <- rnorm(14, 0.5)
  y <- rnorm(9)

  dat <- data.frame(outcome=c(x, y),
                    group=factor(rep(c("a", "b"), c(14, 9))))
  designObj <- designSaviAnova(deltaMin=0.5, K=2)

  eAnova <- saviAnovaOne(outcome ~ group, data=dat, designObj=designObj,
                          sequential=FALSE)$eValue

  tStat <- (mean(x)-mean(y))/
    sqrt(((13*var(x)+8*var(y))/21)*(1/14+1/9))

  eT <- computeTEValuePath(t=tStat, nEff=14*9/23, nu=21,
                           parameter=designObj$parameter,
                           alternative="twoSided", eType="eGauss")

  expect_equal(unname(eAnova), eT)
})

test_that("Sequential anova and ancova equal the analysis from scratch", {
  set.seed(1)
  n <- 60
  group <- factor(sample(c("a", "b", "c"), n, replace=TRUE))
  z1 <- rnorm(n, 50, 10)
  z2 <- rnorm(n)
  outcome <- 100+0.4*z1+c(0, 3, 5)[group]+rnorm(n, 0, 8)
  dat <- data.frame(outcome, group, z1, z2)

  fromScratch <- function(nuisanceMatrix, p, g) {
    sapply(seq_len(n), function(i) {
      if (i < p+2)
        return(1)

      someStats <- tryCatch(
        computeAncovaProjections(
          y=outcome[1:i], groupingFactor=group[1:i],
          nuisanceMatrix=nuisanceMatrix[1:i, , drop=FALSE]),
        error=function(cnd) NULL)

      if (is.null(someStats))
        return(1)

      suppressWarnings(
        saviAncovaStat(rss0=someStats$rss0, nQZ=someStats$nQZ,
                       nQRZ=someStats$nQRZ, n=i, p=p, parameter=g)$eValue)
    })
  }

  designAnova <- designSaviAnova(deltaMin=0.5, K=3)
  resAnova <- saviAnovaOne(outcome ~ group, data=dat,
                            designObj=designAnova, sequential=TRUE)

  expect_equal(resAnova$eValueVec,
               fromScratch(matrix(1, n, 1), 0, designAnova$parameter))
  expect_equal(unname(resAnova$eValueVec[n]), unname(resAnova$eValue))

  designAncova <- designSaviAncova(deltaMin=0.5, K=3, p=2)
  resAncova <- saviAncovaOne(outcome ~ group + z1 + z2, data=dat,
                              designObj=designAncova, sequential=TRUE)

  expect_equal(resAncova$eValueVec,
               fromScratch(cbind(1, z1, z2), 2, designAncova$parameter))
  expect_equal(unname(resAncova$eValueVec[n]), unname(resAncova$eValue))
})
