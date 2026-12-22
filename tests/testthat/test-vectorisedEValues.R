test_that("computeLogNoncentralTRatio agrees with adaptive integration", {
  referenceRatio <- function(t, nu, ncp) {
    shift <- ncp*t/sqrt(nu+t^2)
    h <- function(y) nu*log(y)-(y-shift)^2/2
    yMode <- (shift+sqrt(shift^2+4*nu))/2
    hMax <- h(yMode)

    someIntegral <-
      stats::integrate(function(y) exp(h(y)-hMax), 0, yMode,
                       rel.tol=1e-12, subdivisions=2000L)$value +
      stats::integrate(function(y) exp(h(y)-hMax), yMode, Inf,
                       rel.tol=1e-12, subdivisions=2000L)$value

    -ncp^2*nu/(2*(nu+t^2))+hMax+log(someIntegral)-
      ((nu-1)/2*log(2)+lgamma((nu+1)/2))
  }

  # Includes tails and large noncentrality parameters
  points <- rbind(c(7.25, 2, 28.5), c(-5, 28, 14.1), c(-12, 60, 3.9),
                  c(20, 28, 0.63), c(1, 10, 2), c(0, 5, 3), c(-3, 2, 10),
                  c(2.5, 150, 6), c(30, 3000, 25), c(0.3, 2000, 22.4),
                  c(-0.2, 1, 4), c(15, 6, 23.2), c(1.2, 7, -2))

  reference <- apply(points, 1, function(p) referenceRatio(p[1], p[2], p[3]))
  result <- computeLogNoncentralTRatio(points[, 1], points[, 2], points[, 3])

  expect_equal(result, reference, tolerance=1e-9)

  # In the bulk it agrees with the densities of R
  expect_equal(computeLogNoncentralTRatio(2.3, 28, 1.5),
               dt(2.3, df=28, ncp=1.5, log=TRUE)-dt(2.3, df=28, log=TRUE),
               tolerance=1e-8)

  expect_equal(computeLogNoncentralTRatio(1.3, 12, 0), 0)
  expect_true(is.na(computeLogNoncentralTRatio(Inf, 12, 1)))
})

test_that("Vectorised z e-values equal the scalar ones", {
  set.seed(1)
  z <- c(rnorm(40, 0, 2.5), -9, 9)
  nEff <- c(runif(40, 1, 300), 50, 50)

  for (eType in c("mom", "eGauss", "grow")) {
    for (alternative in c("twoSided", "greater", "less")) {
      parameter <- if (eType=="grow") {
        if (alternative=="less") -0.4 else 0.4
      } else {
        0.3
      }

      vectorised <- computeZEValuePath(z=z, nEff=nEff, parameter=parameter,
                                       alternative=alternative, eType=eType)

      scalar <- sapply(seq_along(z), function(i)
        saviZTestStat(z=z[i], n1=nEff[i], parameter=parameter,
                      alternative=alternative, eType=eType)$eValue)

      # The scalar one-sided mom e-value is a numerical integral
      expect_equal(vectorised, scalar, tolerance=1e-6,
                   info=paste(eType, alternative))
    }
  }

  expect_null(computeZEValuePath(z=1, nEff=3, parameter=0.3, eType="imom"))
  expect_null(computeZEValuePath(z=1, nEff=3, parameter=0.3, eType="eCauchy"))

  for (alternative in c("twoSided", "greater", "less")) {
    vectorised <- computeZRelevancePath(z=z, nEff=nEff, parameter=0.4,
                                        alternative=alternative)
    scalar <- sapply(seq_along(z), function(i)
      saviRelevanceZStat(z=z[i], n1=nEff[i], parameter=0.4,
                         alternative=alternative)$eValue)
    expect_equal(vectorised, scalar)
  }
})

test_that("Vectorised t e-values equal the scalar ones", {
  set.seed(2)
  t <- c(rnorm(40, 0, 2.5), NA, Inf, 0.7, 1.1)
  nu <- c(sample(2:120, 40, replace=TRUE), 1, 10, 1, 0)
  nEff <- c(runif(40, 1, 200), 2, 5, 1, 0.5)

  for (eType in c("mom", "eGauss")) {
    vectorised <- computeTEValuePath(t=t, nEff=nEff, nu=nu, parameter=0.3,
                                     alternative="twoSided", eType=eType)
    scalar <- sapply(seq_along(t), function(i)
      saviTTestStatNEffNu(t=t[i], nEff=nEff[i], nu=nu[i], parameter=0.3,
                          alternative="twoSided", eType=eType)$eValue)
    expect_equal(vectorised, scalar, info=eType)

  }

  expect_null(computeTEValuePath(t=1, nEff=3, nu=4, parameter=0.3,
                                 alternative="greater", eType="eCauchy"))

  for (eType in c("mom", "eGauss")) {
    for (alternative in c("greater", "less")) {
      vectorised <- computeTEValuePath(t=t, nEff=nEff, nu=nu, parameter=0.3,
                                       alternative=alternative, eType=eType)
      scalar <- sapply(seq_along(t), function(i)
        saviTTestStatNEffNu(t=t[i], nEff=nEff[i], nu=nu[i], parameter=0.3,
                            alternative=alternative, eType=eType)$eValue)
      expect_equal(vectorised, scalar, info=paste(eType, alternative))
    }
  }

  for (alternative in c("twoSided", "greater", "less")) {
    vectorised <- computeTEValuePath(t=t, nEff=nEff, nu=nu, parameter=0.5,
                                     alternative=alternative, eType="grow")
    scalar <- sapply(seq_along(t), function(i)
      saviTTestStatNEffNu(t=t[i], nEff=nEff[i], nu=nu[i], parameter=0.5,
                          alternative=alternative, eType="grow")$eValue)
    expect_equal(vectorised, scalar, info=alternative)

    vectorised <- computeTRelevancePath(t=t[1:40], nEff=nEff[1:40],
                                        nu=nu[1:40], parameter=0.5,
                                        alternative=alternative)
    scalar <- sapply(1:40, function(i)
      saviRelevanceTStatNEffNu(t=t[i], nEff=nEff[i], nu=nu[i], parameter=0.5,
                               alternative=alternative)$eValue)
    expect_equal(vectorised, scalar, info=alternative)
  }
})

test_that("The grow t e-value is accurate for a large noncentrality", {
  # The one-sided e-value is a ratio of densities, thus, at most
  # 1/dt(t, nu) times the largest value of a noncentral t-density
  eValue <- saviTTestStatNEffNuGrow(t=15, nEff=538, nu=6, parameter=1,
                                    alternative="greater")$eValue
  expect_equal(log(eValue), 9.81108966, tolerance=1e-7)

  # A clearly negative effect is no evidence for a positive one
  eValue <- saviTTestStatNEffNuGrow(t=-12, nEff=38, nu=60, parameter=0.63,
                                    alternative="greater")$eValue
  expect_lt(eValue, 1e-10)
})

test_that("findStoppingIndex mimics the monitoring of an experiment", {
  expect_equal(findStoppingIndex(c(1, 3, 25, 30), NULL, alpha=0.05),
               list(index=3L, decision=0))
  expect_equal(findStoppingIndex(c(1, 3, 5), NULL, alpha=0.05),
               list(index=3L, decision=1))
  expect_equal(findStoppingIndex(c(1, 0.5, 0.2), c(1, 0.3, 0.01), alpha=0.05,
                                 alphaRelevance=0.05),
               list(index=3L, decision=-1))

  # At the same analysis the null is checked first
  expect_equal(findStoppingIndex(c(1, 25), c(1, 0.01), alpha=0.05,
                                 alphaRelevance=0.05)$decision, 0)
})

test_that("The vectorised simulation equals the analysis one by one", {
  # imom has no vectorised form, grow has. For the z-test both designs use
  # the same data, and the stopping times of the grow design can be
  # recomputed one analysis at a time.
  samplingResult <- sampleStoppingTimesSaviZ(
    meanDiffTrue=0.5, alternative="greater", testType="twoSample",
    eType="grow", nMax=40, nSim=20, seed=1, pb=FALSE, wantSimData=TRUE)

  n1Vector <- samplingResult$allocation$n1Vector
  n2Vector <- samplingResult$allocation$n2Vector

  for (sim in 1:20) {
    x <- samplingResult$simData$dataGroup1[sim, ]
    y <- samplingResult$simData$dataGroup2[sim, ]

    eValues <- sapply(seq_along(n1Vector), function(j) {
      n1 <- n1Vector[j]
      n2 <- n2Vector[j]

      if (n1==0 || n2==0)
        return(1)

      z <- sqrt(n1*n2/(n1+n2))*(mean(x[1:n1])-mean(y[1:n2]))
      saviZTestStat(z=z, n1=n1, n2=n2, parameter=samplingResult$parameter,
                    alternative="greater", eType="grow")$eValue
    })

    firstPassage <- which(eValues >= 20)[1]
    expected <- if (is.na(firstPassage)) length(n1Vector) else firstPassage

    expect_equal(samplingResult$allocation$stoppingTimes[sim], expected)
  }
})

test_that("The one-sided mom t e-value agrees with its definition", {
  # The definition: the ratio of a noncentral over a central t-density
  # averaged over the one-sided mom prior
  byDefinition <- function(t, nEff, nu, g) {
    integrand <- function(delta)
      2*delta^2/g*stats::dnorm(delta, 0, sqrt(g))*
      exp(computeLogNoncentralTRatio(rep(t, length(delta)), nu,
                                     sqrt(nEff)*delta))

    log(stats::integrate(integrand, 0, Inf, rel.tol=1e-11)$value)
  }

  points <- rbind(c(2.5, 30, 20), c(-1, 12, 8), c(0, 3, 5), c(6, 100, 40),
                  c(-4, 200, 30), c(9, 400, 3), c(1.5, 60, 1000),
                  c(-10, 300, 6), c(-13.3, 16.7, 29))

  result <- computeLogTMomOneSided(points[, 1], points[, 2], points[, 3], 0.2)
  reference <- apply(points, 1, function(p) byDefinition(p[1], p[2], p[3], 0.2))

  expect_equal(result, reference, tolerance=1e-8)

  # For many degrees of freedom it is the e-value of the z-test
  expect_equal(
    computeLogTMomOneSided(c(-3, 0, 2, 4), 40, 1e8, 0.2),
    log(computeZEValuePath(c(-3, 0, 2, 4), 40, 0.2, "greater", eType="mom")),
    tolerance=1e-6)

  # "less" is "greater" at -t, also for the scalar function
  expect_equal(
    saviTTestStatNEffNuMom(t=-2.2, nEff=20, nu=38, parameter=0.2,
                           alternative="less")$eValue,
    saviTTestStatNEffNuMom(t=2.2, nEff=20, nu=38, parameter=0.2,
                           alternative="greater")$eValue)

  # A t-statistic far on the other side gives a small e-value, but not zero
  eValue <- saviTTestStatNEffNuMom(t=-13.3, nEff=16.7, nu=29, parameter=0.2,
                                   alternative="greater")$eValue
  expect_equal(log(eValue), -6.373928207626, tolerance=1e-8)
})

test_that("The log of the mom bracket is continuous over its branches", {
  u <- c(-50.001, -50, -49.999, -2.001, -2, -1.999)
  logBracket <- computeLogMomBracket(u)
  expect_equal(diff(logBracket)[c(1, 2, 4, 5)],
               c(0.001, 0.001, 0.001, 0.001)*
                 computeMomBracketLogDerivative(u[c(1, 2, 4, 5)]),
               tolerance=1e-2)
})
