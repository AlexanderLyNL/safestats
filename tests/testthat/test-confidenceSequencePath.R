test_that("findIncreasingRoots finds the roots of many functions at once", {
  targets <- c(2, 3, 4, 1e-6, 1e6)
  roots <- findIncreasingRoots(function(x) x^2-targets, lower=rep(0, 5),
                               upper=rep(2000, 5))
  expect_equal(roots, sqrt(targets), tolerance=1e-10)

  # No root in the bracket
  expect_true(is.na(findIncreasingRoots(function(x) x+1, 0, 5)))
  expect_true(is.na(findIncreasingRoots(function(x) x-10, 0, 5)))

  # Some with and some without
  roots <- findIncreasingRoots(function(x) exp(x)-c(2, -1, 5), rep(0, 3),
                               rep(3, 3))
  expect_equal(roots, c(log(2), NA, log(5)), tolerance=1e-10)

  # A root at an end of the bracket
  expect_equal(findIncreasingRoots(function(x) x, 0, 1), 0)
})

test_that("The bounds of the t confidence sequence have e-value 1/alpha", {
  set.seed(1)
  nEff <- c(3, 8, 20, 55.5, 300)
  nu <- c(2, 7, 19, 80, 299)
  meanObs <- rnorm(5)
  sdObs <- c(0.7, 1.2, 2, 0.9, 1.5)

  for (eType in c("mom", "eGauss", "grow")) {
    for (ciValue in c(0.95, 0.8)) {
      confSeq <- computeConfidenceIntervalTPath(
        meanObs=meanObs, sdObs=sdObs, nEff=nEff, nu=nu, parameter=0.4,
        eType=eType, ciValue=ciValue)

      isFinite <- is.finite(confSeq[, 1])
      expect_true(sum(isFinite) >= 3)

      # Symmetric around the observed mean
      expect_equal(((confSeq[, 1]+confSeq[, 2])/2)[isFinite],
                   meanObs[isFinite])

      # At a bound the two-sided e-value equals the threshold
      tAtBound <- sqrt(nEff)*(meanObs-confSeq[, 1])/sdObs

      eAtBound <- computeTEValuePath(
        t=tAtBound[isFinite], nEff=nEff[isFinite], nu=nu[isFinite],
        parameter=0.4, alternative="twoSided", eType=eType)

      expect_equal(eAtBound, rep(1/(1-ciValue), sum(isFinite)),
                   tolerance=1e-8, info=paste(eType, ciValue))
    }
  }
})

test_that("The vectorised t confidence sequence agrees with the root search per interval", {
  set.seed(2)
  nEff <- c(4, 9, 25, 61, 150)
  nu <- nEff-1
  meanObs <- rnorm(5, 0.3)
  sdObs <- runif(5, 0.5, 2)

  for (eType in c("mom", "eGauss", "grow")) {
    for (alternative in c("twoSided", "greater", "less")) {
      parameter <- if (eType=="grow" && alternative=="less") -0.4 else 0.4

      vectorised <- computeConfidenceIntervalTPath(
        meanObs=meanObs, sdObs=sdObs, nEff=nEff, nu=nu, parameter=parameter,
        eType=eType, alternative=alternative)

      scalar <- t(sapply(1:5, function(i)
        computeConfidenceIntervalTScalar(
          meanObs=meanObs[i], sdObs=sdObs[i], nEff=nEff[i], nu=nu[i],
          parameter=parameter, eType=eType, alternative=alternative)))

      # stats::uniroot stops at a tolerance of about 1e-4 in the t-statistic
      expect_equal(vectorised, scalar, tolerance=1e-4,
                   info=paste(eType, alternative))

      # The interval of one analysis is a row of the sequence
      expect_equal(
        computeConfidenceIntervalT(
          meanObs=meanObs[3], sdObs=sdObs[3], nEff=nEff[3], nu=nu[3],
          parameter=parameter, eType=eType, alternative=alternative),
        vectorised[3, ])
    }
  }
})

test_that("The t confidence sequence is trivial without information", {
  confSeq <- computeConfidenceIntervalTPath(
    meanObs=c(0.2, NA, 0.1, 0.3, 0.5), sdObs=c(1, 1, 0, NA, 1),
    nEff=c(1, 5, 2, 5, 0), nu=c(0, 4, 2, 4, 3), parameter=0.4)

  expect_equal(confSeq, matrix(c(-Inf, Inf), nrow=5, ncol=2, byrow=TRUE))

  # Very few degrees of freedom: the e-value cannot reach the threshold
  confSeq <- computeConfidenceIntervalTPath(
    meanObs=0.2, sdObs=1, nEff=1.5, nu=2, parameter=0.01, ciValue=0.999)
  expect_equal(as.vector(confSeq), c(-Inf, Inf))

  # e-variables without a vectorised form use the root search per interval
  expect_equal(
    as.vector(computeConfidenceIntervalTPath(
      meanObs=0.3, sdObs=2, nEff=12, nu=11, parameter=0.4, eType="eCauchy")),
    computeConfidenceIntervalTScalar(
      meanObs=0.3, sdObs=2, nEff=12, nu=11, parameter=0.4, eType="eCauchy"))
})

test_that("The vectorised z confidence sequence equals the intervals one by one", {
  set.seed(3)
  nEff <- c(1, 4.5, 20, 400, 0, 12)
  meanObs <- c(rnorm(5), NA)

  for (eType in c("mom", "eGauss", "grow", "eCauchy")) {
    vectorised <- computeConfidenceIntervalZPath(
      nEff=nEff, meanObs=meanObs, parameter=0.3, sigma=1.4, eType=eType)

    oneByOne <- t(sapply(1:4, function(i)
      computeConfidenceIntervalZ(
        nEff=nEff[i], meanObs=meanObs[i], parameter=0.3, sigma=1.4,
        eType=eType)))

    expect_equal(vectorised[1:4, ], oneByOne, info=eType)
    expect_equal(vectorised[5:6, ], matrix(c(-Inf, Inf), 2, 2, byrow=TRUE))
  }
})

test_that("saviTTest and saviZTest return the confidence sequence of the data so far", {
  set.seed(4)
  x <- rnorm(25, 0.4)
  y <- rnorm(18)

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  res <- saviTTest(x, y, designObj=designObj)

  # The last interval is the one of all data
  expect_equal(res$confSeqMatrix[nrow(res$confSeqMatrix), ], res$confSeq)

  # Interval k is the interval of the test of the data up to k
  for (k in c(10, 27, 43)) {
    n1 <- res$n1Vec[k]
    n2 <- res$n2Vec[k]
    resPart <- saviTTest(x[1:n1], y[1:n2], designObj=designObj,
                         sequential=FALSE)
    expect_equal(res$confSeqMatrix[k, ], resPart$confSeq)
  }

  # No interval as long as a group is empty
  expect_equal(res$confSeqMatrix[1, ], c(-Inf, Inf))

  resNoCi <- saviTTest(x, y, designObj=designObj, wantCi=FALSE)
  expect_true(all(is.na(resNoCi$confSeqMatrix[-1, ])))

  designObjZ <- designSaviZ(meanDiffMin=0.5, testType="twoSample")
  resZ <- saviZTest(x, y, designObj=designObjZ)
  expect_equal(resZ$confSeqMatrix[nrow(resZ$confSeqMatrix), ], resZ$confSeq)
  expect_equal(resZ$confSeqMatrix[1, ], c(-Inf, Inf))
})
