test_that("The imom e-value of the t-test equals its definition", {
  # Direct integration of the definition, where stats::dt is accurate
  computeDirect <- function(t, nEff, nu, tau, alternative) {
    someIntegrand <- function(delta) {
      exp(stats::dt(t, nu, sqrt(nEff)*delta, log=TRUE)-
            stats::dt(t, nu, log=TRUE)+
            1/2*log(tau)-lgamma(1/2)-log(delta^2)-tau/delta^2)
    }

    positive <- stats::integrate(someIntegrand, 0, Inf, rel.tol=1e-10)$value
    negative <- stats::integrate(someIntegrand, -Inf, 0, rel.tol=1e-10)$value

    switch(alternative, "twoSided"=positive+negative, "greater"=2*positive,
           "less"=2*negative)
  }

  for (alternative in c("twoSided", "greater", "less")) {
    for (t in c(-1, 0, 1.5, 3)) {
      for (nEff in c(5, 30)) {
        expected <- suppressWarnings(
          computeDirect(t, nEff, nEff-1, 0.25, alternative))

        expect_equal(
          exp(computeLogTImom(t, nEff, nEff-1, 0.25, alternative)$logEValue),
          expected, tolerance=1e-6)
        expect_equal(
          exp(computeLogTImomPath(t, nEff, nEff-1, 0.25, alternative)),
          expected, tolerance=1e-4)
      }
    }
  }
})

test_that("The imom e-value of the t-test has the properties it should", {
  # Expectation one under the null
  for (alternative in c("twoSided", "greater", "less")) {
    expectation <- stats::integrate(
      function(t) stats::dt(t, 11)*
        exp(computeLogTImomPath(t, 12, 11, 0.25, alternative)),
      -Inf, Inf, rel.tol=1e-9)$value

    expect_equal(expectation, 1, tolerance=1e-6)
  }

  # The two-sided e-value is the average of the two one-sided ones
  eGreater <- exp(computeLogTImomPath(1.7, 20, 19, 0.3, "greater"))
  eLess <- exp(computeLogTImomPath(1.7, 20, 19, 0.3, "less"))
  expect_equal(exp(computeLogTImomPath(1.7, 20, 19, 0.3)), (eGreater+eLess)/2,
               tolerance=1e-8)

  # With many degrees of freedom: the imom e-value of the z-test
  for (alternative in c("twoSided", "greater", "less")) {
    expect_equal(
      exp(computeLogTImomPath(2.2, 40, 1e7, 0.25, alternative)),
      saviZTestStat(z=2.2, n1=40, parameter=0.25, alternative=alternative,
                    eType="imom")$eValue, tolerance=1e-5)
  }

  # Adaptive and fixed quadrature agree, also far in the tails
  t <- c(-6, -3, 0, 2.5, 9)
  nEff <- c(5, 30, 200, 5000, 30)

  for (alternative in c("twoSided", "greater", "less")) {
    adaptive <- mapply(function(someT, someNEff)
      computeLogTImom(someT, someNEff, someNEff-1, 0.25,
                      alternative)$logEValue, t, nEff)

    expect_equal(computeLogTImomPath(t, nEff, nEff-1, 0.25, alternative),
                 adaptive, tolerance=1e-4)
  }

  # Increasing in t for a one-sided alternative
  logPath <- computeLogTImomPath(seq(-4, 6, by=0.5), 25, 24, 0.25, "greater")
  expect_true(all(diff(logPath) > 0))

  expect_error(computeLogTImomPath(1, 10, 9, tau=-1), class="saviInputError")
})

test_that("The t-test can be designed and run with the imom e-variable", {
  designObj <- designSaviT(deltaMin=0.5, power=0.8, eType="imom", nSim=60,
                           seed=1, pb=FALSE)

  # The modes of the prior are at plus and minus deltaMin
  expect_equal(unname(designObj$parameter), 0.25)
  expect_equal(names(designObj$parameter), "tau")
  expect_true(designObj$nPlan > 10)

  set.seed(2)
  x <- rnorm(designObj$nPlan, mean=0.5)
  res <- saviTTest(x, designObj=designObj, sequential=TRUE)

  expect_equal(res$eValue,
               exp(computeLogTImom(unname(res$statistic), length(x),
                                   length(x)-1, 0.25)$logEValue),
               tolerance=1e-4)
  expect_equal(res$eValueVec[length(x)], res$eValue)
  expect_true(all(is.finite(res$confSeq)))
  expect_true(res$confSeq[1] < mean(x) && mean(x) < res$confSeq[2])

  # From a planned sample size to the effect size that can be detected
  designFromN <- designSaviT(nPlan=30, power=0.8, eType="imom", nSim=10,
                             pb=FALSE)
  expect_equal(unname(designFromN$parameter), unname(designFromN$esMin)^2)
})

test_that("The z-test uses tau = delta^2 for imom throughout", {
  # From a minimal effect size to tau
  designFromEffect <- designSaviZ(meanDiffMin=0.6, sigma=1.5, eType="imom",
                                  nPlan=30, nSim=10, pb=FALSE)
  expect_equal(unname(designFromEffect$parameter), (0.6/1.5)^2)

  # From a planned sample size to the effect size and its tau
  designFromN <- designSaviZ(nPlan=30, power=0.8, eType="imom", nSim=10,
                             pb=FALSE)
  expect_equal(unname(designFromN$parameter), unname(designFromN$esMin)^2)
})

test_that("Meta-analyses with huge e-values can be plotted", {
  designObj <- designSaviZ(meanDiffMin=0.5)
  res <- saviMa(yi=rep(3, 12), vi=rep(0.01, 12), designObj=designObj)

  expect_true(res$logMetaE > log(1e300))

  pdf(NULL)
  on.exit(dev.off())
  expect_error(suppressWarnings(plot(res)), NA)
})
