test_that("the common-effect t e-value finds a narrow peak", {
  skip_on_cran()

  # The noncentral t-density of R is -Inf in the tails, in which optimize()
  # used to end. Reference: the integral computed directly
  designObj <- designSaviT(deltaMin=0.4, testType="twoSample", eType="eGauss",
                           alternative="greater")
  res <- suppressWarnings(saviMa(
    m1i=c(0.52, 0.31, 0.9, 0.12, 0.44, 0.2), m2i=c(0.1, 0.05, 0.2, 0.3, 0.02, 0.1),
    sd1i=c(1.1, 0.9, 1.3, 1, 1.2, 0.8), sd2i=c(1, 1.2, 0.7, 1.1, 0.9, 1),
    n1i=c(40, 25, 2, 60, 33, 3), n2i=c(38, 30, 2, 55, 35, 2),
    designObj=designObj, measure="MD", method="CE"))

  studies <- res[["studies"]]
  usable <- studies[["nu"]] > 3
  g <- unname(designObj[["parameter"]])

  integrand <- function(delta) vapply(delta, function(d) 2*exp(sum(
    computeLogNoncentralTRatio(studies[["ti"]][usable], studies[["nu"]][usable],
                               sqrt(studies[["nEff"]][usable])*d)))*
      stats::dnorm(d, sd=sqrt(g)), numeric(1))

  expected <- log(stats::integrate(integrand, 0, 1, rel.tol=1e-10)[["value"]]+
                    stats::integrate(integrand, 1, Inf, rel.tol=1e-10)[["value"]])

  expect_equal(res[["logMetaE"]], expected, tolerance=1e-6)
  expect_gt(res[["logMetaE"]], -50)
})

test_that("the imom e-value of the z-test is accurate when it is small", {
  # z = 0 and tau = 1: the integral is exp(-sqrt(2*nEff)) in closed form
  for (nEff in c(10, 100, 1000, 1e5)) {
    res <- saviZTestStat(z=0, n1=nEff, parameter=1, eType="imom")
    expect_equal(res[["logEValue"]], -sqrt(2*nEff), tolerance=1e-9)
    expect_equal(log(res[["eValue"]]), -sqrt(2*nEff), tolerance=1e-9)
  }

  # Unchanged where integrate() on the natural scale was accurate
  expect_equal(saviZTestStat(z=2.5, n1=30, parameter=0.25, eType="imom")[["eValue"]],
               stats::integrate(function(d) exp(
                 sqrt(30)*2.5*d-15*d^2+log(0.25)/2-lgamma(1/2)-log(d^2)-0.25/d^2),
                 -Inf, Inf, rel.tol=1e-10)[["value"]], tolerance=1e-7)

  # The two-sided e-value is the average of the one-sided ones
  sides <- vapply(c("greater", "less"), function(alternative)
    saviZTestStat(z=-3, n1=200, parameter=0.09, eType="imom",
                  alternative=alternative)[["eValue"]], numeric(1))
  expect_equal(saviZTestStat(z=-3, n1=200, parameter=0.09, eType="imom")[["eValue"]],
               mean(sides), tolerance=1e-10)
})

test_that("a given scale of the prior is not inverted for a one-sided test", {
  for (eType in c("eGauss", "eCauchy")) {
    expect_silent(designObj <- designSaviZ(meanDiffMin=0.3, parameter=0.2,
                                           eType=eType, alternative="greater"))
    expect_equal(unname(designObj[["parameter"]]), 0.2)

    expect_silent(designObj <- designSaviT(deltaMin=-0.3, parameter=3,
                                           eType=eType, alternative="less"))
    expect_equal(unname(designObj[["parameter"]]), 3)
  }

  expect_error(designSaviZ(meanDiffMin=0.3, parameter=-1, eType="eGauss",
                           alternative="greater"), "positive")
})

test_that("only a hazard ratio is inverted for a one-sided test", {
  expect_warning(hr <- checkAndReturnEsMinParameterSide(
    0.5, alternative="greater", esMinName="hrMin"), "1/hrMin")
  expect_equal(hr, 2)

  for (name in c("g", "kappaG"))
    expect_silent(expect_equal(checkAndReturnEsMinParameterSide(
      0.5, alternative="greater", esMinName=name), 0.5))
})

test_that("the one-sided mom e-value of the z-test is accurate when it is small", {
  # Reference: the integral, scaled by its closed-form value
  for (z in c(-8, -2, 0, 3)) {
    nEff <- 1e4
    g <- 0.49
    res <- saviZTestStat(z=z, n1=nEff, parameter=g, eType="mom",
                         alternative="greater")

    scaled <- stats::integrate(function(delta) exp(
      log(2)-log(g)+2*log(delta)+sqrt(nEff)*z*delta-nEff/2*delta^2+
        stats::dnorm(delta, sd=sqrt(g), log=TRUE)-res[["logEValue"]]),
      0, Inf, rel.tol=1e-10, abs.tol=0)[["value"]]

    expect_equal(scaled, 1, tolerance=1e-7)
    expect_equal(log(res[["eValue"]]), res[["logEValue"]])
  }

  expect_lt(saviZTestStat(z=-8, n1=1e4, parameter=0.49, eType="mom",
                          alternative="greater")[["logEValue"]], -15)
})

test_that("a small eCauchy e-value of the z-test is caught and corrected", {
  # The Cauchy prior is a normal prior with a random variance: with s
  # half-normal, g = kappaG^2/s^2
  nEff <- 1e7
  kappaG <- 1.4
  z <- 8

  res <- saviZTestStat(z=z, n1=nEff, parameter=kappaG, eType="eCauchy",
                       alternative="less")

  logIntegrand <- function(s) {
    ng <- nEff*kappaG^2/s^2
    log(2)-log1p(ng)/2+ng/(1+ng)*z^2/2+
      stats::pnorm(-sqrt(ng/(1+ng))*z, log.p=TRUE)+
      log(2)+stats::dnorm(s, log=TRUE)
  }

  scaled <- stats::integrate(function(s) exp(logIntegrand(s)-res[["logEValue"]]),
                             0, Inf, rel.tol=1e-10, abs.tol=0)[["value"]]

  expect_equal(scaled, 1, tolerance=1e-6)
  expect_lt(res[["eValue"]], 1e-4)

  # A large e-value is as before
  expect_equal(saviZTestStat(z=3, n1=100, parameter=0.4, eType="eCauchy")[["eValue"]],
               11.63044, tolerance=1e-6)
})

test_that("the one-sided eCauchy e-value of the t-test exists for data against the side", {
  # stats::dt(-12, 28, ncp=..., log=TRUE) is -Inf for all ncp > 0
  res <- saviTTestStatNEffNu(t=-12, nEff=30, nu=28, parameter=0.707,
                             eType="eCauchy", alternative="greater")
  expect_equal(res[["logEValue"]], -3.4199437, tolerance=1e-6)

  # Unchanged where the t-density was accurate
  expected <- stats::integrate(function(delta) 2/0.707*exp(
    stats::dt(2, df=28, ncp=sqrt(30)*delta, log=TRUE)-stats::dt(2, df=28, log=TRUE)+
      stats::dt(delta/0.707, df=1, log=TRUE)), 0, Inf, rel.tol=1e-10)[["value"]]
  expect_equal(saviTTestStatNEffNu(t=2, nEff=30, nu=28, parameter=0.707,
                                   eType="eCauchy", alternative="greater")[["eValue"]],
               expected, tolerance=1e-7)

  expect_equal(saviTTestStatTDensity(t=-12, parameter=0.5, nu=28, nEff=30,
                                     alternative="greater"),
               exp(computeLogNoncentralTRatio(-12, 28, sqrt(30)*0.5)))
})

test_that("only the exact logrank design takes the reciprocal of a hazard ratio", {
  expect_warning(designObj <- designSaviLogrank(hrMin=2, alternative="less"),
                 '"less".*1/hrMin')
  expect_equal(unname(designObj[["parameter"]]), 0.5)
  expect_equal(unname(designObj[["esMin"]]), 0.5)

  expect_warning(designObj <- designSaviLogrank(hrMin=0.5, alternative="greater"),
                 "1/hrMin")
  expect_equal(unname(designObj[["parameter"]]), 2)

  # The Gaussian test is defined on the log hazard ratio
  designObj <- suppressWarnings(designSaviLogrank(hrMin=2, alternative="less",
                                                  exact=FALSE, eType="eGauss"))
  expect_equal(unname(designObj[["esMin"]]), 2)
  expect_equal(unname(designObj[["parameter"]]), 2)
})
