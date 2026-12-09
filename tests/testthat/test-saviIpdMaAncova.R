# Unit tests for the analysis of (co)variance in saviIpdMa()

test_that("computeIpdMaAncovaEValue: hand computed example", {
  # y = (1, 3, 4, 7), z = (-1, 1, -1, 1), the last two in the second group,
  # g = 1: the ancova e-value is (100/51)/sqrt(2), see the tests of
  # saviAncovaOneB. With sigma = 2 known it is exp(49/64)/sqrt(2).
  y <- c(1, 3, 4, 7)
  z <- c(-1, 1, -1, 1)
  secondGroup <- c(0, 0, 1, 1)
  crossMat <- crossprod(cbind(1, z, secondGroup, y))

  expect_equal(computeIpdMaAncovaEValue(crossMat, nCovariates=1,
                                        parameter=1)$eValue,
               (100/51)/sqrt(2))
  expect_equal(computeIpdMaAncovaEValue(crossMat, nCovariates=1, parameter=1,
                                        sigma=2)$eValue,
               exp(49/64)/sqrt(2))

  # Without the covariate: the anova e-value of a: 1, 3 and b: 4, 7
  crossMat0 <- crossprod(cbind(1, secondGroup, y))
  designObj <- designSaviAnova(deltaMin=1, K=2)
  dat <- data.frame(y=y, g=factor(secondGroup))

  expect_equal(computeIpdMaAncovaEValue(crossMat0, nCovariates=0,
                                        parameter=1)$eValue,
               suppressWarnings(saviAnovaOneB(y ~ g, data=dat, designObj=designObj,
                                              sequential=FALSE)$eValue),
               ignore_attr=TRUE)

  # Too few observations, or collinear covariates: e-value one
  expect_equal(computeIpdMaAncovaEValue(crossMat[1:2, 1:2]*0+
                                          crossprod(cbind(1, z, secondGroup, y)[1:2, ])[1:2, 1:2],
                                        nCovariates=0, parameter=1)$eValue, 1) |>
    suppressWarnings()
  constantCovariate <- crossprod(cbind(1, 2, secondGroup, y))
  expect_equal(computeIpdMaAncovaEValue(constantCovariate, nCovariates=1,
                                        parameter=1)$eValue, 1)
})

test_that("saviIpdMa: the ancova path of a site is that of saviAncovaOneB", {
  set.seed(1)
  dat <- generateIpdData(n=c(40, 30), analysisType="ancova",
                          groupEffects=c(A=0, B=0.5, C=1))

  expect_equal(names(dat), c("uid", "site", "outcome", "group", "covariate",
                             "timeRecord"))
  expect_equal(nrow(dat), 70)
  expect_equal(levels(dat$group), c("A", "B", "C"))

  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1)
  res <- saviIpdMa(dat, designObj, alphaMeta=1e-12, covariateCols="covariate")

  expect_s3_class(res, "saviIpdMa")
  expect_equal(res$settings$analysisType, "ancova")
  expect_equal(res$logMetaE, sum(res$logEValues))
  expect_equal(res$metaStopDecision, 0L)

  for (site in levels(dat$site)) {
    siteData <- dat[dat$site==site, ]
    reference <- suppressWarnings(
      saviAncovaOneB(outcome ~ group + covariate, data=siteData,
                     designObj=designObj, sequential=TRUE))
    sitePath <- res$paths[res$paths$site==site, ]

    expect_equal(nrow(sitePath), nrow(siteData))
    expect_equal(exp(sitePath$logE), as.numeric(reference$eValueVec),
                 tolerance=1e-8)
    expect_equal(exp(res$logEValues[[site]]), as.numeric(reference$eValue),
                 tolerance=1e-8)
  }

  # Without covariates: the anova
  designObjAnova <- designSaviAnova(deltaMin=0.5, K=3)
  resAnova <- saviIpdMa(dat, designObjAnova, alphaMeta=1e-12)

  siteData <- dat[dat$site=="site1", ]
  reference <- suppressWarnings(
    saviAnovaOneB(outcome ~ group, data=siteData, designObj=designObjAnova,
                  sequential=FALSE))
  expect_equal(exp(resAnova$logEValues[["site1"]]), as.numeric(reference$eValue),
               tolerance=1e-8)

  # The baseline of a site does not matter
  dat2 <- dat
  dat2$outcome[dat2$site=="site2"] <- dat2$outcome[dat2$site=="site2"]+100
  expect_equal(saviIpdMa(dat2, designObj, alphaMeta=1e-12,
                         covariateCols="covariate")$logMetaE, res$logMetaE)

  expect_output(print(res), "Savi One-Way Ancova IPD Meta-Analysis")
  expect_output(print(resAnova), "Savi One-Way Anova IPD Meta-Analysis")

  pdf(NULL)
  on.exit(dev.off())
  expect_null(plot(res))
})

test_that("saviIpdMa: stopping, missing values and checks for the ancova", {
  set.seed(2)
  dat <- generateIpdData(n=c(150, 150), analysisType="ancova",
                          groupEffects=c(A=0, B=0.8, C=1.6))
  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1)

  res <- saviIpdMa(dat, designObj, alphaMeta=0.05, covariateCols="covariate")

  expect_equal(res$metaStopDecision, 1L)
  expect_lt(res$nUsed, nrow(dat))
  expect_gte(res$logMetaE, log(20))

  # A row with a missing covariate is skipped. Data without an effect, so
  # that no site stops early
  set.seed(3)
  datNull <- generateIpdData(n=c(30, 30), analysisType="ancova",
                              groupEffects=c(A=0, B=0, C=0))
  resFull <- saviIpdMa(datNull, designObj, alphaMeta=1e-12,
                       covariateCols="covariate")
  expect_true(all(resFull$stopDecision==0))
  expect_equal(sum(resFull$nSamples), nrow(datNull))

  datNull$covariate[3] <- NA
  resNa <- saviIpdMa(datNull, designObj, alphaMeta=1e-12,
                     covariateCols="covariate")
  expect_equal(sum(resNa$nSamples), nrow(datNull)-1)

  expect_error(saviIpdMa(dat, designSaviT(deltaMin=0.5, testType="twoSample"),
                         covariateCols="covariate"), "covariateCols")
  expect_error(saviIpdMa(dat, designObj, analysisType="t"), "ancova")
  expect_error(saviIpdMa(dat, designObj, covariateCols="nope"), "misses")
  expect_warning(saviIpdMa(dat, designSaviAncova(deltaMin=0.5, K=4, p=1),
                           alphaMeta=1e-12, covariateCols="covariate"),
                 "4 groups")
})
