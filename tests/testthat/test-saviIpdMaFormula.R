# Unit tests for the formula interface of saviIpdMa(), and for column names
# as character strings in saviMa() and saviNma()

renameIpd <- function(dat) {
  oldNames <- c("site", "outcome", "outcome2", "group", "covariate")
  newNames <- c("hospital", "sbp", "sbpBefore", "arm", "age")
  names(dat)[match(oldNames, names(dat), nomatch=0)] <-
    newNames[oldNames %in% names(dat)]
  dat
}

expectSameResult <- function(resFormula, resOld) {
  for (item in c("logMetaE", "logMetaERelevance", "logEValues",
                 "logERelevance", "nSamples", "stopDecision",
                 "metaStopDecision", "nUsed"))
    expect_equal(unname(resFormula[[item]]), unname(resOld[[item]]))

  expect_equal(resFormula$paths$logMetaE, resOld$paths$logMetaE)
}

test_that("saviIpdMa: the formula gives the same as the data frame", {
  # Two-sample t-test, with a relevance test
  set.seed(1)
  dat <- generateIpdData(60, 0.5, nSites=3)
  designObj <- designSaviT(0.7, relevanceTest=TRUE, testType="twoSample")
  resOld <- saviIpdMa(dat, designObj, alphaMeta=0.02)
  resFormula <- saviIpdMa(sbp ~ arm | hospital, data=renameIpd(dat),
                          designObj=designObj, alphaMeta=0.02)

  expectSameResult(resFormula, resOld)
  expect_equal(resFormula$settings$formula, sbp ~ arm | hospital)
  expect_output(print(resFormula), "formula: sbp ~ arm | hospital", fixed=TRUE)

  # The data frame with the names of the columns
  resNames <- saviIpdMa(renameIpd(dat), designObj, alphaMeta=0.02,
                        siteCol="hospital", outcomeCol="sbp", groupCol="arm")
  expectSameResult(resNames, resOld)

  # One-sample z-test
  set.seed(2)
  dat <- generateIpdData(20, 1, nSites=2, testType="oneSample", sigma=2)
  designObj <- designSaviZ(meanDiffMin=1.4, sigma=2, testType="oneSample")
  expectSameResult(saviIpdMa(sbp ~ 1 | hospital, data=renameIpd(dat),
                             designObj=designObj, alphaMeta=0.05),
                   saviIpdMa(dat, designObj, alphaMeta=0.05))

  # Paired t-test, with Pair and with cbind
  set.seed(3)
  dat <- generateIpdData(20, 1, nSites=2, testType="paired")
  designObj <- designSaviT(0.7, testType="paired")
  resOld <- saviIpdMa(dat, designObj, alphaMeta=0.05)

  expectSameResult(saviIpdMa(Pair(sbp, sbpBefore) ~ 1 | hospital,
                             data=renameIpd(dat), designObj=designObj,
                             alphaMeta=0.05), resOld)
  expectSameResult(saviIpdMa(cbind(sbp, sbpBefore) ~ 1 | hospital,
                             data=renameIpd(dat), designObj=designObj,
                             alphaMeta=0.05), resOld)
})

test_that("saviIpdMa: formulas for correlations and the ancova", {
  # Correlation in one group
  set.seed(4)
  dat <- generateIpdData(60, 0.6, nSites=2, analysisType="correlation",
                         testType="oneSample")
  designObj <- designSaviZ(meanDiffMin=atanh(0.5), testType="oneSample")

  expectSameResult(saviIpdMa(~ sbp + sbpBefore | hospital, data=renameIpd(dat),
                             designObj=designObj, alphaMeta=0.05),
                   saviIpdMa(dat, designObj, alphaMeta=0.05,
                             analysisType="correlation"))

  # Correlations in two groups
  set.seed(5)
  dat <- generateIpdData(60, 0.6, nSites=2, analysisType="correlation",
                         testType="twoSample")
  designObj <- designSaviZ(meanDiffMin=atanh(0.5), testType="twoSample")

  expectSameResult(saviIpdMa(~ sbp + sbpBefore + arm | hospital,
                             data=renameIpd(dat), designObj=designObj,
                             alphaMeta=0.05),
                   saviIpdMa(dat, designObj, alphaMeta=0.05,
                             analysisType="correlation"))

  # Anova and ancova
  set.seed(6)
  dat <- generateIpdData(40, nSites=2, analysisType="ancova",
                         groupEffects=c("a"=0, "b"=0.5, "c"=1))
  designAnova <- designSaviAnova(deltaMin=0.5, K=3)
  designAncova <- designSaviAncova(deltaMin=0.5, K=3, p=1)

  expectSameResult(saviIpdMa(sbp ~ arm | hospital, data=renameIpd(dat),
                             designObj=designAnova, alphaMeta=0.05),
                   saviIpdMa(dat, designAnova, alphaMeta=0.05))

  resFormula <- saviIpdMa(sbp ~ arm + age | hospital, data=renameIpd(dat),
                          designObj=designAncova, alphaMeta=0.05)

  expectSameResult(resFormula,
                   saviIpdMa(dat, designAncova, alphaMeta=0.05,
                             covariateCols="covariate"))
  expect_equal(resFormula$settings$covariates, "age")

  # Terms can be expressions
  dat2 <- renameIpd(dat)
  dat2$ageMonths <- 12*dat2$age

  expectSameResult(saviIpdMa(sbp ~ arm + I(ageMonths/12) | hospital, data=dat2,
                             designObj=designAncova, alphaMeta=0.05),
                   resFormula)
})

test_that("saviIpdMa: site without a bar, and the order of arrival", {
  set.seed(7)
  dat <- generateIpdData(40, 0.8, nSites=2)
  designObj <- designSaviT(0.7, testType="twoSample")
  resOld <- saviIpdMa(dat, designObj, alphaMeta=0.01)

  # No bar: the site is taken from siteCol
  expectSameResult(saviIpdMa(outcome ~ group, data=dat, designObj=designObj,
                             alphaMeta=0.01), resOld)
  expectSameResult(saviIpdMa(sbp ~ arm, data=renameIpd(dat),
                             designObj=designObj, alphaMeta=0.01,
                             siteCol="hospital"), resOld)

  # timeCol puts shuffled rows back in order of arrival
  set.seed(8)
  shuffled <- dat[sample(nrow(dat)), ]

  expectSameResult(saviIpdMa(shuffled, designObj, alphaMeta=0.01,
                             timeCol="timeRecord"), resOld)
  expectSameResult(saviIpdMa(outcome ~ group | site, data=shuffled,
                             designObj=designObj, alphaMeta=0.01,
                             timeCol="timeRecord"), resOld)
})

test_that("saviIpdMa: the formula is checked against the designObj", {
  set.seed(9)
  dat <- generateIpdData(20, 0.5, nSites=2)
  designTwo <- designSaviT(0.7, testType="twoSample")
  designOne <- designSaviT(0.7, testType="oneSample")
  designPaired <- designSaviT(0.7, testType="paired")

  expect_error(saviIpdMa(outcome ~ 1 | site, data=dat, designObj=designTwo),
               "has no group")
  expect_error(saviIpdMa(outcome ~ group | site, data=dat, designObj=designOne),
               "should be 1")
  expect_error(saviIpdMa(outcome ~ group | site, data=dat,
                         designObj=designPaired), "Pair")
  expect_error(saviIpdMa(outcome ~ group + timeRecord | site, data=dat,
                         designObj=designTwo), "Covariates")
  expect_error(saviIpdMa(outcome ~ group*site | site, data=dat,
                         designObj=designTwo), "Interactions")
  expect_error(saviIpdMa(outcome ~ group | site, data=dat,
                         designObj=designTwo, groupCol="group"),
               "given by the formula")
  expect_error(saviIpdMa(outcome ~ group, data=dat[, names(dat) != "site"],
                         designObj=designTwo), "no site")
  expect_error(saviIpdMa(outcome ~ group | site, designObj=designTwo),
               "provide data")
  expect_error(saviIpdMa(1:3, designTwo), "data frame, or a formula")
})

test_that("saviMa and saviNma: column names as character strings", {
  studies <- data.frame(trial=c("a", "b", "c"), estimate=c(0.31, 0.12, 0.45),
                        stdErr=c(0.15, 0.11, 0.21))
  designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample")

  resNames <- saviMa(yi=estimate, sei=stdErr, slab=trial, data=studies,
                     designObj=designObj)
  resStrings <- saviMa(yi="estimate", sei="stdErr", slab="trial",
                       data=studies, designObj=designObj)

  expect_equal(resStrings$logMetaE, resNames$logMetaE)
  expect_equal(resStrings$studies, resNames$studies)

  # From within a function
  wrapper <- function(dat, estimateName, seName) {
    saviMa(yi=estimateName, sei=seName, data=dat, designObj=designObj)
  }

  expect_equal(wrapper(studies, "estimate", "stdErr")$logMetaE,
               resNames$logMetaE)

  arms <- data.frame(trial=c("s1", "s1", "s2", "s2", "s3", "s3"),
                     drug=c("A", "B", "A", "C", "B", "C"),
                     meanChange=c(0.1, 0.6, 0.0, 0.9, 0.5, 1.0),
                     variance=rep(0.04, 6))
  designNma <- designSaviAnova(deltaMin=0.5, K=3, sigmaKnown=TRUE)

  expect_equal(
    saviNma(yi="meanChange", vi="variance", treat="drug", study="trial",
            data=arms, designObj=designNma)$logMetaE,
    saviNma(yi=meanChange, vi=variance, treat=drug, study=trial, data=arms,
            designObj=designNma)$logMetaE)
})
