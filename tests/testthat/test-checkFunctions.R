test_that("deltaMinRule gives the least favourable g of the anova", {
  expect_equal(computeGAnova(0.5, K=4, deltaMinRule="oneGroup")$parameter, 2*0.5^2/4)

  for (K in 3:6) {
    least <- computeGAnova(0.5, K=K, deltaMinRule="worstCase")

    expect_equal(least$parameter, 0.5^2/(K-1))
    expect_equal(least$parameter,
                 computeGAnova(0.5*c(1, rep(1/2, K-2)))$parameter)

    # Not larger than g of any configuration with a pair differing by 0.5
    expect_true(least$parameter <= computeGAnova(0.5, K=K, deltaMinRule="oneGroup")$parameter)
    expect_true(least$parameter <=
                  computeGAnova(c(0.5, rep(0, K-2)))$parameter + 1e-12)
  }

  # With two groups the rules coincide
  expect_equal(computeGAnova(0.5, K=2, deltaMinRule="worstCase")$parameter,
               computeGAnova(0.5, K=2)$parameter)

  designObj <- designSaviAnova(deltaMin=0.5, K=4,
                               deltaMinRule="worstCase")
  expect_equal(unname(designObj$parameter), 0.5^2/3)

  designAncova <- designSaviAncova(deltaMin=0.5, K=4, p=2,
                                   deltaMinRule="worstCase")
  expect_equal(unname(designAncova$parameter), 0.5^2/3)

  # The default is unchanged, and a vector is not affected by the rule
  expect_equal(unname(designSaviAnova(deltaMin=0.5, K=4, deltaMinRule="oneGroup")$parameter), 0.125)
  expect_equal(
    computeGAnova(c(0.5, 0.2, 0.1), deltaMinRule="worstCase")$parameter,
    computeGAnova(c(0.5, 0.2, 0.1))$parameter)
  expect_error(designSaviAnova(deltaMin=0.5, K=4, deltaMinRule="other"))
})

test_that("The checks of the logrank test are separate functions", {
  survData <- generateSurvData(nP=20, nT=20, lambdaP=0.02, lambdaT=0.01,
                               seed=1)
  survTime <- survival::Surv(survData$time, survData$status)

  checked <- checkSaviLogrankTestInput(survTime, survData$group, pilot=TRUE)
  expect_true(is.factor(checked$group))
  expect_equal(length(checked$groupLevels), 2)

  expect_error(checkSaviLogrankTestInput(survTime, survData$group),
               "Please provide a savi logrank design object",
               class="saviInputError")
  expect_error(checkSaviLogrankData(survData$time, survData$group),
               "not of class 'Surv'", class="saviInputError")
  expect_error(checkSaviLogrankData(survTime, rep(1:4, 10)),
               "K-sample log rank test", class="saviInputError")
  expect_error(checkSaviLogrankData(NULL, survData$group),
               "Can't extract survTime", class="saviInputError")
  expect_warning(checkSaviLogrankDesign(designSaviT(deltaMin=0.5, nPlan=10)),
                 "not constructed for the logrank test")

  # The test itself gives the same errors
  expect_error(saviLogrankTest(survTime ~ group, data=survData),
               "Please provide a savi logrank design object")
})

test_that("The checks of the anova and ancova are separate functions", {
  set.seed(1)
  dat <- data.frame(y=rnorm(30), arm=gl(3, 10), age=rnorm(30))

  expect_true(checkSaviOneWayFormula(y ~ arm))
  expect_error(checkSaviOneWayFormula(NULL), "'formula' missing or incorrect",
               class="saviInputError")
  expect_error(checkSaviOneWayFormula(y ~ arm + age),
               "one grouping factor is needed", class="saviInputError")
  expect_true(checkSaviOneWayFormula(y ~ arm + age, wantCovariates=TRUE))

  checked <- checkSaviOneWayModelFrame(
    stats::model.frame(y ~ arm + age, data=dat), wantCovariates=TRUE)
  expect_equal(checked$group, "arm")
  expect_equal(checked$covariateLabels, "age")
  expect_equal(nlevels(checked$groupingFactor), 3)
  expect_equal(unname(checked$response), dat$y)

  expect_error(
    checkSaviOneWayModelFrame(stats::model.frame(y ~ arm*age, data=dat),
                              wantCovariates=TRUE),
    "Interactions", class="saviInputError")
  expect_error(
    checkSaviOneWayModelFrame(stats::model.frame(y ~ arm + age, data=dat),
                              group="sex", wantCovariates=TRUE),
    "is not a term", class="saviInputError")
  expect_error(
    checkSaviOneWayModelFrame(
      stats::model.frame(y ~ arm, data=droplevels(dat[dat$arm=="1", ]))),
    "at least 2 levels", class="saviInputError")

  designObj <- designSaviAnova(deltaMin=0.5, K=3, deltaMinRule="oneGroup")
  expect_error(saviAnovaOne(y ~ arm + age, data=dat, designObj=designObj),
               "one grouping factor is needed", class="saviInputError")
})

test_that("The checks of saviMa and saviNma are separate functions", {
  designObj <- designSaviZ(meanDiffMin=0.3)

  checked <- checkSaviMaInput(list(yi=c(0.2, 0.4), vi=c(0.01, 0.02)),
                              measure="GEN", designObj=designObj)
  expect_equal(checked$k, 2)
  expect_equal(checked$labels, c("Study 1", "Study 2"))
  expect_equal(checked$analysisType, "z")

  # A standard error is turned into a variance
  checkedSe <- checkSaviMaData(list(yi=c(0.2, 0.4), sei=c(0.1, 0.2)),
                               measure="GEN", designObj=designObj)
  expect_equal(checkedSe$vars$vi, c(0.01, 0.04))

  expect_error(checkSaviMaInput(list(yi=1:2), measure="GEN",
                                designObj=designObj),
               "needs vi", class="saviInputError")
  expect_error(checkSaviMaInput(list(yi=1:2, vi=1:3), measure="GEN",
                                designObj=designObj),
               "not all of the same length", class="saviInputError")
  expect_error(checkSaviMaSettings(NULL), "Please provide a designObj",
               class="saviInputError")
  expect_error(checkSaviMaSettings(designObj, alphaMeta=2),
               class="saviInputError")
  expect_error(suppressWarnings(
    checkSaviMaData(list(m1i=1, m2i=0, sd1i=1, sd2i=1, n1i=10, n2i=10),
                    measure="MD", designObj=designObj)),
               "needs a designObj with testType", class="saviInputError")

  designNma <- designSaviAnova(deltaMin=0.5, K=3, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  expect_equal(checkSaviNmaSettings(designNma), unname(designNma$parameter))
  expect_error(checkSaviNmaSettings(NULL), "Please provide a designObj",
               class="saviInputError")

  checkedNma <- checkSaviNmaData(
    y=c(0, 0.3, 0, 0.5), v=rep(0.02, 4), arms=c("A", "B", "A", "C"),
    studyVec=c(1, 1, 2, 2), reference="B")
  expect_equal(checkedNma$treatLevels, c("B", "A", "C"))
  expect_equal(checkedNma$K, 3)
  expect_equal(checkedNma$nStudies, 2)
  expect_false(checkedNma$contrastBased)

  expect_error(checkSaviNmaData(y=c(0, 0.3, 0.1), v=rep(0.02, 3),
                                arms=c("A", "B", "A"), studyVec=c(1, 1, 2)),
               "has one arm", class="saviInputError")
  expect_error(checkSaviNmaData(y=c(0, 0.3), v=rep(0.02, 2),
                                arms=c("A", "A"), studyVec=c(1, 1)),
               class="saviInputError")
  expect_error(checkSaviNmaData(y=c(0.2, 0.3), v=c(0.02, 0.02),
                                arms1=c("A", "A"), arms2=c("A", "B")),
               "compares a treatment with itself", class="saviInputError")
  expect_error(checkSaviNmaData(y=c(0, 0.3), v=rep(0.02, 2),
                                arms=c("A", "B"), studyVec=c(1, 1),
                                reference="Z"),
               "reference is not one of the treatments",
               class="saviInputError")
})
