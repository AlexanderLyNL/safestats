# The vectorised analysis of an order of arrival has to give what saviIpdMa()
# gives on the data in that order. This is checked for the combinations of
# test, e-variable and stopping rule below.

expectSameAsSaviIpdMa <- function(dat, designObj, ..., nOrders=4, info=NULL) {
  prepared <- saviIpdMa(dat, designObj, ..., wantPrepared=TRUE)

  for (i in seq_len(nOrders)) {
    someOrder <- sample.int(nrow(dat))

    vectorised <- simulateOneIpdMaOrder(prepared, someOrder, firstStretch=16L)
    sequential <- saviIpdMa(dat[someOrder, ], designObj, ..., wantPaths=FALSE)

    for (item in c("logMetaE", "logMetaERelevance", "logEValues",
                   "logERelevance", "nSamples", "stopDecision",
                   "metaStopDecision", "nUsed"))
      testthat::expect_equal(vectorised[[item]], sequential[[item]],
                             tolerance=1e-8, info=paste(info, item, i))
  }
}

test_that("computeIpdMaSitePaths mirrors computeIpdMaSiteEValues", {
  set.seed(1)

  for (analysisType in c("t", "z")) {
    for (testType in c("oneSample", "twoSample")) {
      for (varEqual in c(TRUE, FALSE)) {
        designObj <- if (analysisType=="t")
          designSaviT(deltaMin=0.5, testType=testType, relevanceTest=TRUE)
        else
          designSaviZ(meanDiffMin=0.5, testType=testType, relevanceTest=TRUE)

        designObj[["varEqual"]] <- varEqual

        n <- 25
        x <- rnorm(n, 0.3)
        isFirst <- if (testType=="twoSample") sample(c(TRUE, FALSE), n, TRUE) else
          rep(TRUE, n)
        centreX <- x[1]
        xCentred <- x-centreX

        n1 <- cumsum(isFirst)
        sum1 <- cumsum(isFirst*xCentred)
        sumSq1 <- cumsum(isFirst*xCentred^2)
        isSecond <- !isFirst
        n2 <- cumsum(isSecond)
        sum2 <- cumsum(isSecond*xCentred)
        sumSq2 <- cumsum(isSecond*xCentred^2)

        vectorised <- computeIpdMaSitePaths(
          n1=n1, sum1=sum1, sumSq1=sumSq1, n2=n2, sum2=sum2, sumSq2=sumSq2,
          centreX=centreX, designObj=designObj, analysisType=analysisType,
          testType=testType, relevanceTest=TRUE)

        for (k in seq_len(n)) {
          siteStats <- c(n1[k], sum1[k], sumSq1[k], 0, 0, 0,
                         n2[k], sum2[k], sumSq2[k], 0, 0, 0)

          scalar <- safestats:::computeIpdMaSiteEValues(
            siteStats=siteStats, centreX=centreX, designObj=designObj,
            analysisType=analysisType, testType=testType, relevanceTest=TRUE)

          info <- paste(analysisType, testType, varEqual, k)

          if (is.null(scalar)) {
            expect_true(is.na(vectorised$logE[k]), info=info)
          } else {
            expect_equal(vectorised$logE[k], log(scalar$eValue),
                         tolerance=1e-9, info=info)
            expect_equal(vectorised$logERelevance[k], log(scalar$eRelevance),
                         tolerance=1e-9, info=info)
          }
        }
      }
    }
  }
})

test_that("An order of a two-sample t analysis equals saviIpdMa", {
  set.seed(2)
  dat <- generateIpdData(c(30, 45, 60, 25), c(0.6, 0.2, 0.5, 0), nSites=4)

  for (eType in c("mom", "eGauss", "grow")) {
    designObj <- designSaviT(deltaMin=0.5, testType="twoSample", eType=eType,
                             relevanceTest=TRUE, alphaRelevance=0.05)

    for (siteStop in c(FALSE, TRUE))
      expectSameAsSaviIpdMa(dat, designObj, alphaMeta=0.01, siteStop=siteStop,
                            info=paste(eType, siteStop))
  }
})

test_that("An order equals saviIpdMa for one-sided, Welch and no relevance test", {
  set.seed(3)
  dat <- generateIpdData(c(40, 50, 30), c(0.5, 0.4, 0.1), nSites=3)

  designGreater <- designSaviT(deltaMin=0.5, testType="twoSample",
                               alternative="greater", relevanceTest=TRUE)
  expectSameAsSaviIpdMa(dat, designGreater, alphaMeta=0.01, siteStop=TRUE,
                        info="greater")

  designLess <- suppressWarnings(
    designSaviT(deltaMin=0.5, testType="twoSample", alternative="less",
                relevanceTest=TRUE))
  expectSameAsSaviIpdMa(dat, designLess, alphaMeta=0.01, info="less")

  designWelch <- designSaviT(deltaMin=0.5, testType="twoSample",
                             varEqual=FALSE, relevanceTest=TRUE)
  expectSameAsSaviIpdMa(dat, designWelch, alphaMeta=0.01, siteStop=TRUE,
                        info="Welch")

  designPlain <- designSaviT(deltaMin=0.5, testType="twoSample")
  expectSameAsSaviIpdMa(dat, designPlain, alphaMeta=0.001, info="no relevance")

  # A threshold that is never reached: all participants are used
  expectSameAsSaviIpdMa(dat, designPlain, alphaMeta=1e-30,
                        info="no stop", nOrders=2)
})

test_that("An order equals saviIpdMa for one-sample, paired and z analyses", {
  set.seed(4)

  datOne <- generateIpdData(c(30, 40, 20), c(0.5, 0.3, 0), nSites=3,
                            testType="oneSample")
  designOne <- designSaviT(deltaMin=0.5, testType="oneSample",
                           relevanceTest=TRUE)
  expectSameAsSaviIpdMa(datOne, designOne, alphaMeta=0.01, siteStop=TRUE,
                        info="t one-sample")

  datPaired <- generateIpdData(c(30, 40), c(0.5, 0.3), nSites=2,
                               testType="paired")
  designPaired <- designSaviT(deltaMin=0.5, testType="paired",
                              relevanceTest=TRUE)
  expectSameAsSaviIpdMa(datPaired, designPaired, alphaMeta=0.01,
                        info="t paired")

  datTwo <- generateIpdData(c(30, 45, 60), c(0.6, 0.2, 0.5), nSites=3)

  for (eType in c("mom", "eGauss", "grow")) {
    designZ <- designSaviZ(meanDiffMin=0.5, testType="twoSample", eType=eType,
                           relevanceTest=TRUE)
    expectSameAsSaviIpdMa(datTwo, designZ, alphaMeta=0.01, siteStop=TRUE,
                          info=paste("z two-sample", eType), nOrders=2)
  }

  designZOne <- designSaviZ(meanDiffMin=0.5, testType="oneSample",
                            relevanceTest=TRUE)
  expectSameAsSaviIpdMa(datOne, designZOne, alphaMeta=0.01,
                        info="z one-sample")
})

test_that("An order equals saviIpdMa with missing values and a sample size limit", {
  set.seed(5)
  dat <- generateIpdData(c(40, 50, 30), c(0.5, 0.4, 0.1), nSites=3)
  dat$outcome[c(3, 17, 60, 101)] <- NA
  dat$group[c(8, 90)] <- NA

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE)
  expectSameAsSaviIpdMa(dat, designObj, alphaMeta=0.01, siteStop=TRUE,
                        info="missing")

  designPlanned <- designObj
  designPlanned[["nPlan"]] <- c(12, 9)
  expectSameAsSaviIpdMa(dat, designPlanned, alphaMeta=0.001, nPlanLimit=TRUE,
                        info="nPlanLimit")
  expectSameAsSaviIpdMa(dat, designPlanned, alphaMeta=0.001, nPlanLimit=TRUE,
                        siteStop=TRUE, info="nPlanLimit and siteStop")
})

test_that("simulateIpdMaOrders gives the same with both methods", {
  set.seed(6)
  dat <- generateIpdData(c(30, 45, 60), c(0.6, 0.2, 0.5), nSites=3)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE)

  vectorised <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.01,
                                    siteStop=TRUE, nSim=8, seed=1)
  sequential <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.01,
                                    siteStop=TRUE, nSim=8, seed=1,
                                    method="sequential")

  expect_equal(vectorised$method, "vectorised")
  expect_equal(sequential$method, "sequential")

  for (item in c("logMetaE", "logMetaERelevance", "metaStopDecision", "nUsed",
                 "totalStoppingTimes", "logEValues", "logERelevance",
                 "nSamples", "stopDecision"))
    expect_equal(vectorised[[item]], sequential[[item]], tolerance=1e-8,
                 info=item)

  # The formula interface
  byFormula <- simulateIpdMaOrders(outcome ~ group | site, data=dat,
                                   designObj=designObj, alphaMeta=0.01,
                                   siteStop=TRUE, nSim=8, seed=1)
  expect_equal(byFormula$logMetaE, vectorised$logMetaE)
  expect_equal(byFormula$nUsed, vectorised$nUsed)

  expect_s3_class(vectorised, "saviIpdMaSim")
  expect_equal(dim(vectorised$nSamples), c(8L, 3L))
  expect_output(print(vectorised), "random orders")
})

test_that("simulateIpdMaOrders leaves the random number generator as it was", {
  set.seed(7)
  dat <- generateIpdData(20, 0.5, nSites=2)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  set.seed(123)
  expected <- runif(1)

  set.seed(123)
  first <- simulateIpdMaOrders(dat, designObj, nSim=3, seed=5)
  expect_equal(runif(1), expected)

  # The same seed gives the same orders
  second <- simulateIpdMaOrders(dat, designObj, nSim=3, seed=5)
  expect_equal(first$nUsed, second$nUsed)
  expect_equal(first$logMetaE, second$logMetaE)
})

test_that("simulateIpdMaOrders falls back on saviIpdMa where needed", {
  set.seed(8)

  # An ancova
  dat <- generateIpdData(30, nSites=2, analysisType="ancova",
                         groupEffects=c(A=0, B=0.5, C=1))
  designObj <- designSaviAncova(deltaMin=0.5, K=3)

  simResult <- simulateIpdMaOrders(outcome ~ group + covariate | site,
                                   data=dat, designObj=designObj, nSim=2,
                                   seed=1)
  expect_equal(simResult$method, "sequential")
  expect_error(simulateIpdMaOrders(outcome ~ group + covariate | site,
                                   data=dat, designObj=designObj, nSim=2,
                                   method="vectorised"), "only available")

  # An e-variable without a vectorised form
  datTwo <- generateIpdData(15, 0.5, nSites=2)
  designCauchy <- designSaviZ(meanDiffMin=0.5, testType="twoSample",
                              eType="eCauchy")
  expect_equal(simulateIpdMaOrders(datTwo, designCauchy, nSim=2,
                                   seed=1)$method, "sequential")

  expect_error(simulateIpdMaOrders(datTwo, designCauchy, nSim=2,
                                   timeCol="timeRecord"), "timeCol")
})

test_that("simulateMaOrders equals saviMa on the reordered studies", {
  dat <- generateMaData(nStudies=9, n=40, esTrue=0.35, measure="MD", seed=2)
  designObj <- designSaviT(deltaMin=0.3, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)

  res <- saviMa(data=dat, designObj=designObj, alphaMeta=0.01)
  simResult <- simulateMaOrders(res, nSim=12, seed=3)

  expect_s3_class(simResult, "saviMaSim")
  expect_equal(dim(simResult$orders), c(12L, 9L))

  for (i in 1:12) {
    someOrder <- simResult$orders[i, ]
    studies <- saviMa(data=dat[someOrder, ], designObj=designObj,
                      alphaMeta=0.01)$studies

    isRejection <- studies$logMetaE >= log(1/0.01)
    isIrrelevance <- !isRejection & studies$logMetaERelevance <= log(0.01)

    firstStop <- which(isRejection | isIrrelevance)[1]
    nStudies <- if (is.na(firstStop)) 9L else firstStop

    expect_equal(simResult$nStudies[i], nStudies)
    expect_equal(simResult$logMetaE[i], studies$logMetaE[nStudies])
    expect_equal(simResult$logMetaERelevance[i],
                 studies$logMetaERelevance[nStudies])
    expect_equal(simResult$totalStoppingTimes[i],
                 sum(studies$nSamples[1:nStudies]))
    expect_equal(simResult$metaStopDecision[i],
                 if (isRejection[nStudies]) 1L else
                   if (isIrrelevance[nStudies]) -1L else 0L)
  }

  expect_output(print(simResult), "random orders of the studies")

  # With all studies the order does not matter
  resStrict <- saviMa(data=dat, designObj=designObj, alphaMeta=1e-40)
  simStrict <- simulateMaOrders(resStrict, nSim=5, seed=1)
  expect_equal(simStrict$nStudies, rep(9L, 5))
  expect_equal(simStrict$logMetaE, rep(resStrict$logMetaE, 5))

  resCe <- saviMa(yi=c(0.3, 0.2, 0.4), vi=c(0.02, 0.03, 0.02),
                  designObj=designSaviZ(meanDiffMin=0.3, testType="twoSample"),
                  method="CE")
  expect_error(simulateMaOrders(resCe), "product")
})

test_that("Order simulations of correlations are vectorised and equal saviIpdMa", {
  for (testType in c("oneSample", "twoSample")) {
    set.seed(11)
    dat <- generateIpdData(c(30, 45, 25), 0.4, nSites=3,
                           analysisType="correlation", testType=testType)
    designObj <- designSaviZ(meanDiffMin=0.5, testType=testType,
                             relevanceTest=TRUE, nPlan=if (testType=="twoSample") c(30, 30) else 40,
                             nSim=10, pb=FALSE)

    for (siteStop in c(FALSE, TRUE)) {
      fast <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.01,
                                  analysisType="correlation",
                                  siteStop=siteStop, nSim=6, seed=3)
      slow <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.01,
                                  analysisType="correlation",
                                  siteStop=siteStop, nSim=6, seed=3,
                                  method="sequential")

      expect_equal(fast$method, "vectorised")
      expect_equal(fast$logMetaE, slow$logMetaE)
      expect_equal(fast$logMetaERelevance, slow$logMetaERelevance)
      expect_equal(fast$logEValues, slow$logEValues)
      expect_equal(fast$nSamples, slow$nSamples)
      expect_equal(fast$stopDecision, slow$stopDecision)
      expect_equal(fast$totalStoppingTimes, slow$totalStoppingTimes)
    }
  }
})

test_that("strataCol: unweighted average of two stratum means", {
  set.seed(11)
  nTotal <- 240
  dat <- data.frame(
    site=sample(c("a", "b", "c"), nTotal, replace=TRUE),
    version=sample(c("Award", "Deny"), nTotal, replace=TRUE, prob=c(0.6, 0.4)))
  dat$outcome <- rbinom(nTotal, 1, ifelse(dat$version=="Award", 0.65, 0.5))-0.5

  designObj <- designSaviZ(meanDiffMin=0.2, beta=0.2, testType="oneSample",
                           sigma=0.5, alternative="greater",
                           relevanceTest=TRUE, alphaRelevance=0.05, seed=1,
                           pb=FALSE)

  res <- saviIpdMa(dat, designObj, alphaMeta=1e-12, analysisType="z",
                   strataCol="version")

  # The formula of the statistic, per site on all its data
  for (s in c("a", "b", "c")) {
    someDat <- dat[dat$site==s, ]
    nStrata <- table(someDat$version)
    nSite <- 4*prod(nStrata)/sum(nStrata)
    average <- mean(tapply(someDat$outcome, someDat$version, mean))
    zStat <- sqrt(nSite)*average/0.5

    reference <- saviZTestStat(z=zStat, n1=nSite,
                               parameter=designObj$parameter,
                               alternative="greater", sigma=0.5,
                               eType=designObj$eType)$eValue
    referenceRelevance <- saviRelevanceZStat(
      z=zStat, n1=nSite, parameter=designObj$relevanceTestSim$parameter,
      alternative="greater", sigma=0.5)$eValue

    expect_equal(res$logEValues[[s]], log(reference), tolerance=1e-10)
    expect_equal(res$logERelevance[[s]], log(referenceRelevance),
                 tolerance=1e-10)
  }

  # Differs from the analysis without strata, as the strata are unbalanced
  resPooled <- saviIpdMa(dat, designObj, alphaMeta=1e-12, analysisType="z")
  expect_false(isTRUE(all.equal(res$logEValues, resPooled$logEValues)))

  # e-values are 1 until both strata have nStratumMin participants
  firstRows <- res$paths[res$paths$site=="a", ][1:3, ]
  expect_equal(firstRows$logE, c(0, 0, 0))

  # The formula interface
  resFormula <- saviIpdMa(outcome ~ 1 | site, data=dat, designObj=designObj,
                          alphaMeta=1e-12, strataCol="version")
  expect_equal(resFormula$logEValues, res$logEValues)

  # Vectorised equals sequential
  for (someSiteStop in c(FALSE, TRUE)) {
    simVec <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.05^2,
                                  analysisType="z", strataCol="version",
                                  siteStop=someSiteStop, nSim=6, seed=3,
                                  pb=FALSE)
    simSeq <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.05^2,
                                  analysisType="z", strataCol="version",
                                  siteStop=someSiteStop, nSim=6, seed=3,
                                  method="sequential", pb=FALSE)

    expect_equal(simVec$method, "vectorised")
    expect_equal(simVec$logMetaE, simSeq$logMetaE, tolerance=1e-9)
    expect_equal(simVec$logMetaERelevance, simSeq$logMetaERelevance,
                 tolerance=1e-9)
    expect_equal(simVec$nUsed, simSeq$nUsed)
    expect_equal(simVec$stopDecision, simSeq$stopDecision)
    expect_equal(simVec$nSamples, simSeq$nSamples)
  }

  # Only for the one-sample z-test with two strata
  designT <- designSaviT(deltaMin=0.5, testType="oneSample", pb=FALSE)
  expect_error(saviIpdMa(dat, designT, strataCol="version"),
               "strataCol is only available")
  dat$three <- rep(c("x", "y", "z"), length.out=nTotal)
  expect_error(saviIpdMa(dat, designObj, analysisType="z", strataCol="three"),
               "exactly 2 levels")
})

test_that("metaStop=FALSE: the sites stop by themselves, the meta-analysis does not", {
  set.seed(5)
  dat <- generateIpdData(c(60, 80, 70), 0.6, nSites=3)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05, seed=1,
                           pb=FALSE)

  # With a meta threshold that is reached early, and without stopping
  resStop <- saviIpdMa(dat, designObj, alphaMeta=0.5, siteStop=TRUE)
  resFree <- saviIpdMa(dat, designObj, alphaMeta=0.5, siteStop=TRUE,
                       metaStop=FALSE)

  expect_true(resStop$nUsed < nrow(dat))
  expect_equal(resFree$nUsed, nrow(dat))
  expect_equal(resFree$metaStopDecision, 0L)
  expect_equal(resFree$logMetaE, sum(resFree$logEValues))

  # Each site equals the analysis of that site alone
  for (s in names(resFree$logEValues)) {
    alone <- saviIpdMa(dat[dat$site==s, ], designObj, alphaMeta=1e-200,
                       siteStop=TRUE)
    expect_equal(resFree$logEValues[[s]], alone$logEValues[[s]])
    expect_equal(resFree$nSamples[[s]], alone$nSamples[[s]])
  }

  # Vectorised equals sequential
  simVec <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.5, siteStop=TRUE,
                                metaStop=FALSE, nSim=6, seed=2)
  simSeq <- simulateIpdMaOrders(dat, designObj, alphaMeta=0.5, siteStop=TRUE,
                                metaStop=FALSE, nSim=6, seed=2,
                                method="sequential")

  expect_equal(simVec$method, "vectorised")
  expect_true(all(simVec$metaStopDecision==0L))
  expect_equal(simVec$logMetaE, simSeq$logMetaE, tolerance=1e-9)
  expect_equal(simVec$logMetaE, rowSums(simVec$logEValues), tolerance=1e-9)
  expect_equal(simVec$nSamples, simSeq$nSamples)
  expect_equal(simVec$stopDecision, simSeq$stopDecision)

  expect_error(saviIpdMa(dat, designObj, metaStop=NA), "metaStop")
})
