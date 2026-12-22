test_that("state: sums, recentring and summaries", {
  set.seed(1)
  x <- rnorm(30, mean=1000, sd=2)
  y <- rnorm(20, mean=998, sd=2)

  state <- constructSaviState("Z-Test", "twoSample")
  state <- addSaviStateData(state, list(x[1:10], y[1:5]))
  state <- addSaviStateData(state, list(x[11:30], NULL))
  state <- addSaviStateData(state, list(NULL, y[6:20]))

  expect_equal(unname(state$centre), x[1])
  expect_equal(state$nBatches, 3L)

  someSummary <- computeSaviStateSummary(state)
  expect_equal(someSummary$n, c(30, 20))
  expect_equal(someSummary$mean, c(mean(x), mean(y)))
  expect_equal(someSummary$ss, c(var(x)*29, var(y)*19))

  recentred <- recentreSaviState(state)
  expect_equal(unname(recentred$centre), mean(c(x, y)))
  expect_equal(computeSaviStateSummary(recentred)[c("n", "mean", "ss")],
               someSummary[c("n", "mean", "ss")])

  expect_error(addSaviStateData(state, list(c(1, NA))), "Missing values")
})

test_that("update: batches equal all data at once (z-test)", {
  set.seed(2)
  x <- rnorm(90, mean=0.3)
  y <- rnorm(70)

  someSplits <- list(
    "oneSample"=list(c(1, 30), c(31, 31), c(32, 90)),
    "twoSample"=list(c(1, 25), c(26, 60), c(61, 70)))

  for (testType in c("oneSample", "paired", "twoSample")) {
    for (eType in c("mom", "eGauss", "grow")) {
      for (alternative in c("twoSided", "greater")) {
        designObj <- designSaviZ(meanDiffMin=0.4, testType=testType,
                                 eType=eType, alternative=alternative,
                                 relevanceTest=TRUE, alphaRelevance=0.05)

        if (testType=="twoSample") {
          full <- saviZTest(x, y, designObj=designObj, sequential=FALSE)
          res <- saviZTest(x[1:25], y[1:25], designObj=designObj,
                           sequential=FALSE)
          res <- update(res, x=x[26:60], y=y[26:60])
          res <- update(res, x=x[61:90])
          res <- update(res, y=y[61:70])
        } else {
          isPaired <- testType=="paired"
          nMax <- if (isPaired) 70 else 90
          second <- if (isPaired) y

          full <- saviZTest(x[1:nMax], second[1:nMax], paired=isPaired,
                            designObj=designObj, sequential=FALSE)
          res <- saviZTest(x[1:30], second[1:30], paired=isPaired,
                           designObj=designObj, sequential=FALSE)
          res <- update(res, x=x[31], y=second[31])
          res <- update(res, x=x[32:nMax], y=second[32:nMax])
        }

        expect_equal(res$eValue, full$eValue, tolerance=1e-10)
        expect_equal(res$eRelevance, full$eRelevance, tolerance=1e-10)
        expect_equal(res$statistic, full$statistic, tolerance=1e-10)
        expect_equal(res$confSeq, full$confSeq, tolerance=1e-8)
        expect_equal(res$n, full$n)
        expect_equal(res$estimate, full$estimate, tolerance=1e-10)
      }
    }
  }
})

test_that("update: sequential batches reproduce the paths (z-test)", {
  set.seed(3)
  x <- rnorm(40, mean=0.5)
  y <- rnorm(30)

  # One sample
  designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  full <- saviZTest(x, designObj=designObj, sequential=TRUE)
  res <- saviZTest(x[1:12], designObj=designObj, sequential=TRUE)
  res <- update(res, x=x[13:25], sequential=TRUE)
  res <- update(res, x=x[26:40], sequential=TRUE)

  expect_equal(saviPaths(res), saviPaths(full), tolerance=1e-8)
  expect_equal(res$fpt, full$fpt)
  expect_equal(res$eValue, full$eValue, tolerance=1e-10)

  # Two samples, in a given order of arrival
  designObj <- designSaviZ(meanDiffMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  groupOrder <- sample(rep(1:2, times=c(40, 30)))
  full <- saviZTest(x, y, designObj=designObj, sequential=TRUE,
                    groupOrder=groupOrder)

  firstPart <- groupOrder[1:28]
  secondPart <- groupOrder[29:70]
  n1First <- sum(firstPart==1)
  n2First <- sum(firstPart==2)

  res <- saviZTest(x[seq_len(n1First)], y[seq_len(n2First)],
                   designObj=designObj, sequential=TRUE, groupOrder=firstPart)
  res <- update(res, x=x[-seq_len(n1First)], y=y[-seq_len(n2First)],
                sequential=TRUE, groupOrder=secondPart)

  expect_equal(saviPaths(res), saviPaths(full), tolerance=1e-8)
  expect_equal(res$groupOrder, full$groupOrder)

  # One analysis per batch by default
  res <- saviZTest(x[1:10], y[1:10], designObj=designObj, sequential=FALSE)
  expect_null(saviPaths(res))
  res <- update(res, x=x[11:20], y=y[11:20])
  res <- update(res, x=x[21:40], y=y[21:30])
  expect_equal(saviPaths(res)$index, c(20, 40, 70))
  expect_equal(saviPaths(res)$logE[3], log(unname(res$eValue)))

  # The plot of an updated object
  pdf(NULL)
  expect_no_error(plot(res))
  dev.off()
})

test_that("update: crossing record, small objects and objects without state", {
  set.seed(4)
  x <- c(rnorm(40, mean=1.2), rnorm(300, mean=-0.4))

  designObj <- designSaviZ(meanDiffMin=0.5, testType="oneSample",
                           alternative="greater",
                           relevanceTest=TRUE, alphaRelevance=0.05)

  res <- saviZTest(x[1:20], designObj=designObj, sequential=FALSE)

  for (i in 1:16)
    res <- update(res, x=x[20*i+1:20], wantPaths=FALSE)

  full <- saviZTest(x, designObj=designObj, sequential=FALSE)

  # The e-value is the current one, the record remembers the crossing
  expect_equal(res$eValue, full$eValue, tolerance=1e-10)
  expect_true(res$eValue < 1/0.05)
  expect_true(res$state$crossing$maxLogE >= log(20))
  expect_true(res$state$crossing$nFirstE <= 40)
  expect_null(saviPaths(res))
  expect_null(res$eValueVec)

  # An object without state: reconstructed from its sample size and mean
  old <- saviZTest(x[1:50], designObj=designObj, sequential=FALSE)
  old$state <- NULL
  expect_equal(update(old, x=x[51:340])$eValue, full$eValue, tolerance=1e-10)

  # An empty batch changes nothing
  expect_equal(update(res)$eValue, res$eValue)

  # Not yet for the other tests
  other <- res
  other$testName <- "Two Proportions"
  expect_error(update(other, x=x[21:30]), "not yet for the test")
})

test_that("saviZTest without data is the start of an analysis", {
  set.seed(5)
  x <- rnorm(30, mean=0.4)
  y <- rnorm(25)

  for (testType in c("oneSample", "paired", "twoSample")) {
    designObj <- designSaviZ(meanDiffMin=0.5, testType=testType,
                             relevanceTest=TRUE, alphaRelevance=0.05)

    res <- saviZTest(designObj=designObj)

    expect_equal(res$eValue, 1)
    expect_equal(res$eRelevance, 1)
    expect_equal(res$confSeq, c(-Inf, Inf))
    expect_equal(sum(res$n), 0)
    expect_output(print(res))

    if (testType=="twoSample") {
      # No evidence as long as one group is empty
      res <- update(res, x=x[1:4])
      expect_equal(res$eValue, 1)
      res <- update(res, y=y)
      res <- update(res, x=x[5:30])
      full <- saviZTest(x, y, designObj=designObj, sequential=FALSE)
    } else if (testType=="paired") {
      res <- update(res, x=x[1:25], y=y)
      full <- saviZTest(x[1:25], y, paired=TRUE, designObj=designObj,
                        sequential=FALSE)
    } else {
      res <- update(res, x=x[1])
      res <- update(res, x=x[2:30])
      full <- saviZTest(x, designObj=designObj, sequential=FALSE)
    }

    expect_equal(res$eValue, full$eValue, tolerance=1e-10)
    expect_equal(res$eRelevance, full$eRelevance, tolerance=1e-10)
    expect_equal(res$confSeq, full$confSeq, tolerance=1e-8)
  }

  expect_error(saviZTest(), "designObj is needed")
})

test_that("update: batches equal all data at once (t-test)", {
  set.seed(8)
  x <- rnorm(50, mean=0.5, sd=1.4)
  y <- rnorm(40, sd=0.7)

  for (testType in c("oneSample", "paired", "twoSample")) {
    for (varEqual in c(TRUE, FALSE)) {
      if (testType != "twoSample" && !varEqual)
        next()

      designObj <- designSaviT(deltaMin=0.5, testType=testType,
                               relevanceTest=TRUE, alphaRelevance=0.05,
                               varEqual=varEqual)

      if (testType=="twoSample") {
        full <- saviTTest(x, y, designObj=designObj, varEqual=varEqual,
                          sequential=FALSE)

        # Start without data: no evidence as long as a group is empty
        res <- saviTTest(designObj=designObj, varEqual=varEqual)
        expect_equal(res$eValue, 1)
        res <- update(res, x=x[1:6])
        expect_equal(res$eValue, 1)
        res <- update(res, x=x[7:30], y=y[1:25])
        res <- update(res, y=y[26:40])
        res <- update(res, x=x[31:50])
      } else {
        isPaired <- testType=="paired"
        nMax <- if (isPaired) 40 else 50
        second <- if (isPaired) y

        full <- saviTTest(x[1:nMax], second[1:nMax], paired=isPaired,
                          designObj=designObj, sequential=FALSE)
        res <- saviTTest(designObj=designObj)
        res <- update(res, x=x[1], y=second[1])
        res <- update(res, x=x[2:19], y=second[2:19])
        res <- update(res, x=x[20:nMax], y=second[20:nMax])
      }

      expect_equal(res$eValue, full$eValue, tolerance=1e-9)
      expect_equal(res$eRelevance, full$eRelevance, tolerance=1e-9)
      expect_equal(res$statistic, full$statistic, tolerance=1e-10)
      expect_equal(res$confSeq, full$confSeq, tolerance=1e-7)
      expect_equal(res$stderr, full$stderr, tolerance=1e-10)
      expect_equal(res$n, full$n)
    }
  }

  # Sequential batches reproduce the path of one call
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  groupOrder <- sample(rep(1:2, times=c(50, 40)))
  full <- saviTTest(x, y, designObj=designObj, sequential=TRUE,
                    groupOrder=groupOrder)

  firstPart <- groupOrder[1:33]
  n1First <- sum(firstPart==1)
  n2First <- sum(firstPart==2)

  res <- saviTTest(x[seq_len(n1First)], y[seq_len(n2First)],
                   designObj=designObj, sequential=TRUE, groupOrder=firstPart)
  res <- update(res, x=x[-seq_len(n1First)], y=y[-seq_len(n2First)],
                sequential=TRUE, groupOrder=groupOrder[34:90])

  expect_equal(saviPaths(res), saviPaths(full), tolerance=1e-7)

  # The settings of the first call hold for the updates
  designObj <- designSaviT(0.5, testType="oneSample")
  res <- saviTTest(x[1:10], designObj=designObj, nuMin=12)
  res <- update(res, x=x[11:13])
  expect_equal(res$eValue, saviTTest(x[1:13], designObj=designObj,
                                     nuMin=12)$eValue, tolerance=1e-10)
  expect_false(isTRUE(all.equal(res$eValue,
                                saviTTest(x[1:13], designObj=designObj)$eValue)))
  res <- update(res, x=x[14:20])
  expect_equal(res$eValue, saviTTest(x[1:20], designObj=designObj,
                                     nuMin=12)$eValue, tolerance=1e-10)
})

test_that("update: anova and ancova in batches equal all data at once", {
  set.seed(9)
  nTotal <- 90
  dat <- data.frame(
    g=factor(sample(c("a", "b", "c"), nTotal, replace=TRUE)),
    age=rnorm(nTotal, mean=50, sd=8),
    sex=factor(sample(c("f", "m"), nTotal, replace=TRUE)))
  dat$y <- 100+c(a=0, b=0.6, c=1.1)[as.character(dat$g)]+0.05*dat$age+
    0.4*(dat$sex=="m")+rnorm(nTotal)

  # Anova
  designObj <- designSaviAnova(deltaMin=0.5, K=3)
  full <- saviAnovaOne(y ~ g, data=dat, designObj=designObj, sequential=TRUE)

  res <- saviAnovaOne(y ~ g, data=dat[0, ], designObj=designObj)
  expect_equal(res$eValue, 1)
  expect_equal(sum(res$n), 0)

  res <- update(res, data=dat[1:20, ], sequential=TRUE)
  res <- update(res, data=dat[21:55, ], sequential=TRUE)
  res <- update(res, dat[56:90, ], sequential=TRUE)

  expect_equal(res$logEValue, full$logEValue, tolerance=1e-8)
  expect_equal(res$estimate, full$estimate, tolerance=1e-10)
  expect_equal(res$n, full$n)
  expect_equal(saviPaths(res)$logE, saviPaths(full)$logE, tolerance=1e-7)
  expect_equal(res$fpt, full$fpt)

  # One analysis per batch
  res <- saviAnovaOne(y ~ g, data=dat[1:30, ], designObj=designObj,
                       sequential=FALSE)
  expect_null(saviPaths(res))
  res <- update(res, data=dat[31:60, ])
  res <- update(res, data=dat[61:90, ])
  expect_equal(saviPaths(res)$index, c(30, 60, 90))
  expect_equal(res$logEValue, full$logEValue, tolerance=1e-8)

  pdf(NULL)
  expect_no_error(plot(res))
  dev.off()

  # Ancova, with a numeric covariate and a factor
  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=2)
  full <- saviAncovaOne(y ~ g + age + sex, data=dat, designObj=designObj,
                         sequential=TRUE)

  res <- saviAncovaOne(y ~ g + age + sex, data=dat[1:25, ],
                        designObj=designObj, sequential=TRUE)
  res <- update(res, data=dat[26:26, ], sequential=TRUE)
  res <- update(res, data=dat[27:90, ], sequential=TRUE)

  expect_equal(res$logEValue, full$logEValue, tolerance=1e-7)
  expect_equal(res$estimate, full$estimate, tolerance=1e-7)
  expect_equal(saviPaths(res)$logE, saviPaths(full)$logE, tolerance=1e-6)

  # Start without data, with a numeric covariate
  designOne <- designSaviAncova(deltaMin=0.5, K=3, p=1)
  empty <- saviAncovaOne(y ~ g + age, data=dat[0, ], designObj=designOne)
  expect_equal(empty$eValue, 1)
  empty <- update(update(empty, data=dat[1:50, ]), data=dat[51:90, ])
  expect_equal(empty$logEValue,
               saviAncovaOne(y ~ g + age, data=dat, designObj=designOne,
                              sequential=FALSE)$logEValue, tolerance=1e-7)

  small <- saviAncovaOne(y ~ g + age + sex, data=dat[1:25, ],
                          designObj=designObj, sequential=FALSE)
  small <- update(small, data=dat[26:90, ], wantPaths=FALSE)
  expect_equal(small$logEValue, full$logEValue, tolerance=1e-7)
  expect_null(saviPaths(small))
  expect_equal(dim(small$state$crossMat), c(4L, 4L, 3L))

  # A group that the analysis does not have
  other <- dat[1:3, ]
  other$g <- factor(c("a", "d", "b"))
  expect_error(update(res, data=other))
  expect_error(update(res), "data frame")
})

test_that("computeCorrelationAnalysis equals the correlation analysis of saviIpdMa", {
  set.seed(10)
  dat <- generateIpdData(60, 0.4, nSites=1, analysisType="correlation",
                         testType="twoSample")
  designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)

  reference <- saviIpdMa(dat, designObj, alphaMeta=1e-200,
                         analysisType="correlation", wantPaths=FALSE)

  groupLevels <- sort(unique(as.character(dat$group)))
  first <- dat$group==groupLevels[1]

  state <- constructSaviState("Correlation", "twoSample", variables=c("x", "y"))
  state <- addSaviStateData(state, list(
    as.matrix(dat[first, c("outcome", "outcome2")])[1:10, ],
    as.matrix(dat[!first, c("outcome", "outcome2")])[1:12, ]))
  state <- addSaviStateData(state, list(
    as.matrix(dat[first, c("outcome", "outcome2")])[-(1:10), ],
    as.matrix(dat[!first, c("outcome", "outcome2")])[-(1:12), ]))
  state <- recentreSaviState(state)

  res <- computeCorrelationAnalysis(state, designObj)

  expect_equal(log(res$eValue), unname(reference$logEValues[1]), tolerance=1e-8)
  expect_equal(log(res$eRelevance), unname(reference$logERelevance[1]),
               tolerance=1e-8)
  expect_equal(res$r[1], cor(dat$outcome[first], dat$outcome2[first]),
               tolerance=1e-10)
})

test_that("saviCorTest: z-approximation, batches and paths", {
  set.seed(11)
  x <- rnorm(70)
  y <- 0.5*x+rnorm(70)
  x2 <- rnorm(50)
  y2 <- 0.1*x2+rnorm(50)

  designObj <- designSaviCor(rhoMin=0.3, relevanceTest=TRUE, alphaRelevance=0.05)
  expect_false(designObj$exact)
  expect_error(designSaviCor(0.3, exact=TRUE), "not yet available")

  full <- saviCorTest(x, y, designObj=designObj, sequential=TRUE)
  expect_output(print(full))
  expect_equal(unname(full$estimate), cor(x, y), tolerance=1e-10)

  # The z-test on Fisher's transform
  zStat <- sqrt(70-3)*atanh(cor(x, y))
  expect_equal(unname(full$statistic), zStat, tolerance=1e-10)
  reference <- saviZTestStat(z=zStat, n1=67, parameter=designObj$parameter,
                             alternative=designObj$alternative, sigma=1,
                             eType=designObj$eType)$eValue
  expect_equal(unname(full$eValue), unname(reference), tolerance=1e-10)
  expect_true(full$confSeq[1] < cor(x, y) && cor(x, y) < full$confSeq[2])
  expect_true(all(abs(full$confSeq) <= 1))

  # In batches, also with the analyses after each pair
  res <- saviCorTest(designObj=designObj)
  expect_equal(res$eValue, 1)
  res <- update(res, x=x[1:3], y=y[1:3], sequential=TRUE)
  expect_equal(res$eValue, 1)
  res <- update(res, x=x[4:30], y=y[4:30], sequential=TRUE)
  res <- update(res, x=x[31:70], y=y[31:70], sequential=TRUE)

  expect_equal(res$eValue, full$eValue, tolerance=1e-9)
  expect_equal(res$eRelevance, full$eRelevance, tolerance=1e-9)
  expect_equal(saviPaths(res)$logE, saviPaths(full)$logE, tolerance=1e-8)

  pdf(NULL)
  expect_no_error(plot(res))
  dev.off()

  # Two groups: equals the analysis of saviIpdMa for one site
  designTwo <- designSaviCor(rhoMin=0.3, testType="twoSample")
  resTwo <- saviCorTest(designObj=designTwo)
  resTwo <- update(resTwo, x=x[1:40], y=y[1:40], x2=x2, y2=y2)
  resTwo <- update(resTwo, x=x[41:70], y=y[41:70])

  dat <- data.frame(site="a", outcome=c(x, x2), outcome2=c(y, y2),
                    group=rep(c("g1", "g2"), times=c(70, 50)))
  reference <- saviIpdMa(dat, designTwo, alphaMeta=1e-200,
                         analysisType="correlation", wantPaths=FALSE)
  expect_equal(log(resTwo$eValue), unname(reference$logEValues[1]),
               tolerance=1e-8)
  expect_error(update(resTwo, x=1:3, y=3:1, sequential=TRUE), "one sample")
})

test_that("update: saviIpdMa and saviMa in batches equal all data at once", {
  set.seed(12)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  dat <- generateIpdData(c(40, 55, 35), 0.4, nSites=3)
  dat <- dat[sample(nrow(dat)), ]
  nTotal <- nrow(dat)

  compareIpdMa <- function(res, full) {
    expect_equal(res$logMetaE, full$logMetaE, tolerance=1e-9)
    expect_equal(res$logMetaERelevance, full$logMetaERelevance, tolerance=1e-9)
    expect_equal(res$logEValues[names(full$logEValues)], full$logEValues,
                 tolerance=1e-9)
    expect_equal(res$nSamples[names(full$nSamples)], full$nSamples)
    expect_equal(res$stopDecision[names(full$stopDecision)], full$stopDecision)
    expect_equal(res$metaStopDecision, full$metaStopDecision)
    expect_equal(res$nUsed, full$nUsed)
    expect_equal(res$paths$index, full$paths$index)
    expect_equal(res$paths$logMetaE, full$paths$logMetaE, tolerance=1e-9)
  }

  for (siteStop in c(FALSE, TRUE)) {
    for (alphaMeta in c(1e-30, 0.05^2)) {
      full <- saviIpdMa(dat, designObj, alphaMeta=alphaMeta, siteStop=siteStop)

      res <- saviIpdMa(dat[1:7, ], designObj, alphaMeta=alphaMeta,
                       siteStop=siteStop)
      res <- update(res, data=dat[8:90, ])
      res <- update(res, data=dat[91:nTotal, ])
      compareIpdMa(res, full)
    }
  }

  # With the formula, and with a batch of one group and one site
  full <- saviIpdMa(outcome ~ group | site, data=dat, designObj=designObj,
                    alphaMeta=1e-30)
  res <- saviIpdMa(outcome ~ group | site, data=dat[1:50, ],
                   designObj=designObj, alphaMeta=1e-30)
  res <- update(res, data=dat[51, ])
  res <- update(res, data=dat[52:nTotal, ])
  compareIpdMa(res, full)
  expect_output(print(res))

  pdf(NULL)
  expect_no_error(plot(res))
  dev.off()

  # Ancova per site
  datA <- generateIpdData(c(40, 50), analysisType="ancova", nSites=2,
                          groupEffects=c(0, 0.5, 0.8))
  datA <- datA[sample(nrow(datA)), ]
  designA <- designSaviAnova(deltaMin=0.5, K=3)
  fullA <- saviIpdMa(datA, designA, alphaMeta=1e-30)
  resA <- update(saviIpdMa(datA[1:60, ], designA, alphaMeta=1e-30),
                 data=datA[61:nrow(datA), ])
  expect_equal(resA$logMetaE, fullA$logMetaE, tolerance=1e-8)

  # saviMa: new studies
  studies <- data.frame(yi=c(0.35, 0.12, 0.48, 0.41, 0.22),
                        vi=c(0.02, 0.03, 0.015, 0.01, 0.025))
  designZ <- designSaviZ(meanDiffMin=0.3, testType="oneSample",
                         relevanceTest=TRUE, alphaRelevance=0.05)
  fullMa <- saviMa(yi=yi, vi=vi, data=studies, designObj=designZ)
  resMa <- saviMa(yi=yi, vi=vi, data=studies[1:2, ], designObj=designZ)
  resMa <- update(resMa, data=studies[3:4, ])
  resMa <- update(resMa, yi=0.22, vi=0.025)

  expect_equal(resMa$logMetaE, fullMa$logMetaE, tolerance=1e-10)
  expect_equal(resMa$logMetaERelevance, fullMa$logMetaERelevance,
               tolerance=1e-10)
  expect_equal(resMa$studies$logMetaE, fullMa$studies$logMetaE,
               tolerance=1e-10)
  expect_equal(nrow(resMa$studies), 5)
  expect_error(update(resMa, yi=0.2), "miss the column")
})

test_that("update: logrank test continues with the data as they are now", {
  dat <- generateSurvData(nP=60, nT=60, lambdaP=0.03, lambdaT=0.015, seed=3)

  snapshot <- function(cutTime) {
    # Note: status 2 is an event, 1 is censored
    transform(dat, status=ifelse(time <= cutTime, status, 1),
              time=pmin(time, cutTime))
  }

  for (exact in c(FALSE, TRUE)) {
    designObj <- designSaviLogrank(hrMin=0.5, exact=exact, beta=0.2)
    full <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
                            designObj=designObj)

    cutTimes <- as.numeric(stats::quantile(dat$time[dat$status==2],
                                           c(0.2, 0.5, 0.8)))

    res <- saviLogrankTest(survival::Surv(time, status) ~ group,
                           data=snapshot(cutTimes[1]), designObj=designObj)
    res <- update(res, data=snapshot(cutTimes[2]))
    res <- update(res, data=snapshot(cutTimes[3]))
    res <- update(res, data=dat)

    expect_equal(res$eValue, full$eValue, tolerance=1e-10)
    expect_equal(res$n, full$n)
    expect_equal(res$eValueVec, full$eValueVec, tolerance=1e-10)
    expect_equal(res$statistic, full$statistic, tolerance=1e-10)
    expect_equal(res$confSeq, full$confSeq, tolerance=1e-8)
    expect_equal(saviPaths(res)$logE, saviPaths(full)$logE, tolerance=1e-10)

    # Nothing new: unchanged
    expect_equal(update(res, data=dat)$eValue, res$eValue)
  }

  # A changed past is noticed
  designObj <- designSaviLogrank(hrMin=0.5, exact=FALSE)
  res <- saviLogrankTest(survival::Surv(time, status) ~ group,
                         data=snapshot(20), designObj=designObj)
  changed <- dat
  changed$status[which(changed$status==2 & changed$time <= 20)[1]] <- 1
  expect_error(update(res, data=changed), "don't agree")
})

test_that("the old names of the anova and ancova still work, with a warning", {
  dat <- data.frame(y=c(1.2, 0.4, 2.1, 1.9, 3.2, 2.8, 1.1, 2.5, 3.9),
                    g=factor(rep(c("a", "b", "c"), times=3)))
  designObj <- designSaviAnova(deltaMin=0.5, K=3)

  expect_warning(old <- saviAnovaOneB(y ~ g, data=dat, designObj=designObj),
                 "deprecated")
  expect_equal(old$eValue, saviAnovaOne(y ~ g, data=dat, designObj=designObj)$eValue)
})

test_that("the correlation test is printed as a test of a correlation", {
  set.seed(13)
  x <- rnorm(30)
  y <- x+rnorm(30)
  designObj <- designSaviCor(rhoMin=0.3)

  expect_output(print(saviCorTest(x, y, designObj=designObj)),
                "true correlation is not equal to 0")
  expect_output(print(saviCorTest(x, y, designObj=designObj)),
                "minimal relevant correlation = 0.3")
  expect_output(print(designObj), "minimal correlation")
})

test_that("the sites of saviIpdMa as states, and back", {
  set.seed(14)
  dat <- generateIpdData(c(40, 50), 0.5, nSites=2)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  res <- saviIpdMa(dat, designObj, alphaMeta=1e-30)

  for (s in 1:2) {
    state <- getSaviIpdMaSiteState(res, s)
    siteData <- dat[dat$site==res$state$sites[s], ]
    groupLevels <- sort(unique(as.character(siteData$group)))
    x <- siteData$outcome[siteData$group==groupLevels[1]]
    y <- siteData$outcome[siteData$group==groupLevels[2]]

    someSummary <- computeSaviStateSummary(state)
    expect_equal(someSummary$n, c(length(x), length(y)))
    expect_equal(someSummary$mean, c(mean(x), mean(y)), tolerance=1e-10)
    expect_equal(someSummary$ss, c(var(x)*(length(x)-1), var(y)*(length(y)-1)),
                 tolerance=1e-10)

    # The e-value of the site from its state
    analysis <- computeTAnalysis(
      n1=someSummary$n[1], n2=someSummary$n[2],
      meanObs=someSummary$mean[1]-someSummary$mean[2], ss1=someSummary$ss[1],
      ss2=someSummary$ss[2], designObj=designObj, settings=list(nuMin=3))
    expect_equal(log(unname(analysis$eValue)), unname(res$logEValues[s]),
                 tolerance=1e-9)

    # And back
    back <- convertSaviStateToSiteStats(state)
    expect_equal(unname(back$siteStats), unname(res$state$statsMat[s, ]))
    expect_equal(back$centreX, res$state$centreX[s])
  }

  expect_error(getSaviIpdMaSiteState(res, "noSuchSite"), "one of the sites")
})

test_that("anova and ancova without a formula", {
  set.seed(15)
  dat <- data.frame(g=factor(sample(c("a", "b", "c"), 60, replace=TRUE)),
                    age=rnorm(60, 50, 8))
  dat$y <- 10+0.5*as.integer(dat$g)+0.05*dat$age+rnorm(60)
  names(dat)[2] <- "age in years"

  designObj <- designSaviAnova(deltaMin=0.5, K=3)
  expect_equal(
    saviAnovaOne(data=dat, outcome="y", group="g", designObj=designObj)$eValue,
    saviAnovaOne(y ~ g, data=dat, designObj=designObj)$eValue)

  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1)
  res <- saviAncovaOne(data=dat[1:30, ], outcome="y", group="g",
                       covariates="age in years", designObj=designObj)
  res <- update(res, data=dat[31:60, ])
  expect_equal(
    res$logEValue,
    saviAncovaOne(y ~ g + `age in years`, data=dat, designObj=designObj,
                  sequential=FALSE)$logEValue, tolerance=1e-8)
})

test_that("the progress bar only appears for long computations", {
  quick <- createSaviProgressBar(TRUE, title="Quick")
  expect_silent({quick$update(0.5); quick$close()})

  atOnce <- createSaviProgressBar(TRUE, title="", delay=0)
  expect_output({atOnce$update(0.5); atOnce$close()})
})

test_that("designs that find the minimal effect size can have a relevance test", {
  set.seed(16)
  x <- rnorm(40, mean=0.5)

  for (power in list(0.8, NULL)) {
    designObj <- designSaviT(nPlan=40, power=power, testType="oneSample",
                             relevanceTest=TRUE, alphaRelevance=0.05,
                             nSim=100, seed=1, pb=FALSE)

    expect_true(designObj$relevanceTest)
    expect_equal(designObj$relevanceTestSim$parameter, unname(designObj$esMin))
    expect_equal(designObj$relevanceTestSim$alpha, 0.05)
    expect_true(is.finite(saviTTest(x, designObj=designObj)$eRelevance))

    designZ <- designSaviZ(nPlan=40, power=power, testType="oneSample",
                           relevanceTest=TRUE, alphaRelevance=0.05,
                           nSim=100, seed=1, pb=FALSE)
    expect_equal(designZ$relevanceTestSim$parameter, unname(designZ$esMin))
    expect_true(is.finite(saviZTest(x, designObj=designZ)$eRelevance))
  }

  # A relevance size that is given is used
  designObj <- designSaviT(nPlan=40, power=0.8, testType="oneSample",
                           relevanceTest=TRUE, relevanceSize=0.3,
                           nSim=100, seed=1, pb=FALSE)
  expect_equal(designObj$relevanceTestSim$parameter, 0.3)

  expect_output(print(designObj), "Reject H_R: e-relevance <= alphaR")

  # The power that was given is part of the design
  expect_equal(designObj$power, 0.8)
  expect_output(print(designObj), "power = 0.8")
  expect_equal(designSaviZ(nPlan=40, power=0.9, testType="oneSample",
                           nSim=100, seed=1, pb=FALSE)$power, 0.9)
})
