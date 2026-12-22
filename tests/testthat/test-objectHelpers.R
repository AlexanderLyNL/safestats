pathNames <- c("index", "time", "n1", "n2", "group", "logE", "logERelevance",
               "lower", "upper")

test_that("saviPaths gives one format for all sequential tests", {
  saviTTest <- function(...) suppressWarnings(safestats::saviTTest(...))
  saviZTest <- function(...) suppressWarnings(safestats::saviZTest(...))
  set.seed(1)
  x <- rnorm(20, mean=0.5)
  y <- rnorm(30)

  resT <- saviTTest(x, y, deltaMin=0.5, sequential=TRUE)
  resZ <- saviZTest(x, y, meanDiffMin=0.5, sequential=TRUE)
  resOne <- saviTTest(x, deltaMin=0.5, sequential=TRUE)

  for (res in list(resT, resZ, resOne)) {
    paths <- saviPaths(res)

    expect_equal(names(paths), pathNames)
    expect_equal(paths, res$paths)
    expect_equal(paths$logE, log(res$eValueVec))
    expect_equal(paths$lower, res$confSeqMatrix[, 1])
    expect_equal(paths$upper, res$confSeqMatrix[, 2])
  }

  # Order of arrival: the index is the total, and the groups add up
  paths <- saviPaths(resT)
  expect_equal(paths$index, paths$n1 + paths$n2)
  expect_equal(cumsum(paths$group==1), paths$n1)
  expect_equal(nrow(paths), 50)

  expect_true(all(saviPaths(resOne)$group==1))
  expect_true(all(is.na(saviPaths(resOne)$n2)))

  # Anova
  dat <- data.frame(y=rnorm(45, mean=rep(c(0, 0.5, 1), each=15)),
                    group=sample(factor(rep(1:3, each=15))))
  designObj <- designSaviAnova(deltaMin=0.5, K=3)
  resAnova <- saviAnovaOne(y ~ group, data=dat, designObj=designObj,
                            sequential=TRUE)
  paths <- saviPaths(resAnova)

  expect_equal(names(paths), pathNames)
  expect_equal(paths$logE, log(resAnova$eValueVec))
  expect_equal(paths$index, resAnova$n1Vec)

  # Logrank: indexed by the number of events, with the event times
  survData <- generateSurvData(nP=40, nT=40, lambdaP=0.02, lambdaT=0.01,
                               seed=2)
  logrankDesign <- designSaviLogrank(hrMin=0.5, power=0.8, alternative="less",
                                     nSim=10, seed=1, pb=FALSE)
  resLogrank <- saviLogrankTest(
    survival::Surv(time, status) ~ group, data=survData,
    designObj=logrankDesign, sequential=TRUE)
  paths <- saviPaths(resLogrank)

  expect_equal(names(paths), pathNames)
  expect_equal(paths$logE, log(resLogrank$eValueVec))
  expect_equal(paths$index, as.numeric(resLogrank$nEventsVec))
  expect_equal(paths$time, as.numeric(resLogrank$timeVec))
})

test_that("saviPaths works for objects of earlier versions and non-sequential tests", {
  saviTTest <- function(...) suppressWarnings(safestats::saviTTest(...))
  set.seed(2)
  x <- rnorm(15)
  y <- rnorm(20)
  res <- saviTTest(x, y, deltaMin=0.5, sequential=TRUE)

  # An object as made before the common format existed
  resOld <- res
  resOld$paths <- resOld$labels <- NULL

  expect_equal(saviPaths(resOld), res$paths)

  # An object as made before the order of arrival was followed
  resOlder <- resOld
  resOlder$nVec <- resOlder$groupOrder <- NULL
  pathsOlder <- saviPaths(resOlder)

  expect_equal(names(pathsOlder), pathNames)
  expect_equal(pathsOlder$index, as.numeric(res$n1Vec))
  expect_true(all(is.na(pathsOlder$group)))

  expect_null(saviPaths(saviTTest(x, y, deltaMin=0.5, sequential=FALSE)))
  expect_error(saviPaths(list()), class="saviInputError")
})

test_that("Labels are stored in the objects and derived for old objects", {
  saviTTest <- function(...) suppressWarnings(safestats::saviTTest(...))
  saviZTest <- function(...) suppressWarnings(safestats::saviZTest(...))
  set.seed(3)
  resTwo <- saviTTest(rnorm(10), rnorm(12), deltaMin=0.5)
  resOne <- saviZTest(rnorm(10), meanDiffMin=0.5)
  designObj <- designSaviT(deltaMin=0.7, power=0.8, testType="twoSample",
                           nSim=20, seed=1, pb=FALSE)

  expect_equal(resTwo$labels$sampleSize, "n1 + n2")
  expect_equal(resOne$labels$sampleSize, "n1")
  expect_equal(resTwo$labels$statistic, "t")
  expect_equal(resOne$labels$statistic, "z")
  expect_equal(designObj$labels$sampleSizeLong, "Total sample size (n1 + n2)")

  # Old objects have no labels: the same labels as before are derived
  resOld <- resTwo
  resOld$labels <- NULL
  expect_equal(getSaviLabels(resOld), resTwo$labels)

  resOld$nVec <- resOld$groupOrder <- NULL
  expect_equal(getSaviLabels(resOld)$sampleSize, "n1")

  expect_equal(computeSaviLabels("Logrank")$sampleSize, "Number of events")
  expect_equal(computeSaviLabels("Logrank")$estimate, "hazard ratio")
  expect_equal(computeSaviLabels("logrank")$estimate, "log(hazard ratio)")
  expect_equal(computeSaviLabels("Anova")$sampleSize, "n")
  expect_equal(computeSaviLabels("Two Proportions")$sampleSize,
               "Number of blocks")
  expect_equal(computeSaviLabels("Two Proportions", eType="eBeta")$estimate,
               "propDiff")
  expect_equal(computeSaviLabels(NULL)$sampleSize, "n")

  # A stored label is what the plot shows, so a front end can relabel
  resTwo$labels$sampleSize <- "Participants"
  expect_equal(getSaviLabels(resTwo)$sampleSize, "Participants")
  expect_equal(getSaviLabels(resTwo)$estimate, "mu")
})

test_that("Errors of the package have a class", {
  expect_error(designSaviT(deltaMin=0.5, alpha=2), class="saviInputError")
  expect_error(designSaviT(deltaMin=0.5, alpha=2), class="saviError")
  expect_error(designSaviT(deltaMin=0.5, alpha=2), "alpha < 1 is not TRUE")
  expect_error(designSaviZ(meanDiffMin=0.5, sigma=-1), class="saviInputError")
  expect_error(safestats:::checkDesignSaviZOrTInput("t", relevanceTest=TRUE),
               "without relevanceSize or", class="saviInputError")
  expect_error(saviTTest(rnorm(5), paired=TRUE, deltaMin=0.5),
               class="saviInputError")

  # Still an ordinary error for code that does not know the classes
  res <- tryCatch(designSaviT(deltaMin=0.5, alpha=2),
                  error=function(e) "caught")
  expect_equal(res, "caught")

  someError <- tryCatch(saviStop("some ", "message",
                                 class="saviComputationError"),
                        error=function(e) e)
  expect_s3_class(someError, "saviComputationError")
  expect_s3_class(someError, "saviError")
  expect_false(inherits(someError, "saviInputError"))
  expect_equal(conditionMessage(someError), "some message")
})

test_that("checkSaviInput behaves as stopifnot, with a class", {
  alpha <- 0.05
  someNull <- NULL

  expect_true(checkSaviInput(alpha > 0, alpha < 1))
  expect_true(checkSaviInput(someNull > 0))
  expect_error(checkSaviInput(alpha > 0, alpha > 1), "alpha > 1 is not TRUE",
               class="saviInputError")
  expect_error(checkSaviInput("alpha is too small"=alpha > 1),
               "alpha is too small")
  expect_error(checkSaviInput(NA), class="saviInputError")

  # Later conditions are not evaluated once one fails
  expect_error(checkSaviInput(!is.null(someNull), stop("not reached")),
               "is.null")
})

test_that("The input of a design is checked without simulating", {
  expect_warning(
    checked <- checkDesignSaviZOrTInput("t", esMin=0.5, power=0.8,
                                        alternative="less", eType="mom"),
    "incongruent")
  designObj <- designSaviT(deltaMin=-0.5, power=0.8, alternative="less",
                           nSim=10, seed=1, pb=FALSE)

  expect_equal(checked$esMin, -0.5)
  expect_equal(checked$esTrue, -0.5)
  expect_equal(checked$beta, 0.2)
  expect_equal(unname(checked$parameter), unname(designObj$parameter))

  checkedZ <- checkDesignSaviZOrTInput("z", esMin=0.5, beta=0.1, sigma=2,
                                       relevanceTest=TRUE)
  designObjZ <- designSaviZ(meanDiffMin=0.5, beta=0.1, sigma=2, nSim=10,
                            seed=1, pb=FALSE, relevanceTest=TRUE)

  expect_equal(checkedZ$power, 0.9)
  expect_equal(unname(checkedZ$parameter), unname(designObjZ$parameter))
  expect_equal(checkedZ$alphaRelevance, designObjZ$relevanceTestSim$alpha)

  expect_error(checkDesignSaviZOrTInput("z", relevanceTest=TRUE),
               "meanDiffMin", class="saviInputError")
})

test_that("The z- and the t-test share one sampler", {
  viaT <- sampleStoppingTimesSaviT(deltaTrue=0.6, nMax=c(20, 30),
                                   testType="twoSample", ratio=1.5, nSim=15,
                                   seed=4, pb=FALSE)
  viaEngineT <- sampleStoppingTimesSaviZOrT(
    "t", esTrue=0.6, nMax=c(20, 30), testType="twoSample", ratio=1.5,
    nSim=15, seed=4, pb=FALSE)
  expect_equal(viaT, viaEngineT)

  viaZ <- sampleStoppingTimesSaviZ(meanDiffTrue=0.6, nMax=30, sigma=1.5,
                                   kappa=1.2, nSim=15, seed=4, pb=FALSE)
  viaEngineZ <- sampleStoppingTimesSaviZOrT(
    "z", esTrue=0.6, nMax=30, sigma=1.5, kappa=1.2, nSim=15, seed=4,
    pb=FALSE)
  expect_equal(viaZ, viaEngineZ)

  # The statistics from running sums equal the ones from scratch
  set.seed(5)
  x <- rnorm(12, mean=0.3)
  y <- rnorm(9)
  groupOrder <- computeGroupOrder(12, 9)
  n1Vector <- cumsum(groupOrder==1)
  n2Vector <- cumsum(groupOrder==2)
  isEmpty <- n1Vector==0 | n2Vector==0
  nEffVector <- ifelse(isEmpty, 1, n1Vector*n2Vector/(n1Vector+n2Vector))

  tPath <- computeZOrTStatPath("t", "twoSample", x1=x, x2=y,
                               n1Vector=n1Vector, n2Vector=n2Vector,
                               nEffVector=nEffVector,
                               emptyGroupVector=isEmpty)
  zPath <- computeZOrTStatPath("z", "twoSample", x1=x, x2=y,
                               n1Vector=n1Vector, n2Vector=n2Vector,
                               nEffVector=nEffVector,
                               emptyGroupVector=isEmpty, sigma=1.3)

  expect_equal(tPath[21],
               unname(t.test(x, y, var.equal=TRUE)$statistic))
  expect_equal(zPath[21], sqrt(12*9/21)*(mean(x)-mean(y))/1.3)
  expect_equal(tPath[15],
               unname(t.test(x[1:n1Vector[15]], y[1:n2Vector[15]],
                             var.equal=TRUE)$statistic))
  expect_true(all(tPath[isEmpty]==0))

  onePath <- computeZOrTStatPath("t", "oneSample", x1=x, n1Vector=1:12,
                                 nEffVector=1:12)
  expect_equal(onePath[12], unname(t.test(x)$statistic))
})

test_that("computeSaviDesignPlotSetup classifies the simulated experiments", {
  designObj <- designSaviT(deltaMin=0.6, power=0.8, testType="twoSample",
                           relevanceTest=TRUE, deltaTrue=0.3, nSim=40,
                           seed=7, pb=FALSE)
  plotSetup <- computeSaviDesignPlotSetup(designObj)

  expect_true(plotSetup$isTotalScale)
  expect_equal(plotSetup$nPlan, sum(designObj$nPlan))
  expect_equal(length(plotSetup$stoppingTimes), 40)
  expect_true(all(as.numeric(plotSetup$breakVector) %in% c(-1, 0, 1)))
  expect_equal(plotSetup$stoppingTimes, designObj$allocation$stoppingTimes)
  expect_null(computeSaviDesignPlotSetup(designSaviT(nPlan=10)))
})
