test_that("designSaviT samples on the side of the alternative", {
  nSim <- 100

  for (testType in c("oneSample", "twoSample")) {
    for (eType in c("mom", "grow")) {
      designLess <- designSaviT(deltaMin=-0.5, power=0.8, alternative="less",
                                testType=testType, eType=eType,
                                nSim=nSim, pb=FALSE, seed=1)
      designGreater <- designSaviT(deltaMin=0.5, power=0.8, alternative="greater",
                                   testType=testType, eType=eType,
                                   nSim=nSim, pb=FALSE, seed=1)

      # The sampling stops: most simulated experiments reject the null
      notStoppedLess <- length(Matrix::which(designLess[["breakVector"]]!=0))
      notStoppedGreater <- length(Matrix::which(designGreater[["breakVector"]]!=0))

      expect_true(notStoppedLess < 0.3*nSim)
      expect_true(notStoppedGreater < 0.3*nSim)

      # The data are sampled with a negative effect
      meanDiffSim <- if (testType=="oneSample") {
        mean(designLess[["simData"]][["dataGroup1"]])
      } else {
        mean(designLess[["simData"]][["dataGroup1"]]) -
          mean(designLess[["simData"]][["dataGroup2"]])
      }

      expect_true(meanDiffSim < 0)

      # Same sampling horizon as the mirror image, and a planned sample
      # size below it
      expect_equal("object"=unname(designLess[["nPlanBatch"]]),
                   "expected"=unname(designGreater[["nPlanBatch"]]))
      expect_true(designLess[["nPlan"]][1] < designLess[["nPlanBatch"]][1])
      expect_true(designLess[["nMean"]][1] < designLess[["nPlan"]][1])
      expect_true(abs(designLess[["nPlan"]][1] - designGreater[["nPlan"]][1]) <
                    0.5*designGreater[["nPlan"]][1])
    }
  }

  # The power given nPlan
  designLess2 <- designSaviT(deltaMin=-0.5, nPlan=50, alternative="less",
                             nSim=nSim, pb=FALSE, seed=1)

  expect_true(designLess2[["power"]] > 0.5)
})

test_that("designSaviZ samples on the side of the alternative", {
  nSim <- 100

  for (testType in c("oneSample", "twoSample")) {
    for (eType in c("mom", "grow")) {
      designLess <- designSaviZ(meanDiffMin=-0.5, power=0.8, alternative="less",
                                testType=testType, eType=eType,
                                nSim=nSim, pb=FALSE, seed=1)
      designGreater <- designSaviZ(meanDiffMin=0.5, power=0.8, alternative="greater",
                                   testType=testType, eType=eType,
                                   nSim=nSim, pb=FALSE, seed=1)

      notStoppedLess <- length(Matrix::which(designLess[["breakVector"]]!=0))
      notStoppedGreater <- length(Matrix::which(designGreater[["breakVector"]]!=0))

      expect_true(notStoppedLess < 0.3*nSim)
      expect_true(notStoppedGreater < 0.3*nSim)

      meanDiffSim <- if (testType=="oneSample") {
        mean(designLess[["simData"]][["dataGroup1"]])
      } else {
        mean(designLess[["simData"]][["dataGroup1"]]) -
          mean(designLess[["simData"]][["dataGroup2"]])
      }

      expect_true(meanDiffSim < 0)

      expect_equal("object"=unname(designLess[["nPlanBatch"]]),
                   "expected"=unname(designGreater[["nPlanBatch"]]))
      expect_true(designLess[["nPlan"]][1] <= designLess[["nPlanBatch"]][1])
      expect_true(designLess[["nMean"]][1] < designLess[["nPlan"]][1])
    }
  }

  designLess2 <- designSaviZ(meanDiffMin=-0.5, nPlan=40, alternative="less",
                             nSim=nSim, pb=FALSE, seed=1)

  expect_true(designLess2[["power"]] > 0.5)
})

test_that("nPlanBatch is based on the minimal effect, the sampling on the true effect", {
  nSim <- 100

  for (alternative in c("less", "greater", "twoSided")) {
    signEffect <- if (alternative=="less") -1 else 1

    # T-test
    designMin <- designSaviT(deltaMin=signEffect*0.5, power=0.8,
                             alternative=alternative,
                             nSim=nSim, pb=FALSE, seed=1)
    designLarger <- designSaviT(deltaMin=signEffect*0.5, deltaTrue=signEffect*0.8,
                                power=0.8, alternative=alternative,
                                nSim=nSim, pb=FALSE, seed=1)
    designSmaller <- designSaviT(deltaMin=signEffect*0.5, deltaTrue=signEffect*0.2,
                                 power=0.8, alternative=alternative,
                                 nSim=nSim, pb=FALSE, seed=1)

    # Same sampling horizon and same test, whatever the true effect
    expect_equal("object"=designLarger[["nPlanBatch"]], "expected"=designMin[["nPlanBatch"]])
    expect_equal("object"=designSmaller[["nPlanBatch"]], "expected"=designMin[["nPlanBatch"]])
    expect_equal("object"=designLarger[["parameter"]], "expected"=designMin[["parameter"]])
    expect_equal("object"=designSmaller[["parameter"]], "expected"=designMin[["parameter"]])

    # A larger true effect needs fewer samples
    expect_true(designLarger[["nPlan"]] < designMin[["nPlan"]])

    # With a smaller true effect the sampling still stops, at nPlanBatch,
    # and a note says that the power is not reached
    expect_equal("object"=unname(designSmaller[["nPlan"]]),
                 "expected"=unname(designSmaller[["nPlanBatch"]]))
    expect_true(any(grepl("power is not reached", designSmaller[["note"]])))
    expect_false(any(grepl("power is not reached", designMin[["note"]])))

    # Z-test
    designMinZ <- designSaviZ(meanDiffMin=signEffect*0.5, power=0.8,
                              alternative=alternative,
                              nSim=nSim, pb=FALSE, seed=1)
    designLargerZ <- designSaviZ(meanDiffMin=signEffect*0.5,
                                 meanDiffTrue=signEffect*0.8,
                                 power=0.8, alternative=alternative,
                                 nSim=nSim, pb=FALSE, seed=1)
    designSmallerZ <- designSaviZ(meanDiffMin=signEffect*0.5,
                                  meanDiffTrue=signEffect*0.2,
                                  power=0.8, alternative=alternative,
                                  nSim=nSim, pb=FALSE, seed=1)

    expect_equal("object"=designLargerZ[["nPlanBatch"]], "expected"=designMinZ[["nPlanBatch"]])
    expect_equal("object"=designSmallerZ[["nPlanBatch"]], "expected"=designMinZ[["nPlanBatch"]])
    expect_equal("object"=designLargerZ[["parameter"]], "expected"=designMinZ[["parameter"]])

    expect_true(designLargerZ[["nPlan"]] < designMinZ[["nPlan"]])

    expect_equal("object"=unname(designSmallerZ[["nPlan"]]),
                 "expected"=unname(designSmallerZ[["nPlanBatch"]]))
    expect_true(any(grepl("power is not reached", designSmallerZ[["note"]])))
  }
})

test_that("The samplers leave the null and the other alternatives unchanged", {
  # Type I error under the null for alternative "less"
  nullT <- sampleStoppingTimesSaviT(deltaTrue=0, deltaMin=0.5, alternative="less",
                                    nMax=50, nSim=200, pb=FALSE, seed=1,
                                    wantSamplePaths=FALSE)
  nullZ <- sampleStoppingTimesSaviZ(meanDiffTrue=0, meanDiffMin=0.5, alternative="less",
                                    nMax=50, nSim=200, pb=FALSE, seed=1,
                                    wantSamplePaths=FALSE)

  expect_true(mean(nullT[["stoppingTimes"]] < 50) <= 0.05)
  expect_true(mean(nullZ[["stoppingTimes"]] < 50) <= 0.05)

  # A positive true effect is put on the side of the alternative
  lessT <- sampleStoppingTimesSaviT(deltaTrue=0.5, alternative="less",
                                    nMax=50, nSim=100, pb=FALSE, seed=1)
  greaterT <- sampleStoppingTimesSaviT(deltaTrue=0.5, alternative="greater",
                                       nMax=50, nSim=100, pb=FALSE, seed=1)

  expect_true(mean(lessT[["simData"]][["dataGroup1"]]) < 0)
  expect_true(mean(greaterT[["simData"]][["dataGroup1"]]) > 0)
  expect_true(mean(lessT[["stoppingTimes"]] < 50) > 0.5)
  expect_true(mean(greaterT[["stoppingTimes"]] < 50) > 0.5)
})

test_that("Tests for alternative less are the mirror image of those for greater", {
  set.seed(1)
  x <- rnorm(40, mean=-0.5)

  for (eType in c("grow", "mom", "eGauss")) {
    designLessT <- designSaviT(deltaMin=-0.5, alternative="less", eType=eType)
    designGreaterT <- designSaviT(deltaMin=0.5, alternative="greater", eType=eType)

    resultLess <- saviTTest(x, designObj=designLessT)
    resultGreater <- saviTTest(-x, designObj=designGreaterT)

    expect_equal("object"=unname(resultLess[["eValue"]]),
                 "expected"=unname(resultGreater[["eValue"]]))
    expect_equal("object"=resultLess[["confSeq"]],
                 "expected"=-rev(resultGreater[["confSeq"]]))
    expect_true(resultLess[["eValue"]] > 1)

    designLessZ <- designSaviZ(meanDiffMin=-0.5, alternative="less", eType=eType)
    designGreaterZ <- designSaviZ(meanDiffMin=0.5, alternative="greater", eType=eType)

    resultLess <- saviZTest(x, designObj=designLessZ)
    resultGreater <- saviZTest(-x, designObj=designGreaterZ)

    expect_equal("object"=unname(resultLess[["eValue"]]),
                 "expected"=unname(resultGreater[["eValue"]]))
    expect_equal("object"=resultLess[["confSeq"]],
                 "expected"=-rev(resultGreater[["confSeq"]]))
    expect_true(resultLess[["eValue"]] > 1)
  }

  # The grow t-test equals the ratio of t-densities, whatever the sign with
  # which the parameter is given
  handResult <- exp(stats::dt(-3, df=29, ncp=-sqrt(30)*0.5, log=TRUE) -
                      stats::dt(-3, df=29, log=TRUE))

  for (parameter in c(-0.5, 0.5)) {
    result <- saviTTestStat(t=-3, n1=30, parameter=parameter,
                            alternative="less", eType="grow")
    expect_equal("object"=result[["eValue"]], "expected"=handResult)
  }
})

test_that("The batch sample size of the t-test uses the t-test parameter", {
  # Note: The imom e-variable is not implemented for the t-test
  for (eType in c("mom", "eGauss", "eCauchy", "grow")) {
    designObj <- designSaviT(deltaMin=0.5, eType=eType)

    batchResult <- computeNPlanBatchSaviT(deltaTrue=0.5, eType=eType)

    expect_equal("object"=unname(batchResult[["parameter"]]),
                 "expected"=unname(designObj[["parameter"]]))

    # Same batch sample size as when the parameter of the design is given
    batchResult2 <- computeNPlanBatchSaviT(deltaTrue=0.5, eType=eType,
                                           parameter=designObj[["parameter"]])

    expect_equal("object"=batchResult[["nPlan"]], "expected"=batchResult2[["nPlan"]])
  }
})
