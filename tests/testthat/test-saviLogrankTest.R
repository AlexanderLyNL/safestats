test_that("Computation logrank z statistic left truncation works", {
  handResult <- c(-0.81649658093, -1.48820571771, -0.77208803219, -0.75021409365)

  # Example with left trunctation due to Judith ter Schure
  designObj <- designSaviLogrank(hrMin=1/2)

  enrollment <- 10     # 5 treatment, 5 placebo
  lambdaC <- 0.03943723
  hr1 <- 0.5           # hazard ratio between treatment en placebo group
  fup <- 40            # folow up of 40 days
  data <- generateSurvData(nP = 5, nT = 5, lambdaP = lambdaC, lambdaT = hr1*lambdaC,
                           endTime = fup, seed = 2006)

  # Add different time of randomisation
  dateRandStart <- as.Date("2020-05-04")
  dateRandEnd <- as.Date("2020-05-15")

  set.seed(2005)
  data$"dateRand" <- sample(seq.Date(from = dateRandStart, to = dateRandEnd, by = "day"),
                            size = enrollment, replace = TRUE)
  data$"dateEvent/LastFup" <- as.Date(data$dateRand + data$time)
  data$"dateLastFup" <- as.Date("2020-06-15")
  data$"participantID" <- 1:nrow(data)
  data$"participantID"[order(data$"dateRand")] <- 1:nrow(data)
  data <- data[order(data$"dateRand"), ]
  data$time <- data$"dateEvent/LastFup" - dateRandStart

  # Add additional complication with multiple events at the same time
  data$"dateEvent/LastFup"[data$participantID == 3] <-
    data$"dateEvent/LastFup"[data$participantID == 5]
  data$time[data$participantID == 3] <-
    data$"dateEvent/LastFup"[data$participantID == 3] - dateRandStart
  data$dateRand[data$participantID == 3] <-
    data$"dateEvent/LastFup"[data$participantID == 3] -
    data$time[data$participantID == 3]

  # Interim analyses events 1 to 4

  result <- numeric(length(handResult))

  for (i in seq_along(result)) {
    calDate <- sort(data$"dateEvent/LastFup")[i]

    dataSoFar <- data[data$dateRand < calDate, ]
    dataSoFar$dateLastFup <- calDate
    dataSoFar$time <- pmin(dataSoFar$time, calDate - dateRandStart)
    dataSoFar$status[dataSoFar$"dateEvent/LastFup" > calDate] <- 1
    survObj <- survival::Surv(time = dataSoFar$dateRand - dateRandStart,
                              time2 = dataSoFar$time,
                              event = dataSoFar$status,
                              type = "counting")

    interimResult <- saviLogrankTest(survObj ~ dataSoFar$group,
                                     designObj = designObj, exact=FALSE)

    result[i] <- interimResult$statistic
  }

  expect_equal("object"=result, "expected"=handResult)

  # Test that Gaussian confidence interval (based on summary statistics) are the same as the sequential one
  sumStatResult <- saviLogrankTestStat(z=interimResult$sumStats$z,
                                       nEvents=interimResult$sumStats$nEvents,
                                       designObj=designObj)

  expect_equal("object"=interimResult$confSeq, "expected"=sumStatResult$confSeq)
})

test_that("Test that theta = lambda2/lambda1 and that less implies lambda2 < lambda1, thus, treatment is benificial", {
  dat <- generateSurvData(1000, 1000, lambdaP=0.0003/8, lambdaT=0.00001/8, seed=1)
  dat$group <- dplyr::recode_factor(dat$group, "P"=1, "T"=2)
  dat$survTime <- survival::Surv(dat$time, event=dat$status)

  designObj <- designSaviLogrank(1/3, alternative="less")
  result <- saviLogrankTest(survTime~group, designObj, data=dat)

  referenceResult <- 17.1761195
  names(referenceResult) <- "e"
  expect_equal("object"=result$eValue, "expected"=referenceResult)
})


test_that("designSaviLogrank returns a saviDesign object as designSaviT", {
  designT <- designSaviT(deltaMin=0.5, power=0.8, nSim=20, pb=FALSE, seed=1)

  output <- capture.output(
    designObj <- designSaviLogrank(hrMin=0.5, power=0.8, alternative="less",
                                   nSim=50, pb=FALSE, seed=1)
  )

  # No progress bar with pb=FALSE
  expect_equal("object"=length(output), "expected"=0)

  expect_s3_class(designObj, "saviDesign")

  # Same items as the t-test design, apart from those specific to the t-test
  expect_true(all(setdiff(names(designT), c("eType", "varEqual", "simData"))
                  %in% names(designObj)))

  expect_equal("object"=names(designObj[["nPlan"]]), "expected"="nEvents")
  expect_equal("object"=designObj[["designScenario"]], "expected"="1a")
  expect_equal("object"=designObj[["testName"]], "expected"="Logrank")
  expect_equal("object"=designObj[["power"]], "expected"=0.8)
  expect_equal("object"=dim(designObj[["samplePaths"]]),
               "expected"=c(50, unname(designObj[["nPlanBatch"]])))
  expect_true(designObj[["nMean"]] <= designObj[["nPlan"]])
  expect_true(designObj[["nPlan"]] <= designObj[["nPlanBatch"]])

  # The seed makes the design reproducible
  designObj2 <- designSaviLogrank(hrMin=0.5, beta=0.2, alternative="less",
                                  nSim=50, pb=FALSE, seed=1)

  expect_equal("object"=designObj2[["nPlan"]], "expected"=designObj[["nPlan"]])
  expect_equal("object"=designObj2[["nMean"]], "expected"=designObj[["nMean"]])

  # Without power no simulations
  designObj1b <- designSaviLogrank(hrMin=0.5, alternative="less")
  expect_equal("object"=designObj1b[["designScenario"]], "expected"="1b")
  expect_null(designObj1b[["nPlan"]])

  # Given the number of events the power is simulated
  designObj2 <- designSaviLogrank(hrMin=0.5, nEvents=80, alternative="less",
                                  nSim=50, pb=FALSE, seed=1)

  expect_equal("object"=designObj2[["designScenario"]], "expected"="2")
  expect_equal("object"=designObj2[["nPlan"]], "expected"=c("nEvents"=80))
  expect_true(designObj2[["power"]] > 0.5 && designObj2[["power"]] <= 1)
  expect_null(designObj2[["beta"]])

  # nPlan is an alias of nEvents
  designObj2b <- designSaviLogrank(hrMin=0.5, nPlan=80, alternative="less",
                                   nSim=50, pb=FALSE, seed=1)
  expect_equal("object"=designObj2b[["power"]], "expected"=designObj2[["power"]])

  # Print and plot as for the t-test
  expect_output(print(designObj), "Savi Exact Logrank Design")

  grDevices::pdf(NULL)
  expect_error(plot(designObj), NA)
  expect_error(plot(designObj2), NA)
  grDevices::dev.off()
})

test_that("The Gaussian logrank design also simulates rejections for alternative less", {
  designLess <- designSaviLogrank(hrMin=0.5, power=0.8, exact=FALSE,
                                  alternative="less", nSim=50, pb=FALSE, seed=1)
  designGreater <- designSaviLogrank(hrMin=2, power=0.8, exact=FALSE,
                                     alternative="greater", nSim=50, pb=FALSE, seed=1)

  expect_s3_class(designLess, "saviDesign")
  expect_equal("object"=designLess[["alternative"]], "expected"="less")
  expect_equal("object"=designLess[["testName"]], "expected"="Logrank")
  expect_equal("object"=names(designLess[["nPlan"]]), "expected"="nEvents")

  # Most simulated trials reject
  expect_true(sum(as.numeric(designLess[["breakVector"]])) < 25)

  expect_true(sum(as.numeric(designGreater[["breakVector"]])) < 25)

  # Same sampling horizon as the mirror image
  expect_equal("object"=unname(designLess[["nPlanBatch"]]),
               "expected"=unname(designGreater[["nPlanBatch"]]))
})

test_that("saviLogrankTest returns a sequential saviTest object as saviTTest", {
  dat <- generateSurvData(300, 300, lambdaP=0.0065, lambdaT=0.0065/2, seed=1)

  designObj <- designSaviLogrank(hrMin=0.5)

  result <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
                            designObj=designObj)

  expect_s3_class(result, "saviTest")
  expect_equal("object"=result[["testName"]], "expected"="Logrank")
  expect_equal("object"=result[["testType"]], "expected"="eLogrank")

  sumStats <- result[["sumStats"]]
  mIter <- length(sumStats[["stopTimeVector"]])

  expect_equal("object"=length(result[["eValueVec"]]), "expected"=mIter)
  expect_equal("object"=result[["timeVec"]], "expected"=sumStats[["stopTimeVector"]])
  expect_equal("object"=result[["n1Vec"]],
               "expected"=cumsum(sumStats[["obs0Vector"]]+sumStats[["obs1Vector"]]))
  expect_equal("object"=result[["n1Vec"]][mIter], "expected"=unname(result[["n"]]))

  handResult <- 1/2*exp(cumsum(sumStats[["logEValueGreater"]])) +
    1/2*exp(cumsum(sumStats[["logEValueLess"]]))

  expect_equal("object"=result[["eValueVec"]], "expected"=handResult)
  expect_equal("object"=unname(result[["eValue"]]), "expected"=handResult[mIter])
  expect_equal("object"=result[["fpt"]],
               "expected"=min(which(handResult >= 20)))

  # An interim analysis equals the corresponding entry of the path
  someIndex <- 30
  someTime <- result[["timeVec"]][someIndex]

  datSoFar <- dat
  datSoFar$status[datSoFar$time > someTime] <- 1
  datSoFar$time <- pmin(datSoFar$time, someTime)

  interimResult <- saviLogrankTest(survival::Surv(time, status) ~ group,
                                   data=datSoFar, designObj=designObj)

  expect_equal("object"=unname(interimResult[["eValue"]]),
               "expected"=result[["eValueVec"]][someIndex])

  # Gaussian test: by default taken from the design
  designObjG <- designSaviLogrank(hrMin=0.5, exact=FALSE)

  resultG <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
                             designObj=designObjG)

  expect_equal("object"=resultG[["testType"]], "expected"="gLogrank")
  expect_true(is.numeric(resultG[["eValue"]]))
  expect_equal("object"=unname(resultG[["eValue"]]),
               "expected"=resultG[["eValueVec"]][mIter])
  expect_equal("object"=resultG[["confSeqMatrix"]][mIter, ],
               "expected"=resultG[["confSeq"]])

  resultG2 <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
                              designObj=designObj, exact=FALSE)

  expect_equal("object"=resultG2[["eValue"]], "expected"=resultG[["eValue"]])

  # Not sequential
  resultNotSeq <- saviLogrankTest(survival::Surv(time, status) ~ group, data=dat,
                                  designObj=designObj, sequential=FALSE)

  expect_null(resultNotSeq[["eValueVec"]])
  expect_equal("object"=resultNotSeq[["eValue"]], "expected"=result[["eValue"]])

  # Print and plot as for the t-test
  expect_output(print(result), "Savi Exact Logrank")
  expect_output(print(resultG), "confidence sequence")

  grDevices::pdf(NULL)
  expect_error(plot(result), NA)
  expect_error(plot(resultG), NA)
  expect_error(plot(resultG, wantConfSeqPlot=TRUE), NA)
  expect_warning(plot(result, wantConfSeqPlot=TRUE), "No confidence sequence")
  expect_warning(plot(resultNotSeq), "No sequential analysis")
  grDevices::dev.off()
})

test_that("The simulated paths of the design equal the test on the same data", {
  nMax <- 40

  samplingResult <- sampleLogrankStoppingTimes(
    0.5, nSim=3, nMax=nMax, pb=FALSE, seed=7, alternative="twoSided",
    wantSimData=TRUE, wantEValuesAtNMax=TRUE, m0=100, m1=100)

  designObj <- designSaviLogrank(hrMin=0.5)

  for (sim in 1:3) {
    obs1 <- samplingResult[["simData"]][["obs1"]][sim, ]

    # One event per time, in the simulated order, the others are censored
    time <- c(1:nMax, rep(nMax+1, 200-nMax))
    group <- factor(c(ifelse(obs1==1, "T", "P"),
                      rep("P", 100-sum(obs1==0)), rep("T", 100-sum(obs1==1))))
    status <- c(rep(1, nMax), rep(0, 200-nMax))

    result <- saviLogrankTest(survival::Surv(time, status) ~ group,
                              designObj=designObj)

    expect_equal("object"=unname(result[["eValue"]]),
                 "expected"=samplingResult[["eValuesAtNMax"]][sim])

    lastIndex <- min(result[["fpt"]], nMax)

    expect_equal("object"=result[["eValueVec"]][1:lastIndex],
                 "expected"=as.numeric(samplingResult[["samplePaths"]][sim, 1:lastIndex]))

    if (is.finite(result[["fpt"]]))
      expect_equal("object"=samplingResult[["stoppingTimes"]][sim],
                   "expected"=result[["fpt"]])
  }
})
