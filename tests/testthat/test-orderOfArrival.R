test_that("computeGroupOrder interleaves proportionally", {
  expect_equal(computeGroupOrder(3, 3), c(1, 2, 1, 2, 1, 2))
  expect_equal(computeGroupOrder(2, 6), c(2, 1, 2, 2, 2, 1, 2, 2))
  expect_equal(computeGroupOrder(5, 2), c(1, 2, 1, 1, 1, 2, 1))
  expect_equal(computeGroupOrder(0, 2), c(2, 2))

  someOrder <- computeGroupOrder(17, 43)
  expect_equal(sum(someOrder==1), 17)
  expect_equal(sum(someOrder==2), 43)

  # The share of group 1 stays close to the final share
  n1Vec <- cumsum(someOrder==1)
  expect_true(all(abs(n1Vec-seq_along(someOrder)*17/60) <= 1))
})

test_that("checkAndReturnGroupOrder checks the order", {
  expect_equal(checkAndReturnGroupOrder(NULL, 2, 2), c(1, 2, 1, 2))
  expect_equal(checkAndReturnGroupOrder("interleaved", 2, 2), c(1, 2, 1, 2))
  expect_equal(checkAndReturnGroupOrder(c(2, 2, 1, 1), 2, 2), c(2, 2, 1, 1))
  expect_error(checkAndReturnGroupOrder(c(1, 2), 2, 2))
  expect_error(checkAndReturnGroupOrder(c(1, 1, 1, 2), 2, 2))
})

test_that("saviZTest is run after each observation in the order of arrival", {
  set.seed(1)
  x <- rnorm(7, 0.6)
  y <- rnorm(4)

  designObj <- designSaviZ(meanDiffMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)

  groupOrder <- c(2, 1, 1, 2, 1, 1, 1, 2, 1, 2, 1)
  res <- saviZTest(x, y, designObj=designObj, groupOrder=groupOrder)

  # By hand from the definition of the z-statistic
  byHand <- sapply(seq_along(groupOrder), function(k) {
    n1 <- sum(groupOrder[1:k]==1)
    n2 <- sum(groupOrder[1:k]==2)

    if (n1==0 || n2==0)
      return(1)

    z <- sqrt(n1*n2/(n1+n2))*(mean(x[1:n1])-mean(y[1:n2]))

    saviZTestStat(z=z, parameter=designObj$parameter, n1=n1, n2=n2,
                  eType=designObj$eType,
                  alternative=designObj$alternative)$eValue
  })

  expect_equal(res$eValueVec, unname(byHand))
  expect_equal(res$nVec, 1:11)
  expect_equal(res$n1Vec, cumsum(groupOrder==1))
  expect_equal(res$n2Vec, cumsum(groupOrder==2))
  expect_equal(res$groupOrder, groupOrder)

  # No evidence and no interval as long as a group is empty
  expect_equal(res$eValueVec[1], 1)
  expect_equal(res$eRelevanceVec[1], 1)
  expect_equal(res$confSeqMatrix[1, ], c(-Inf, Inf))

  # The paths are stored as for saviIpdMa
  expect_equal(names(res$paths),
               c("index", "time", "n1", "n2", "group", "logE", "logERelevance",
                 "lower", "upper"))
  expect_equal(res$paths$logE, log(res$eValueVec))

  # The e-value of all data does not depend on the order
  resInterleaved <- saviZTest(x, y, designObj=designObj)
  resBlocked <- saviZTest(x, y, designObj=designObj,
                          groupOrder=rep(1:2, c(7, 4)))

  expect_equal(resInterleaved$groupOrder, computeGroupOrder(7, 4))
  expect_equal(unname(resInterleaved$eValue), unname(res$eValue))
  expect_equal(unname(resBlocked$eValue), unname(res$eValue))
  expect_equal(unname(tail(res$eValueVec, 1)), unname(res$eValue))

  # All of x first: the e-value is 1 until the first y comes in
  expect_equal(resBlocked$eValueVec[1:7], rep(1, 7))

  expect_error(saviZTest(x, y, designObj=designObj, groupOrder=c(1, 2)))
})

test_that("The formula methods take the rows as the order of arrival", {
  set.seed(2)
  groupOrder <- c(2, 1, 1, 2, 1, 2, 2, 1, 1, 2)
  dat <- data.frame(outcome=rnorm(10), group=c("a", "b")[groupOrder])

  x <- dat$outcome[dat$group=="a"]
  y <- dat$outcome[dat$group=="b"]

  designObjZ <- designSaviZ(meanDiffMin=0.5, testType="twoSample")
  designObjT <- designSaviT(deltaMin=0.5, testType="twoSample")

  expect_equal(saviZTest(outcome ~ group, data=dat, designObj=designObjZ)$eValueVec,
               saviZTest(x, y, designObj=designObjZ, groupOrder=groupOrder)$eValueVec)
  expect_equal(saviTTest(outcome ~ group, data=dat, designObj=designObjT)$eValueVec,
               saviTTest(x, y, designObj=designObjT, groupOrder=groupOrder)$eValueVec)

  # groupOrder overrules the rows
  expect_equal(
    saviTTest(outcome ~ group, data=dat, designObj=designObjT,
              groupOrder="interleaved")$groupOrder,
    computeGroupOrder(5, 5))

  # Missing observations are removed from the order
  datNa <- dat
  datNa$outcome[3] <- NA
  resNa <- saviTTest(outcome ~ group, data=datNa, designObj=designObjT)
  expect_equal(resNa$groupOrder, groupOrder[-3])

  xNa <- x
  xNa[2] <- NA
  expect_equal(saviTTest(xNa, y, designObj=designObjT,
                         groupOrder=groupOrder)$eValueVec, resNa$eValueVec)

  # Rows sorted by group are announced
  expect_message(saviTTest(outcome ~ group, data=dat[order(dat$group), ],
                           designObj=designObjT), "sorted by group")
})

test_that("saviTTest two-sample paths end at the e-value of all data", {
  set.seed(3)
  x <- rnorm(12, 0.5)
  y <- rnorm(20)

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  res <- saviTTest(x, y, designObj=designObj)
  expect_length(res$eValueVec, 32)
  expect_equal(unname(tail(res$eValueVec, 1)), unname(res$eValue))

  resWelch <- suppressWarnings(
    saviTTest(x, y, designObj=designObj, varEqual=FALSE)
  )
  expect_equal(unname(tail(resWelch$eValueVec, 1)), unname(resWelch$eValue))

  # Entry k is the test of the data up to k
  k <- 15
  n1 <- res$n1Vec[k]
  n2 <- res$n2Vec[k]
  resPart <- saviTTest(x[1:n1], y[1:n2], designObj=designObj,
                       sequential=FALSE)
  expect_equal(res$eValueVec[k], unname(resPart$eValue))
})

test_that("One-sample and paired tests are analysed as before", {
  set.seed(4)
  x <- rnorm(9, 0.4)
  y <- rnorm(9)

  res <- saviTTest(x, designObj=designSaviT(deltaMin=0.5, testType="oneSample"))
  expect_equal(res$nVec, 1:9)
  expect_null(res$groupOrder)

  resPaired <- saviTTest(x, y, paired=TRUE,
                         designObj=designSaviT(deltaMin=0.5, testType="paired"))
  expect_equal(resPaired$nVec, 1:9)
  expect_null(resPaired$groupOrder)
})

test_that("Two-sample designs are simulated with an analysis per observation", {
  expect_silent(
    designObj <- designSaviT(deltaMin=0.7, power=0.8, testType="twoSample",
                             relevanceTest=TRUE, alphaRelevance=0.05,
                             nSim=50, seed=1, pb=FALSE)
  )

  allocation <- designObj$allocation
  nPlanBatch <- designObj$nPlanBatch

  expect_equal(length(allocation$groupOrder), sum(nPlanBatch))
  expect_equal(dim(designObj$samplePaths), c(50, sum(nPlanBatch)))
  expect_true(all(allocation$stoppingTimes >= 1 &
                    allocation$stoppingTimes <= sum(nPlanBatch)))

  # The number of group 1 at stopping matches the total stopping time
  rejected <- which(as.numeric(designObj$breakVector)==0)
  expect_equal(allocation$n1Vector[allocation$stoppingTimes[rejected]],
               designObj$bootObjN1Plan$data[rejected])

  designObjZ <- designSaviZ(meanDiffMin=0.6, power=0.8, testType="twoSample",
                            ratio=2, nSim=50, seed=1, pb=FALSE)
  expect_equal(unname(designObjZ$nPlan[2]), unname(2*designObjZ$nPlan[1]))
  expect_equal(sum(designObjZ$allocation$groupOrder==2),
               2*sum(designObjZ$allocation$groupOrder==1))

  # One-sample designs carry no allocation
  expect_null(designSaviZ(meanDiffMin=0.6, power=0.8, testType="oneSample",
                          nSim=50, seed=1, pb=FALSE)$allocation)
})

test_that("Plots of two-sample tests and designs work with and without allocation", {
  set.seed(5)
  x <- rnorm(15, 0.5)
  y <- rnorm(25)

  designObj <- designSaviT(deltaMin=0.6, power=0.8, testType="twoSample",
                           nSim=30, seed=1, pb=FALSE)
  res <- saviTTest(x, y, designObj=designObj)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_silent(plot(res))
  expect_silent(plot(res, wantAllocation=FALSE))
  expect_silent(plot(res, wantConfSeqPlot=TRUE))
  expect_error(suppressWarnings(plot(designObj)), NA)

  # Objects of earlier versions have no order of arrival or allocation
  resOld <- res
  resOld$nVec <- resOld$groupOrder <- resOld$paths <- NULL
  resOld$n1Vec <- 1:15
  resOld$eValueVec <- res$eValueVec[1:15]
  resOld$confSeqMatrix <- res$confSeqMatrix[1:15, ]
  expect_silent(plot(resOld))

  # Many observations: a strip instead of a rug
  resLarge <- saviTTest(rnorm(150), rnorm(150), designObj=designObj,
                        sequential=TRUE)
  expect_silent(plot(resLarge))
})

test_that("plot.saviTest draws the panel views and follows the shared style", {
  set.seed(6)
  designObj <- designSaviT(deltaMin=0.6, testType="twoSample",
                           relevanceTest=TRUE, alphaRelevance=0.05)
  res <- saviTTest(rnorm(20, 0.6), rnorm(25), designObj=designObj)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_silent(plot(res))
  expect_silent(plot(res, type="split"))
  expect_silent(plot(res, type="eValue"))
  expect_silent(plot(res, type="eRelevance", log="xy"))
  expect_silent(plot(res, type="split", wantAllocation=FALSE))
  expect_silent(plot(res, style=saviPlotStyle(overColour="purple")))

  # The layout is restored after the stacked panels
  expect_equal(graphics::par("mfrow"), c(1, 1))

  # Without a relevance test
  resPlain <- saviTTest(rnorm(20, 0.6), rnorm(25),
                        designObj=designSaviT(deltaMin=0.6,
                                              testType="twoSample"))
  expect_silent(plot(resPlain, type="split"))
  expect_warning(plot(resPlain, type="eRelevance"), "No e-relevance")

  expect_identical(saviPlotStyle(), saviMetaPlotStyle())

  oldOptions <- options(safestats.plotStyle=saviPlotStyle(overColour="red"))
  expect_equal(resolveSaviMetaPlotStyle()$overColour, "red")
  options(oldOptions)
})
