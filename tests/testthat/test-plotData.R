test_that("computeSaviDesignPlotData describes the paths plot of a design", {
  designObj <- designSaviT(deltaMin=0.5, power=0.8, testType="twoSample",
                           relevanceTest=TRUE, deltaTrue=0.3, nSim=80,
                           seed=2, pb=FALSE)
  plotData <- computeSaviDesignPlotData(designObj, numSamplePaths=40,
                                        wantQuantiles=FALSE)

  expect_equal(plotData$type, "paths")
  expect_equal(unname(plotData$counts["all"]), 80)
  expect_equal(sum(plotData$counts[c("alt", "fut", "not")]), 80)

  breakVector <- as.vector(as.matrix(designObj$breakVector))
  expect_equal(unname(plotData$counts["alt"]), sum(breakVector==0))
  expect_equal(unname(plotData$counts["fut"]), sum(breakVector==-1))

  # At most the requested number of paths, each with a known outcome
  pathData <- plotData$pathData
  expect_true(length(unique(pathData$path)) <= 40)
  expect_true(all(pathData$outcome %in% c("alt", "fut", "not")))
  expect_true(all(pathData$n[pathData$n==0]==0))

  # A path that stopped ends exactly at its threshold
  endPointData <- plotData$endPointData
  alpha <- designObj$alpha
  alphaRelevance <- designObj$relevanceTestSim$alpha

  expect_equal(unique(endPointData$logEvidence[endPointData$outcome=="alt"]),
               log(1/alpha))
  expect_equal(unique(endPointData$logEvidence[endPointData$outcome=="fut"]),
               log(alphaRelevance))
  expect_false("not" %in% endPointData$outcome)

  for (pathId in endPointData$path) {
    somePath <- pathData[pathData$path==pathId, ]
    someEnd <- endPointData[endPointData$path==pathId, ]

    expect_equal(somePath$n[nrow(somePath)], someEnd$n)
    expect_equal(somePath$logEvidence[nrow(somePath)], someEnd$logEvidence)
  }

  # The stacked histogram sits on top of the threshold and adds up
  histRects <- plotData$histRects
  expect_true(all(histRects$ymin >= log(1/alpha) - 1e-12))
  expect_true(all(histRects$ymax > histRects$ymin))

  expect_equal(unname(plotData$thresholds),
               c(log(alphaRelevance), 0, log(1/alpha)))
  expect_equal(length(plotData$legendLabels), 3)
  expect_match(plotData$legendLabels[1],
               paste0(round(plotData$counts[["alt"]]/80*100, 1), "%"),
               fixed=TRUE)

  # Quantiles of the stopping times on the scale of the plot
  plotDataQuant <- suppressWarnings(
    computeSaviDesignPlotData(designObj, wantQuantiles=c(0.1, 0.2)))
  expect_equal(plotDataQuant$quants,
               unname(round(stats::quantile(
                 designObj$allocation$stoppingTimes,
                 plotDataQuant$wantQuantiles), 2)))

  # Step lines have two points per analysis
  plotDataStep <- computeSaviDesignPlotData(designObj, numSamplePaths=5,
                                            wantStepLines=TRUE,
                                            wantQuantiles=FALSE)
  firstPath <- plotDataStep$pathData[plotDataStep$pathData$path==1, ]
  expect_equal(nrow(firstPath), 2*max(firstPath$n)+1)
})

test_that("computeSaviDesignPlotData describes the histogram of a design", {
  designObj <- designSaviZ(meanDiffMin=0.6, power=0.8, nSim=60, seed=3,
                           pb=FALSE)
  plotData <- computeSaviDesignPlotData(designObj, numSamplePaths=0)

  expect_equal(plotData$type, "histogram")
  expect_equal(sum(plotData$stopHist$counts), 60)
  expect_equal(nrow(plotData$histData), length(plotData$stopHist$counts))
  expect_true(plotData$lastBottom <= plotData$lastTop + 1e-12)

  expect_null(computeSaviDesignPlotData(designObj, numSamplePaths=-1))
  expect_null(computeSaviDesignPlotData(designSaviZ(nPlan=10)))
})

test_that("A design in which no experiment rejects can be plotted", {
  designObj <- designSaviZ(meanDiffMin=0.6, nPlan=20, meanDiffTrue=0,
                           nSim=30, seed=1, pb=FALSE)
  designObj$samplePaths <- Matrix::Matrix(
    matrix(0.5, nrow=30, ncol=ncol(designObj$samplePaths)), sparse=TRUE)
  plotData <- suppressWarnings(computeSaviDesignPlotData(designObj))

  expect_equal(plotData$counts[["alt"]], 0)
  expect_null(plotData$histRects)
  expect_true(all(plotData$pathData$outcome=="not"))

  pdf(NULL)
  on.exit(dev.off())
  expect_error(suppressWarnings(plot(designObj)), NA)
})

test_that("computeSaviTestPlotData describes the plots of a test", {
  set.seed(4)
  x <- rnorm(40, mean=0.8)
  y <- rnorm(30)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample",
                           relevanceTest=TRUE, nPlan=c(40, 30))
  res <- suppressWarnings(saviTTest(x, y, designObj=designObj,
                                    sequential=TRUE))

  plotData <- computeSaviTestPlotData(res)

  expect_equal(plotData$type, "eValue")
  expect_true(plotData$isTotalScale)
  expect_equal(plotData$xVec, res$nVec)
  expect_equal(plotData$eValueVec, res$eValueVec)
  expect_true(plotData$relevanceTest)
  expect_equal(plotData$crossedE, any(res$eValueVec >= 1/designObj$alpha))
  expect_equal(plotData$maxX, 70)
  expect_true(plotData$maxY >= 1/designObj$alpha)
  expect_false(plotData$subdueE && plotData$subdueRelevance)

  expect_false(computeSaviTestPlotData(res, wantRelevance=FALSE)$relevanceTest)
  expect_false(computeSaviTestPlotData(res, wantAllocation=FALSE)$wantAllocation)

  confData <- computeSaviTestPlotData(res, plotType="confSeq")
  expect_true(all(is.finite(confData$lowerLine)))
  expect_true(all(is.finite(confData$upperLine)))
  expect_true(all(confData$lowerLine <= confData$upperLine))

  isFiniteRow <- is.finite(res$confSeqMatrix[, 1])
  expect_equal(confData$lowerLine[isFiniteRow],
               res$confSeqMatrix[isFiniteRow, 1])
  expect_equal(confData$maxBound, max(res$confSeqMatrix[
    is.finite(res$confSeqMatrix[, 2]), 2]))

  running <- computeSaviTestPlotData(res, plotType="confSeq",
                                     runningIntersection=TRUE)
  expect_true(all(diff(running$upperLine) <= 1e-12))
  expect_true(all(diff(running$lowerLine) >= -1e-12))

  # Infinite e-values are removed, with a warning
  resInf <- res
  resInf$eValueVec[5] <- Inf
  expect_warning(plotDataInf <- computeSaviTestPlotData(resInf), "Overflow")
  expect_equal(length(plotDataInf$xVec), 69)

  # Nothing to plot without a sequential analysis
  resFixed <- suppressWarnings(saviTTest(x, y, designObj=designObj,
                                         sequential=FALSE))
  expect_warning(expect_null(computeSaviTestPlotData(resFixed)),
                 "No sequential analysis")
})

test_that("The checks of the tests and data generators are separate functions", {
  expect_error(checkSaviZOrTTestInput("t", hasSecondSample=FALSE,
                                      paired=TRUE),
               "Paired analysis requested", class="saviInputError")

  designObj <- designSaviZ(meanDiffMin=0.5, testType="twoSample")
  checked <- checkSaviZOrTTestInput("z", hasSecondSample=TRUE,
                                    designObj=designObj)
  expect_equal(checked$testType, "twoSample")
  expect_equal(checked$ciValue, 0.95)
  expect_equal(checked$alternative, "twoSided")

  expect_warning(checkSaviZOrTTestInput("t", hasSecondSample=TRUE,
                                        designObj=designObj),
                 "not constructed for the t-test")
  expect_warning(checkSaviZOrTTestInput("z", hasSecondSample=FALSE,
                                        designObj=designObj),
                 "test type of designObj")
  expect_warning(pilot <- checkSaviZOrTTestInput("t"), "No designObj given")
  expect_true(pilot$designObj$pilot)
  expect_error(checkSaviZOrTTestInput("z", hasSecondSample=TRUE,
                                      designObj=designObj, ciValue=1.2),
               class="saviInputError")

  checkedGen <- checkGenerateIpdDataInput(c(20, 30), 0.5, sigma=2)
  expect_equal(checkedGen$nSites, 2)
  expect_equal(checkedGen$sigma, c(2, 2))
  expect_equal(checkedGen$n1 + checkedGen$n2, c(20, 30))
  expect_error(checkGenerateIpdDataInput(30, 0.3, nSites=3, sigma=c(1, 2)),
               "sigma should be of length 1 or of length nSites",
               class="saviInputError")

  dat <- generateIpdData(40, 0.5, nSites=3)
  designObjT <- designSaviT(deltaMin=0.5, testType="twoSample")
  checkedIpd <- checkSaviIpdMaInput(dat, designObj=designObjT)

  expect_equal(checkedIpd$nSites, 3)
  expect_equal(checkedIpd$nTotal, 120)
  expect_error(checkSaviIpdMaInput(dat[, 1:2], designObj=designObjT),
               class="saviError")
  expect_error(checkSaviIpdMaInput(1:3), class="saviInputError")
})
