# Unit tests for the stopping rules of saviIpdMa()

test_that("saviIpdMa: by default the sites do not stop by themselves", {
  # A large effect, so that each site reaches its own threshold early, and a
  # meta threshold that is not reached
  set.seed(1)
  dat <- generateIpdData(n=c(60, 60), esTrue=1.5)
  designObj <- designSaviT(deltaMin=0.7, testType="twoSample")

  res <- saviIpdMa(dat, designObj, alphaMeta=1e-300)

  expect_false(res$settings$siteStop)
  expect_equal(res$metaStopDecision, 0L)

  # All participants of all sites are used
  expect_equal(unname(res$nSamples), c(60, 60))
  expect_equal(res$nUsed, 120)

  # The e-value of a site is that of the savi t-test on all its data
  for (site in levels(dat$site)) {
    siteData <- dat[dat$site==site, ]
    reference <- suppressWarnings(saviTTest(
      x=siteData$outcome[siteData$group=="A"],
      y=siteData$outcome[siteData$group=="B"],
      designObj=designObj, sequential=FALSE))

    expect_equal(exp(res$logEValues[[site]]), unname(reference$eValue),
                 tolerance=1e-8)
  }

  expect_equal(res$logMetaE, sum(res$logEValues))

  # The decision of a site is its status at the end
  expect_equal(unname(res$stopDecision),
               as.integer(res$logEValues >= log(20)))
  expect_true(all(res$stopDecision==1))
  expect_output(print(res), "threshold")
})

test_that("saviIpdMa: siteStop=TRUE stops a site at its own threshold", {
  set.seed(1)
  dat <- generateIpdData(n=c(60, 60), esTrue=1.5)
  designObj <- designSaviT(deltaMin=0.7, testType="twoSample")

  res <- saviIpdMa(dat, designObj, alphaMeta=1e-300, siteStop=TRUE)

  expect_true(res$settings$siteStop)
  expect_true(all(res$stopDecision==1))
  expect_true(all(res$nSamples < 60))
  expect_true(all(res$logEValues >= log(20)))
  expect_output(print(res), "stopped")

  # Each site stopped at the first time its e-value reached 1/alpha
  for (site in levels(dat$site)) {
    sitePath <- res$paths[res$paths$site==site, ]
    expect_equal(which(sitePath$logE >= log(20))[1], nrow(sitePath))
  }

  # Until the first site stops the two versions agree
  resDefault <- saviIpdMa(dat, designObj, alphaMeta=1e-300)
  firstStop <- min(tapply(res$paths$index, res$paths$site, max))
  early <- res$paths$index <= firstStop

  expect_equal(res$paths$logMetaE[early],
               resDefault$paths$logMetaE[resDefault$paths$index <= firstStop])
})

test_that("saviIpdMa: the meta-analysis stops whatever the site rule", {
  set.seed(2)
  dat <- generateIpdData(n=c(100, 100, 100), esTrue=0.8)
  designObj <- designSaviT(deltaMin=0.7, testType="twoSample")

  for (siteStop in c(FALSE, TRUE)) {
    res <- saviIpdMa(dat, designObj, alphaMeta=0.02, siteStop=siteStop)

    expect_equal(res$metaStopDecision, 1L)
    expect_gte(res$logMetaE, log(50))
    expect_lt(res$nUsed, nrow(dat))

    # The meta-analysis stopped at the first crossing
    expect_equal(which(res$paths$logMetaE >= log(50))[1], nrow(res$paths))
  }
})

test_that("plot.saviIpdMa runs for all types, axes and options", {
  designObj <- designSaviT(0.4, relevanceTest=TRUE, testType="twoSample")

  set.seed(3)
  dat <- generateIpdData(480, 0.4, nSites=8)
  res <- saviIpdMa(dat, designObj)

  set.seed(1)
  datNull <- generateIpdData(600, 0, nSites=5)
  resNull <- saviIpdMa(datNull, designObj, alphaMeta=0.02)

  resStop <- saviIpdMa(dat, designObj, siteStop=TRUE)

  designObjNoRelevance <- designSaviT(0.4, testType="twoSample")
  resNoRelevance <- saviIpdMa(dat, designObjNoRelevance)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_null(plot(res))
  expect_null(plot(resNull))
  expect_null(plot(resStop))
  expect_null(plot(resNoRelevance))

  # Two panels are reset afterwards
  expect_equal(graphics::par("mfrow"), c(1, 1))

  expect_null(plot(res, type="eValue"))
  expect_null(plot(res, type="eRelevance"))

  # The axes follow the log argument of the base plot function
  for (someLog in c("", "x", "y", "xy", "yx"))
    expect_null(plot(res, type="eValue", log=someLog))

  expect_null(plot(res, log="xy"))
  expect_error(plot(res, log="z"), "log should be one of")

  expect_null(plot(res, wantSitePaths=FALSE))
  expect_null(plot(res, wantSiteThresholds=FALSE, wantSiteLabels=FALSE,
                   wantRegions=FALSE, wantLegend=FALSE))
  expect_null(plot(res, type="eValue", xlim=c(0, 500), ylim=c(0.01, 1e5),
                   main="Some title", xlab="n", ylab="e"))

  expect_warning(plot(resNoRelevance, type="eRelevance"), "No relevance test")

  # Many sites: no names of the sites by default
  set.seed(2)
  datMany <- generateIpdData(100, 0.3, nSites=20)
  resMany <- saviIpdMa(datMany, designObj, alphaMeta=0.001)

  expect_null(plot(resMany))
  expect_null(plot(resMany, wantSiteLabels=TRUE))
})

test_that("plot.saviIpdMa summarises many sites and follows the shared style", {
  designObj <- designSaviT(0.4, relevanceTest=TRUE, testType="twoSample")

  set.seed(2)
  datMany <- generateIpdData(100, 0.3, nSites=20)
  resMany <- saviIpdMa(datMany, designObj, alphaMeta=0.001)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  # By default a band, with lines for the sites that reach their threshold
  expect_null(plot(resMany))

  for (someSitePaths in c("auto", "lines", "band", "none"))
    expect_null(plot(resMany, type="eValue", sitePaths=someSitePaths))

  expect_null(plot(resMany, sitePaths="band", log="xy"))
  expect_null(plot(resMany, sitePaths="band", log=""))
  expect_null(plot(resMany, wantSiteLabels=FALSE))
  expect_error(plot(resMany, sitePaths="some"), "should be one of")

  # The style: per plot, per colour, and for all plots at once
  someStyle <- saviMetaPlotStyle(continueColour="grey70", maxUnitsAsLines=30L)
  expect_s3_class(someStyle, "saviMetaPlotStyle")
  expect_null(plot(resMany, style=someStyle))
  expect_null(plot(resMany, overColour="red", continueColourBorder="black"))
  expect_error(plot(resMany, style="blue"), "saviMetaPlotStyle")

  expect_equal(safestats:::resolveSaviMetaPlotStyle(someStyle)[["continueColour"]],
               "grey70")
  expect_equal(safestats:::resolveSaviMetaPlotStyle(
    someStyle, "continueColour"="red", "overColour"=NULL)[["continueColour"]],
    "red")

  oldOptions <- options(safestats.metaPlotStyle=someStyle)
  expect_equal(safestats:::resolveSaviMetaPlotStyle()[["maxUnitsAsLines"]], 30L)
  expect_null(plot(resMany))
  options(oldOptions)

  expect_equal(safestats:::resolveSaviMetaPlotStyle()[["maxUnitsAsLines"]], 12L)
})
