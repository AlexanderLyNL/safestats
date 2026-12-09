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
