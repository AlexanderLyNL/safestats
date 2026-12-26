test_that("the effect sizes convert as stated", {
  for (K in c(2, 3, 6)) {
    worst <- computeAnovaEffectSizes(deltaMin=0.6, K=K)
    one <- computeAnovaEffectSizes(deltaMin=0.6, K=K, deltaMinRule="oneGroup")

    expect_equal(worst$cohensF, 0.6/sqrt(2*K))
    expect_equal(one$cohensF, 0.6*sqrt(K-1)/K)
    expect_equal(worst$cohensF^2, (K-1)/(2*K)*worst$rms^2)
    expect_equal(worst$etaSq, worst$cohensF^2/(1+worst$cohensF^2))

    # The design agrees
    expect_equal(unname(designSaviAnova(deltaMin=0.6, K=K)$esMin), worst$rms)
    expect_equal(unname(designSaviAnova(deltaMin=0.6, K=K)$parameter), 2*K*worst$cohensF^2/(K-1))

    # And back
    fromF <- computeAnovaEffectSizes(cohensF=worst$cohensF, K=K)
    expect_equal(fromF$standardisedMeans, worst$standardisedMeans)
    expect_equal(computeAnovaEffectSizes(etaSq=worst$etaSq, K=K)$rms, worst$rms)
    expect_equal(fromF$esType, "cohensF")
  }

  # With equal allocation the pattern does not matter for rms and g
  expect_equal(computeAnovaEffectSizes(cohensF=0.25, K=4)$rms,
               computeAnovaEffectSizes(cohensF=0.25, K=4, deltaMinRule="oneGroup")$rms)

  # Unequal allocation: f is weighted
  unequal <- computeAnovaEffectSizes(cohensF=0.3, K=3, prob=c(2, 1, 1))
  m <- unequal$standardisedMeans; w <- c(0.5, 0.25, 0.25)
  expect_equal(sqrt(sum(w*(m-sum(w*m))^2)), 0.3)

  expect_error(computeAnovaEffectSizes(deltaMin=0.5, cohensF=0.2, K=3), "exactly one")
  expect_error(computeAnovaEffectSizes(etaSq=1.2, K=3), "smaller than 1")
  expect_error(computeAnovaEffectSizes(cohensF=0.2), "number of groups K")
})

test_that("designs, generators and samplers take Cohen's f and eta squared", {
  byDelta <- designSaviAnova(deltaMin=0.6, K=3)
  byF <- designSaviAnova(cohensF=byDelta$cohensF, K=3)
  byEta <- designSaviAncova(etaSq=byDelta$etaSq, K=3, p=1)

  expect_equal(byF$parameter, byDelta$parameter)
  expect_equal(byEta$parameter, byDelta$parameter)
  expect_equal(byF$esType, "cohensF")
  expect_equal(byEta$esType, "etaSq")
  expect_equal(byF$etaSq, byDelta$etaSq)
  expect_output(print(byF), "minimal Cohen's f = ")
  expect_output(print(byEta), "minimal partial eta squared = ")
  expect_output(print(byDelta), "any two groups, worst case")
  expect_output(print(designSaviAnova(deltaMin=0.6, K=3, deltaMinRule="oneGroup")),
                "one group differs from the others")
  expect_error(designSaviAnova(deltaMin=0.5, cohensF=0.2, K=3), "one way only")
  expect_error(designSaviAnova(cohensF=0.2), "number of groups K")

  # The same seed gives the same simulated design as the equivalent deltaMin
  design1 <- designSaviAnova(deltaMin=0.9, K=3, power=0.8, nSim=200, seed=1, pb=FALSE)
  design2 <- designSaviAnova(cohensF=design1$cohensF, K=3, power=0.8, nSim=200, seed=1, pb=FALSE)
  expect_equal(design2$nPlan, design1$nPlan)
  expect_equal(design1$plotSubtitle, "True standardised mean difference = 0.9 (worst case)")
  expect_match(design2$plotSubtitle, "True Cohen's f = ")
  expect_s3_class(ggplotSaviDesign(design2), "ggplot")

  dat <- generateAnovaData(n=c(40, 20, 20), cohensF=0.3, seed=1)
  expect_equal(attr(dat, "truth")$cohensF, 0.3)
  expect_equal(attr(generateAncovaData(n=10, K=4, etaSq=0.1, seed=1), "truth")$etaSq, 0.1)
  expect_error(generateAnovaData(n=10, K=3, deltaTrue=0.5, cohensF=0.3), "exactly one")

  res <- sampleStoppingTimesSaviAnova(cohensF=0.4, K=3, nMax=200, nSim=50, seed=1, pb=FALSE)
  ref <- sampleStoppingTimesSaviAnova(deltaTrue=0.4*sqrt(6), K=3, nMax=200, nSim=50, seed=1, pb=FALSE)
  expect_equal(res$stoppingTimes, ref$stoppingTimes)
})

test_that("scenario 3.b gives the g with the narrowest intervals at nPlan", {
  alpha <- 0.05

  for (K in c(2, 3, 5)) {
    x <- stats::uniroot(function(x) x - log1p(x) - 2*log(1/alpha)/(K-1), c(1e-6, 100), tol=1e-12)$root
    res <- computeGAnovaNPlan(nPlan=rep(40, K), sigmaKnown=TRUE)
    expect_equal(res$parameter, 2*K*x/(40*K), tolerance=1e-5)
  }

  # The g of the design minimises the mean squared half-width of the
  # intervals that saviContrasts() gives
  nPlan <- c(60, 30, 30)
  designObj <- designSaviAnova(nPlan=nPlan)
  expect_equal(designObj$designScenario, "3b")
  expect_equal(unname(designObj$parameter), computeGAnovaNPlan(nPlan)$parameter)
  expect_equal(unname(designObj$nPlan), nPlan)
  expect_null(designObj$power)
  expect_output(print(designObj), "implied Cohen's f")

  dat <- generateAnovaData(n=nPlan, deltaTrue=c(0, 0), allocation="sorted", seed=3)
  meanSq <- function(g) {
    tempDesign <- designObj
    tempDesign$parameter <- c(g=g)
    tab <- saviContrasts(saviAnovaOne(outcome ~ group, data=dat, designObj=tempDesign,
                                      sequential=FALSE), type="pairwise")$table
    mean(((tab$upper - tab$lower)/2)^2)
  }
  gStar <- unname(designObj$parameter)
  expect_lt(meanSq(gStar), meanSq(gStar*1.3))
  expect_lt(meanSq(gStar), meanSq(gStar/1.3))
  expect_equal(stats::optimize(meanSq, c(gStar/3, gStar*3))$minimum, gStar, tolerance=0.02)

  # With covariates and known sigma
  expect_gt(designSaviAncova(nPlan=nPlan, p=3)$parameter, 0)
  expect_gt(designSaviAnova(nPlan=nPlan, sigmaKnown=TRUE)$parameter, 0)
  expect_error(computeGAnovaNPlan(c(1, 1, 1)), "too small")
})
