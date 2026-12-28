test_that("First-order optimal g is the mean squared pairwise difference", {
  # Single number: one group differs deltaMin from the other groups, which
  # are equal. K-1 of the K(K-1)/2 pairs differ by deltaMin, so
  # g = 2/K*deltaMin^2. For K = 2 this is the eGauss t-test.
  expect_equal(computeGAnova(0.5, K=3, deltaMinRule="oneGroup")$parameter, 1/6)
  expect_equal(computeGAnova(0.5, K=3, deltaMinRule="oneGroup")$deltaRms, 0.5*sqrt(2/3))
  expect_equal(computeGAnova(0.5, K=10, deltaMinRule="oneGroup")$parameter, 0.05)

  # The same as the vectors with one group apart, whichever group it is
  for (deltaVec in list(c(0.5, 0), c(0, 0.5), c(0.5, 0.5), c(-0.5, 0)))
    expect_equal(computeGAnova(deltaVec)$parameter, 1/6)

  expect_equal(computeGAnova(c(0, 0, 0.5, 0))$parameter,
               computeGAnova(0.5, K=5, deltaMinRule="oneGroup")$parameter)

  # The ellipsoid of mean squared pairwise difference g passes through
  # deltaMin on every axis: (2/K) delta' A delta = g at delta = 0.5*e_k
  K <- 4
  A <- K/(K-1)*diag(K-1) - 1/(K-1)
  for (k in seq_len(K-1)) {
    axisPoint <- 0.5*(seq_len(K-1)==k)
    expect_equal(2/K*drop(t(axisPoint) %*% A %*% axisPoint),
                 computeGAnova(0.5, K=K, deltaMinRule="oneGroup")$parameter)
  }

  # With nPlan and sigma unknown the leading term gets the factor 1 + 2/n
  expect_equal(computeGAnova(0.5, K=3, nPlan=30, deltaMinRule="oneGroup")$parameter, 1/6*(1+2/30))

  expect_equal(computeGAnova(0.4, K=2)$parameter, 0.16)
  expect_equal(computeGAnova(0.4, K=2)$parameter,
               unname(matchEParameterWith(0.4, analysisType="t", eType="eGauss")))

  # Vector: delta = (mu1 - mu2, mu1 - mu3)/sigma = (-1/2, -1), K = 3.
  # The three pairwise differences are 1/2 (1 vs 2), 1 (1 vs 3) and
  # 1/2 (2 vs 3), with squares 1/4, 1, 1/4, hence mean 1/2.
  # Via the paper: A = [1, -1/2; -1/2, 1], so
  #   delta' A delta = 1/4 + 1 - 2 * 1/2 * 1/2 * 1 = 3/4, and
  #   g = 2/K * delta' A delta = 2/3 * 3/4 = 1/2.
  res <- computeGAnova(c(-1/2, -1))
  expect_equal(res$K, 3)
  expect_equal(res$parameter, 1/2)
  expect_equal(res$deltaRms, sqrt(1/2))
})

test_that("Finite sample corrections of g match the hand computation", {
  delta <- c(-1/2, -1)

  # Balanced, sigma known: the leading term is exact
  expect_equal(computeGAnova(delta, nPlan=c(10, 10, 10), sigmaKnown=TRUE)$parameter, 1/2)

  # Balanced, sigma unknown: factor 1 + 2/n = 1 + 2/30
  expect_equal(computeGAnova(delta, nPlan=c(10, 10, 10))$parameter, 1/2*(1+2/30))

  # Ancova with p = 10 covariates: n is replaced by n - p = 20
  expect_equal(computeGAnova(delta, nPlan=c(10, 10, 10), p=10)$parameter, 1/2*(1+2/20))
  expect_equal(unname(designSaviAncova(delta, nPlan=c(10, 10, 10), p=10)$parameter), 0.55)

  # Unbalanced n = (10, 10, 20), so q = (1/4, 1/4, 1/2), and for groups 2, 3
  #   Q = diag(q) - q q' = [3/16, -1/8; -1/8, 1/4],  det(Q) = 3/64 - 1/64 = 1/32,
  #   Q^{-1} = 32 * [1/4, 1/8; 1/8, 3/16] = [8, 4; 4, 6],
  #   A Q^{-1} = [1, -1/2; -1/2, 1] [8, 4; 4, 6] = [6, 1; 0, 4],  tr = 10,
  #   A delta = (-1/2 + 1/2, 1/4 - 1) = (0, -3/4),
  #   A Q^{-1} A delta = (-3/4, -3),
  #   delta' A Q^{-1} A delta = 3/8 + 3 = 27/8,
  #   (K - 1) * (27/8) / (3/4) = 2 * 9/2 = 9.
  # Correction: 4/(K n) * (10 - 9) = 4/120 = 1/30.
  # sigma known:   g = 1/2 + 1/30 = 8/15
  # sigma unknown: g = 1/2 * (1 + 2/40) + 1/30 = 67/120
  expect_equal(computeGAnova(delta, nPlan=c(10, 10, 20), sigmaKnown=TRUE)$parameter, 8/15)
  expect_equal(computeGAnova(delta, nPlan=c(10, 10, 20))$parameter, 67/120)

  # For K = 2 the correction vanishes: A = 1, so tr[A/Q] - 1/Q = 0
  expect_equal(computeGAnova(0.4, K=2, nPlan=c(5, 35), sigmaKnown=TRUE)$parameter, 0.16)
})

test_that("designSaviAnova and designSaviAncova return the design of scenario 1.b", {
  designObj <- designSaviAnova(deltaMin=0.5, K=3, deltaMinRule="oneGroup")

  expect_s3_class(designObj, "saviDesign")
  expect_equal(designObj$parameter, c("g"=1/6))
  expect_equal(unname(designObj$esMin), 0.5*sqrt(2/3))
  expect_equal(designObj$testName, "Anova")
  expect_equal(designObj$designScenario, "1b")
  expect_equal(designObj$alpha, 0.05)

  designObjZ <- designSaviAncova(deltaMin=0.5, K=3, p=2, deltaMinRule="oneGroup")
  expect_equal(designObjZ$parameter, c("g"=1/6))

  # The parameter g can be set directly, e.g., if all groups are expected
  # to differ by about 0.5
  expect_equal(designSaviAnova(K=3, parameter=0.25)$parameter, c("g"=0.25))
  expect_equal(designObjZ$testName, "Ancova")
  expect_equal(designObjZ$p, 2)

  expect_error(designSaviAnova(), "deltaMin")
  expect_error(designSaviAnova(deltaMin=0.5), "number of groups K")
})

test_that("Two groups: the anova e-value matches the hand computation and the eGauss t-test", {
  # Group a: 1, 3 (mean 2). Group b: 4, 6 (mean 5). g = 1.
  #   nQ = n1 n2 / n = 2 * 2 / 4 = 1,  R = 2 - 5 = -3,  b = nQ R = -3,
  #   ssw = (1 + 1) + (1 + 1) = 4,
  #   rss0 = sst = ssw + nQ R^2 = 4 + 9 = 13  (grand mean 3.5: 2 * 2.5^2 + 2 * 0.5^2),
  #   G = 1 + g J nQ = 2  (J = 1 for K = 2),
  #   g b G^{-1} J b = 9/2.
  # sigma unknown:
  #   E = G^{-1/2} * (rss0 / (rss0 - 9/2))^{(n-1)/2} = (13/8.5)^{3/2} / sqrt(2)
  #     = (26/17)^{3/2} / sqrt(2) = 1.337432...
  # sigma = 2 known:
  #   E = G^{-1/2} * exp(1/(2 sigma^2) * 9/2) = exp(9/16) / sqrt(2)
  dat <- data.frame(y=c(1, 4, 3, 6), group=factor(c("a", "b", "a", "b")))
  designObj <- designSaviAnova(deltaMin=1, K=2)

  expect_equal(designObj$parameter, c("g"=1))

  res <- saviAnovaOne(y ~ group, data=dat, designObj=designObj)

  expect_s3_class(res, "saviTest")
  expect_equal(res$eValue, (26/17)^(3/2)/sqrt(2))
  expect_equal(res$n, c("n1"=2, "n2"=2))
  expect_equal(unname(res$estimate), c(2, 5))

  resSigma <- saviAnovaOne(y ~ group, data=dat, designObj=designObj, sigma=2)
  expect_equal(resSigma$eValue, exp(9/16)/sqrt(2))

  # Summary statistics version
  expect_equal(as.numeric(saviAnovaStat(sumX=c(4, 10), n=c(2, 2), sumSquares=c(10, 52),
                                    parameter=1)$eValue),
               (26/17)^(3/2)/sqrt(2))

  # Two-sample t-test: s_p^2 = ssw/2 = 2, nEff = 1, t = -3/sqrt(2)
  expect_equal(res$eValue,
               saviTTestStat(t=-3/sqrt(2), n1=2, n2=2, parameter=1,
                             eType="eGauss", nuMin=1)$eValue)
})

test_that("Two groups: the sequence of e-values matches the hand computation", {
  # Observations in order: 1 (a), 4 (b), 3 (a), 6 (b), with g = 1.
  # n = 1: trivial filtration, E = 1.
  # n = 2: nQ = 1/2, R = -3, rss0 = 2 * 1.5^2 = 9/2, b^2 = 9/4, G = 3/2,
  #        g b^2 / G = 3/2, E = (3/2)^{-1/2} * ((9/2)/3)^{1/2} = 1:
  #        a single scaled difference carries no information.
  # n = 3: data 1, 3 (a, mean 2) and 4 (b). nQ = 2 * 1 / 3 = 2/3, R = -2,
  #        b = -4/3, grand mean 8/3, rss0 = (25 + 16 + 1)/9 = 14/3,
  #        G = 5/3, g b^2 / G = (16/9)/(5/3) = 16/15,
  #        E = (5/3)^{-1/2} * ((14/3)/(14/3 - 16/15))^{(3-1)/2}
  #          = sqrt(3/5) * 70/54 = sqrt(3/5) * 35/27 = 1.004107...
  # n = 4: see the previous test.
  dat <- data.frame(y=c(1, 4, 3, 6), group=factor(c("a", "b", "a", "b")))
  designObj <- designSaviAnova(deltaMin=1, K=2)

  res <- saviAnovaOne(y ~ group, data=dat, designObj=designObj, sequential=TRUE)

  expect_equal(res$n1Vec, 1:4)
  expect_equal(res$eValueVec,
               c(1, 1, sqrt(3/5)*35/27, (26/17)^(3/2)/sqrt(2)))
  expect_equal(res$fpt, Inf)

  resNoSeq <- saviAnovaOne(y ~ group, data=dat, designObj=designObj, sequential=FALSE)
  expect_null(resNoSeq$eValueVec)
  expect_equal(resNoSeq$eValue, res$eValue)
})

test_that("Three balanced groups: the anova e-value matches the hand computation", {
  # Groups a: 0, 2 (mean 1), b: 2, 4 (mean 3), c: 5, 7 (mean 6). g = 1.
  # Balanced with n = 6 and K = 3:
  #   nQ = [4/3, -2/3; -2/3, 4/3],  J = [1, 1/2; 1/2, 1],
  #   J nQ = n/(2K) * I = I,  G = I + g J nQ = 2 I,  |G|^{-1/2} = 1/2.
  # Grand mean 20/6 = 10/3, and b_k = n_k (mean_k - grand mean):
  #   b = (2 * (3 - 10/3), 2 * (6 - 10/3)) = (-2/3, 16/3),
  #   b' J b = 4/9 + 256/9 - 32/9 = 76/3,
  #   g b' G^{-1} J b = 1/2 * 76/3 = 38/3.
  # ssw = 2 + 2 + 2 = 6, ssb = 2 * (49 + 1 + 64)/9 = 76/3, rss0 = 94/3.
  # sigma unknown:
  #   E = 1/2 * ((94/3)/(94/3 - 38/3))^{(6-1)/2} = 1/2 * (47/28)^{5/2} = 1.825238...
  # sigma = 2 known:
  #   E = 1/2 * exp(1/(2 * 4) * 38/3) = 1/2 * exp(19/12)
  dat <- data.frame(y=c(0, 2, 2, 4, 5, 7),
                    group=factor(rep(c("a", "b", "c"), each=2)))
  designObj <- designSaviAnova(deltaMin=sqrt(3/2), K=3, deltaMinRule="oneGroup")

  res <- saviAnovaOne(y ~ group, data=dat, designObj=designObj)
  expect_equal(res$eValue, 1/2*(47/28)^(5/2))
  expect_equal(unname(res$estimate), c(1, 3, 6))

  resSigma <- saviAnovaOne(y ~ group, data=dat, designObj=designObj, sigma=2)
  expect_equal(resSigma$eValue, 1/2*exp(19/12))

  # Summary statistics version
  expect_equal(as.numeric(saviAnovaStat(sumX=c(2, 6, 12), n=c(2, 2, 2),
                                    sumSquares=c(4, 20, 74), parameter=1)$eValue),
               1/2*(47/28)^(5/2))

  # Labelling invariance: any group can be the reference
  datRelabelled <- dat
  datRelabelled$group <- factor(dat$group, levels=c("c", "a", "b"))
  expect_equal(saviAnovaOne(y ~ group, data=datRelabelled, designObj=designObj)$eValue,
               res$eValue)

  # An arm that is not yet observed does not change the e-value
  datExtraArm <- dat
  datExtraArm$group <- factor(dat$group, levels=c("a", "b", "c", "d"))
  expect_equal(suppressWarnings(
    saviAnovaOne(y ~ group, data=datExtraArm, designObj=designObj))$eValue,
    res$eValue)
})

test_that("Two groups and one covariate: the ancova e-value matches the hand computation", {
  # y = (1, 3, 4, 7), group = (a, a, b, b), covariate z = (-1, 1, -1, 1), g = 1.
  # z is centred and orthogonal to the group indicator, so the regression of
  # y on (1, z) has intercept mean(y) = 15/4 and slope sum(z y)/4 = 5/4:
  #   M y = y - 15/4 - 5/4 z = (-3/2, -2, 3/2, 2),  rss0 = 9/4 + 4 + 9/4 + 4 = 25/2,
  #   L = (0, 0, 1, 1),  M L = (-1/2, -1/2, 1/2, 1/2),  nQ^Z = L' M L = 1,
  #   b = L' M y = 3/2 + 2 = 7/2,
  #   G = 1 + g nQ^Z = 2,  g b^2 / G = 49/8.
  # sigma unknown, p = 1:
  #   E = 2^{-1/2} * ((25/2)/(25/2 - 49/8))^{(4-1-1)/2} = (100/51)/sqrt(2) = 1.386484...
  # sigma = 2 known:
  #   E = 2^{-1/2} * exp(1/(2 * 4) * 49/8) = exp(49/64)/sqrt(2)
  # Adjusted mean difference b minus a: b / nQ^Z = 7/2.
  dat <- data.frame(y=c(1, 3, 4, 7), group=factor(c("a", "a", "b", "b")),
                    z=c(-1, 1, -1, 1))
  designObj <- designSaviAncova(deltaMin=1, K=2, p=1)

  projStats <- computeAncovaProjections(dat$y, dat$group, cbind(1, dat$z))
  expect_equal(projStats$rss0, 25/2)
  expect_equal(projStats$nQZ, matrix(1))
  expect_equal(projStats$nQRZ, 7/2)
  expect_equal(projStats$p, 1)

  expect_equal(saviAncovaStat(rss0=25/2, nQZ=1, nQRZ=7/2, n=4, p=1,
                              parameter=1)$eValue,
               (100/51)/sqrt(2))

  res <- saviAncovaOne(y ~ group + z, data=dat, designObj=designObj)

  expect_s3_class(res, "saviTest")
  expect_equal(res$eValue, (100/51)/sqrt(2))
  expect_equal(unname(res$estimate), 7/2)
  expect_equal(res$p, 1)

  resSigma <- saviAncovaOne(y ~ group + z, data=dat, designObj=designObj, sigma=2)
  expect_equal(resSigma$eValue, exp(49/64)/sqrt(2))

  # The grouping factor does not need to be the first term
  expect_equal(saviAncovaOne(y ~ z + group, data=dat, designObj=designObj,
                              group="group")$eValue,
               res$eValue)

  # Sequential: trivial for n <= p + 1 = 2. At n = 3 = p + 2 the model with
  # the constant, z = (-1, 1, -1) and the indicator L = (0, 0, 1) has three
  # free coefficients for three observations and fits perfectly. Hence, the
  # residual sum of squares of the full model is zero, so rss0 = b^2 / nQ^Z, and
  #   rss0 / (rss0 - g b^2 / G) = (1/nQ^Z) / (1/nQ^Z - g/(1 + g nQ^Z)) = 1 + g nQ^Z = G,
  #   E = G^{-1/2} * G^{(3-1-1)/2} = 1:
  # a single scaled residual carries no information.
  expect_equal(res$eValueVec, c(1, 1, 1, (100/51)/sqrt(2)))
})

test_that("Without covariates the ancova is the anova", {
  dat <- data.frame(y=c(0, 2, 2, 4, 5, 7),
                    group=factor(rep(c("a", "b", "c"), each=2)))
  designObj <- designSaviAnova(deltaMin=sqrt(3/2), K=3, deltaMinRule="oneGroup")

  expect_equal(saviAncovaOne(y ~ group, data=dat, designObj=designObj)$eValue,
               1/2*(47/28)^(5/2))

  # n < p + 2: the filtration is trivial
  expect_equal(saviAncovaStat(rss0=1, nQZ=1, nQRZ=1, n=2, p=1, parameter=1)$eValue, 1)
})

test_that("Without a designObj a pilot test is run", {
  dat <- data.frame(y=c(0, 2, 2, 4, 5, 7),
                    group=factor(rep(c("a", "b", "c"), each=2)))

  expect_warning(res <- saviAnovaOne(y ~ group, data=dat), "No designObj given")

  # Default: any two groups differ at least 1/2 (worst case), so
  # g = 1/4/(K-1) = 1/8
  expect_true(res$designObj$pilot)
  expect_equal(res$designObj$parameter, c("g"=1/8))

  # Balanced K = 3, n = 6 with g = 1/8: G = (1 + g) I = 9/8 I, |G|^{-1/2} = 8/9,
  # g b' G^{-1} J b = 1/8 * 8/9 * 76/3 = 76/27, rss0 = 94/3 = 846/27,
  # E = 8/9 * (846/770)^{5/2} = 8/9 * (423/385)^{5/2}
  expect_equal(res$eValue, 8/9*(423/385)^(5/2))

  expect_warning(resZ <- saviAncovaOne(y ~ group, data=dat), "No designObj given")
  expect_true(resZ$designObj$pilot)
  expect_equal(resZ$eValue, res$eValue)
})

test_that("The savi ancova controls the type I error in simulations", {
  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1, deltaMinRule="oneGroup")

  nSim <- 1000

  set.seed(1)
  eValues <- replicate(n=nSim, expr={
    dat <- data.frame(group=factor(rep(c("a", "b", "c"), each=10)),
                      z=rnorm(30))
    dat$y <- 120 + 5*dat$z + rnorm(30, sd=15)
    saviAncovaOne(y ~ group + z, data=dat, designObj=designObj,
                   sequential=FALSE)$eValue}
  )

  expect_equal("object"=sum(eValues > 20), "expected"=0)
  expect_equal("object"=sum(eValues > 1), "expected"=279)
  expect_equal("object"=round(max(eValues), 3), "expected"=9.208)
})
