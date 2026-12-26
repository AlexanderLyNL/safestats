# Unit tests for saviNma() and generateNmaData()
#
# Hand computed example: one study with the arms A, B, C, estimates
# (0, 3, 0), all variances 1, g = 1 and sigma = 1. A single deltaMin gives
# g = 2/K*deltaMin^2, so that deltaMin = sqrt(K/2) gives g = 1.
#
#   Centring at the mean 1 gives the score b = (3-1, 0-1) = (2, -1) for B, C.
#   P = [2/3, -1/3; -1/3, 2/3] and J = [1, 1/2; 1/2, 1], so J P = I/2,
#   G = I + J P = (3/2) I and |G|^(-1/2) = 2/3.
#   b' J b = 4 + 1 - 2 = 3, so the exponent is b'G^(-1)Jb/2 = (2/3)*3/2 = 1.
#
#   e = (2/3)*exp(1)

test_that("saviNma: hand computed three-arm study", {
  designObj <- designSaviAnova(deltaMin=sqrt(3/2), K=3, sigmaKnown=TRUE, deltaMinRule="oneGroup")

  res <- saviNma(yi=c(0, 3, 0), vi=c(1, 1, 1), treat=c("A", "B", "C"),
                 study=rep("s", 3), designObj=designObj)

  expect_equal(unname(designObj$parameter), 1)
  expect_equal(exp(res$logMetaE), (2/3)*exp(1))
  expect_equal(res$precision, matrix(c(2, -1, -1, 2)/3, 2), ignore_attr=TRUE)
  expect_equal(unname(res$score), c(2, -1))
  expect_equal(res$estimates$estimate, c(3, 0))
  expect_equal(res$studies$nArms, 3L)

  # The reference treatment does not matter
  for (reference in c("B", "C")) {
    resRef <- saviNma(yi=c(0, 3, 0), vi=c(1, 1, 1), treat=c("A", "B", "C"),
                      study=rep("s", 3), designObj=designObj,
                      reference=reference)
    expect_equal(resRef$logMetaE, res$logMetaE)
    expect_equal(resRef$settings$reference, reference)
  }

  # A treatment that the study does not have does not change its e-value.
  # The second study, A against D with difference 0 and variance 2, has
  # e = (1 + g/2)^(-1/2)
  designObj4 <- designSaviAnova(deltaMin=sqrt(2), K=4, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  res4 <- saviNma(yi=c(0, 3, 0, 1, 1), vi=rep(1, 5),
                  treat=c("A", "B", "C", "A", "D"),
                  study=c("s", "s", "s", "t", "t"), designObj=designObj4,
                  method="product")

  expect_equal(res4$studies$eValue, c((2/3)*exp(1), 1/sqrt(3/2)))
  expect_equal(exp(res4$logMetaE), (2/3)*exp(1)/sqrt(3/2))
})

test_that("saviNma: two treatments give the common-effect e-value of saviMa", {
  yi <- c(0.25, 0.42, 0.02)
  vi <- c(0.020, 0.030, 0.025)

  designZ <- designSaviZ(meanDiffMin=0.3, testType="twoSample", eType="eGauss")
  designObj <- designSaviAnova(deltaMin=0.3, K=2, sigmaKnown=TRUE)

  resNma <- saviNma(yi=yi, vi=vi, treat1=rep("B", 3), treat2=rep("A", 3),
                    designObj=designObj)
  resMa <- saviMa(yi=yi, vi=vi, designObj=designZ, method="FE")

  expect_equal(resNma$logMetaE, resMa$logMetaE)
  expect_equal(resNma$studies$logMetaE, resMa$studies$logMetaE)
  expect_equal(unname(unlist(resNma$pairwise[1, c("estimate", "se")])),
               unname(resMa$estimate))
  expect_equal(unname(unlist(resNma$pairwise[1, c("ciLower", "ciUpper")])),
               resMa$confSeq)

  resProduct <- saviNma(yi=yi, vi=vi, treat1=rep("B", 3), treat2=rep("A", 3),
                        designObj=designObj, method="product")
  expect_equal(resProduct$logMetaE, saviMa(yi=yi, vi=vi, designObj=designZ)$logMetaE)

  # Hand computed: difference 2 with variance 1 and g = 1: exp(1)/sqrt(2)
  designOne <- designSaviAnova(deltaMin=1, K=2, sigmaKnown=TRUE)
  expect_equal(exp(saviNma(yi=2, vi=1, treat1="B", treat2="A",
                           designObj=designOne)$logMetaE), exp(1)/sqrt(2))

  # The same study in the arm-based format: two arms with variance 1/2
  resArm <- saviNma(yi=c(2, 0), vi=c(1/2, 1/2), treat=c("B", "A"),
                    study=c("s", "s"), designObj=designOne)
  expect_equal(exp(resArm$logMetaE), exp(1)/sqrt(2))
  expect_equal(resArm$studies$nEff, 1)

  # The sign of a difference follows treat1 minus treat2
  resSwap <- saviNma(yi=-yi, vi=vi, treat1=rep("A", 3), treat2=rep("B", 3),
                     designObj=designObj)
  expect_equal(resSwap$logMetaE, resNma$logMetaE)
  expect_equal(resSwap$pairwise$estimate, resNma$pairwise$estimate)
})

test_that("saviNma: network estimates, indirect comparisons and methods", {
  dat <- data.frame(
    study=c("S1", "S1", "S2", "S2", "S3", "S3", "S4", "S4", "S4"),
    treat=c("A", "B", "A", "C", "B", "C", "A", "B", "C"),
    yi=c(0.10, 0.45, -0.05, 0.50, 0.30, 0.55, 0.00, 0.25, 0.60),
    vi=c(0.02, 0.03, 0.02, 0.04, 0.025, 0.02, 0.03, 0.02, 0.05))

  designObj <- designSaviAnova(deltaMin=0.3, K=3, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  res <- saviNma(yi, vi, treat=treat, study=study, data=dat, designObj=designObj)

  expect_s3_class(res, c("saviNma", "saviMa"), exact=TRUE)
  expect_equal(res$settings$treatments, c("A", "B", "C"))
  expect_true(res$settings$connected)
  expect_true(all(res$pairwise$direct))

  # The estimates are those of weighted least squares with a level per study
  fit <- lm(yi ~ 0 + study + treat, data=dat, weights=1/vi)
  expect_equal(res$estimates$estimate, unname(coef(fit)[c("treatB", "treatC")]))
  expect_equal(res$estimates$se,
               unname(sqrt(diag(vcov(fit))[c("treatB", "treatC")])/summary(fit)$sigma))

  # C - B is the difference of the two effects relative to A
  expect_equal(res$pairwise["C - B", "estimate"],
               res$estimates$estimate[2]-res$estimates$estimate[1])
  expect_true(all(res$pairwise$ciLower < res$pairwise$estimate &
                    res$pairwise$estimate < res$pairwise$ciUpper))

  # A constant added to all arms of a study, its level, changes nothing
  dat2 <- dat
  dat2$yi[dat2$study=="S2"] <- dat2$yi[dat2$study=="S2"]+10
  expect_equal(saviNma(data=dat2, designObj=designObj)$logMetaE, res$logMetaE)

  # The order of the studies changes the path, not the end
  resRev <- saviNma(data=dat[nrow(dat):1, ], designObj=designObj)
  expect_equal(resRev$logMetaE, res$logMetaE)
  expect_equal(resRev$pairwise[rownames(res$pairwise), "estimate"],
               res$pairwise$estimate)

  # Product: the product of the study e-values
  resProduct <- saviNma(data=dat, designObj=designObj, method="product")
  expect_equal(resProduct$logMetaE, sum(log(resProduct$studies$eValue)))
  expect_equal(resProduct$studies$eValue, res$studies$eValue)
  expect_equal(saviNma(data=dat, designObj=designObj, method="FE")$logMetaE,
               res$logMetaE)

  # Without a direct comparison of A and C the estimate is still available
  datIndirect <- dat[dat$study %in% c("S1", "S3"), ]
  resIndirect <- saviNma(data=datIndirect, designObj=designObj)

  expect_false(resIndirect$pairwise["C - A", "direct"])
  expect_equal(resIndirect$pairwise["C - A", "estimate"],
               (0.45-0.10)+(0.55-0.30))
  expect_equal(resIndirect$pairwise["C - A", "se"],
               sqrt(0.02+0.03+0.025+0.02))

  # A network in two parts has an e-value, but no estimates
  designObj4 <- designSaviAnova(deltaMin=0.3, K=4, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  resSplit <- saviNma(yi=c(0.4, 0.3), vi=c(0.02, 0.02), treat1=c("B", "D"),
                      treat2=c("A", "C"), designObj=designObj4)

  expect_false(resSplit$settings$connected)
  expect_null(resSplit$estimates)
  expect_true(is.finite(resSplit$logMetaE))
  expect_output(print(resSplit), "not connected")
})

test_that("saviNma: input checks", {
  designObj <- designSaviAnova(deltaMin=0.3, K=3, sigmaKnown=TRUE, deltaMinRule="oneGroup")

  expect_error(saviNma(yi=1, vi=1, treat1="A", treat2="B"), "designObj")
  expect_error(saviNma(yi=c(1, 2), vi=c(1, 1), designObj=designObj),
               "treat and study")
  expect_error(saviNma(yi=c(1, 2), vi=c(1, 1), treat=c("A", "B"),
                       treat1=c("A", "B"), treat2=c("B", "C"),
                       designObj=designObj), "either treat")
  expect_error(saviNma(yi=c(1, 2), vi=c(1, 1), treat1=c("A", "B"),
                       treat2=c("B", "C"), study=c("s", "s"),
                       designObj=designObj), "one row per study")
  expect_error(saviNma(yi=c(1, 1), vi=c(1, 1), treat1=c("A", "B"),
                       treat2=c("A", "C"), designObj=designObj), "with itself")
  expect_error(saviNma(yi=1, vi=1, treat1="A", treat2="A", designObj=designObj),
               "two treatments") |> suppressWarnings()
  expect_error(saviNma(yi=c(1, 2, 3), vi=c(1, 1, 1), treat=c("A", "A", "B"),
                       study=rep("s", 3), designObj=designObj), "same treatment") |>
    suppressWarnings()
  expect_error(saviNma(yi=c(1, 2, 3), vi=c(1, 1, 1), treat=c("A", "B", "C"),
                       study=c("s", "s", "t"), designObj=designObj), "one arm")
  expect_warning(saviNma(yi=c(1, 2), vi=c(1, 1), treat=c("A", "B"),
                         study=c("s", "s"), designObj=designObj), "3 groups")
  expect_warning(saviNma(yi=c(0.2, NA, 0.4), vi=rep(0.02, 3),
                         treat1=c("B", "C", "C"), treat2=c("A", "A", "B"),
                         designObj=designObj), "1 rows")
})

test_that("generateNmaData: format and use in saviNma", {
  effects <- c(A=0, B=0.3, C=0.5)
  dat <- generateNmaData(effects=effects, n=50, seed=1)

  expect_equal(names(dat), c("study", "treat", "yi", "vi", "ni"))
  expect_equal(nrow(dat), 6)
  expect_equal(dat$vi, rep(1/50, 6))
  expect_equal(dat, generateNmaData(effects=effects, n=50, seed=1))

  designs <- list(c("A", "B", "C"), c("A", "B"))
  dat2 <- generateNmaData(effects=effects, studyDesigns=designs, n=c(20, 80),
                          sigma=2, seed=1)

  expect_equal(dat2$treat, c("A", "B", "C", "A", "B"))
  expect_equal(dat2$vi, c(rep(4/20, 3), rep(4/80, 2)))
  expect_error(generateNmaData(effects=c(0, 0.3)), "named")
  expect_error(generateNmaData(effects=effects, studyDesigns=list(c("A", "D"))),
               "not in effects")

  designObj <- designSaviAnova(deltaMin=0.3, K=3, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  res <- saviNma(data=dat, designObj=designObj)

  expect_equal(nrow(res$studies), 3)
  expect_equal(res$studies$nSamples, c(100, 100, 100))
  expect_output(print(res), "Savi Network Meta-Analysis")
  expect_output(print(res), "meta e-value")

  pdf(NULL)
  on.exit(dev.off())
  expect_null(plot(res))
})

test_that("saviNma: product versus common-effect for a repeated comparison", {
  designObj <- designSaviAnova(deltaMin=1, K=2, sigmaKnown=TRUE)

  metaE <- function(yi, method) {
    exp(saviNma(yi=yi, vi=c(1, 1), treat1=c("B", "B"), treat2=c("A", "A"),
                designObj=designObj, method=method)$logMetaE)
  }

  # Product: exp((z1^2 + z2^2)/4)/2, which does not see the signs
  expect_equal(metaE(c(2, 2), "product"), exp(2)/2)
  expect_equal(metaE(c(2, -2), "product"), exp(2)/2)

  # Common-effect: exp((z1 + z2)^2/6)/sqrt(3)
  expect_equal(metaE(c(2, 2), "CE"), exp(8/3)/sqrt(3))
  expect_equal(metaE(c(2, -2), "CE"), 1/sqrt(3))
})

test_that("saviNma: one study with all arms is the anova with known sigma", {
  # Gaussian mixture e-value of the one-way anova with known sigma = 1:
  # |I + g J N|^(-1/2) exp( g/2 R' N (I + g J N)^(-1) J N R ), N = n Q
  nk <- c(4, 7, 5, 9)
  groupMeans <- c(0.3, -0.2, 0.9, 0.1)
  K <- length(nk)
  g <- 2/K*0.4^2

  n <- sum(nk)
  q <- nk[-1]/n
  N <- n*(diag(q) - tcrossprod(q))
  J <- (diag(K-1) + 1)/2
  R <- groupMeans[1] - groupMeans[-1]
  G <- diag(K-1) + g*J %*% N

  expected <- det(G)^(-1/2) *
    exp(g/2 * drop(t(R) %*% N %*% solve(G, J %*% N %*% R)))

  designObj <- designSaviAnova(deltaMin=0.4, K=K, sigmaKnown=TRUE, deltaMinRule="oneGroup")
  res <- saviNma(yi=groupMeans, vi=1/nk, treat=LETTERS[1:K],
                 study=rep("s", K), designObj=designObj)

  expect_equal(unname(designObj$parameter), g)
  expect_equal(exp(res$logMetaE), expected)
})
