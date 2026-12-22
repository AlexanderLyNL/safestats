rmsPairwise <- function(standardisedMeans) sqrt(mean(stats::dist(standardisedMeans)^2))

test_that("the effect follows the rules of the design", {
  for (K in c(2, 3, 5)) {
    for (rule in c("oneGroup", "leastFavourable")) {
      dat <- generateAnovaData(n=5, K=K, deltaTrue=0.6, deltaMinRule=rule, seed=1)
      designObj <- designSaviAnova(deltaMin=0.6, K=K, deltaMinRule=rule)
      truth <- attr(dat, "truth")

      expect_equal(rmsPairwise(truth$standardisedMeans), unname(designObj$esMin))
      expect_equal(max(truth$standardisedMeans) - min(truth$standardisedMeans), 0.6)
    }
  }

  # A vector as deltaMin: (mu_1 - mu_k)/sigma
  dat <- generateAnovaData(n=5, deltaTrue=c(-0.5, -1), sigma=2, baseLineMean=10, seed=1)
  truth <- attr(dat, "truth")
  expect_equal(unname(truth$groupMeans), c(10, 11, 12))
  expect_equal(rmsPairwise(truth$standardisedMeans),
               unname(designSaviAnova(deltaMin=c(-0.5, -1))$esMin))

  # Given means, with names
  dat <- generateAnovaData(n=4, groupMeans=c(a=1, b=3), sigma=2, seed=1)
  expect_equal(levels(dat$group), c("a", "b"))
  expect_equal(unname(attr(dat, "truth")$standardisedMeans), c(0, 1))

  # The null
  expect_equal(unname(attr(generateAnovaData(n=4, K=3, deltaTrue=0), "truth")$groupMeans), rep(0, 3))

  expect_error(generateAnovaData(n=5, K=3), "either deltaTrue or groupMeans")
  expect_error(generateAnovaData(n=5, K=3, deltaTrue=0.5, groupMeans=1:3), "either")
  expect_error(generateAnovaData(n=5, deltaTrue=0.5), "number of groups K")
  expect_error(generateAnovaData(n=c(5, 5), K=3, deltaTrue=0.5), "length K")
})

test_that("the data have the stated means, variance and covariates", {
  dat <- generateAncovaData(n=c(20000, 10000, 10000), groupMeans=c(1, 2, 4),
                            sigma=1.5, nCovariates=2, covariateSlope=c(0.5, -1),
                            covariateCor=0.4, seed=11)
  expect_equal(names(dat), c("outcome", "group", "covariate1", "covariate2"))
  expect_equal(as.vector(table(dat$group)), c(20000, 10000, 10000))

  fit <- stats::lm(outcome ~ group + covariate1 + covariate2, dat)
  expect_equal(unname(stats::coef(fit)), c(1, 1, 3, 0.75, -1.5), tolerance=0.03)
  expect_equal(stats::sigma(fit), 1.5, tolerance=0.02)
  expect_equal(stats::cor(dat$covariate1, dat$covariate2), 0.4, tolerance=0.02)
  expect_equal(stats::sd(dat$covariate1), 1, tolerance=0.02)

  # Independent by default
  dat <- generateAncovaData(n=20000, K=2, deltaTrue=0, nCovariates=2, seed=12)
  expect_lt(abs(stats::cor(dat$covariate1, dat$covariate2)), 0.02)

  corMat <- matrix(c(1, 0.8, 0.8, 1), 2)
  dat <- generateAncovaData(n=20000, K=2, deltaTrue=0, nCovariates=2, covariateCor=corMat, seed=13)
  expect_equal(stats::cor(dat$covariate1, dat$covariate2), 0.8, tolerance=0.02)

  expect_error(generateAncovaData(n=5, K=2, deltaTrue=0, nCovariates=3, covariateCor=-0.9),
               "positive definite")
  expect_error(generateAncovaData(n=5, K=2, deltaTrue=0, nCovariates=2, covariateSlope=1:3),
               "one per covariate")

  # One covariate by default for the ancova, none for the anova
  expect_true("covariate1" %in% names(generateAncovaData(n=5, K=2, deltaTrue=0)))
  expect_equal(names(generateAnovaData(n=5, K=2, deltaTrue=0)), c("outcome", "group"))
})

test_that("the allocations order the groups as stated", {
  sorted <- generateAnovaData(n=c(3, 2, 4), deltaTrue=c(0, 0), allocation="sorted")
  expect_equal(as.integer(sorted$group), rep(1:3, times=c(3, 2, 4)))

  random <- generateAnovaData(n=c(30, 20, 40), deltaTrue=c(0, 0), seed=1)
  expect_equal(as.vector(table(random$group)), c(30, 20, 40))
  expect_false(identical(as.integer(random$group), rep(1:3, times=c(30, 20, 40))))

  block <- generateAnovaData(n=25, K=4, deltaTrue=0, allocation="block", seed=2)
  blocks <- matrix(as.integer(block$group), nrow=4)
  expect_true(all(apply(blocks, 2, function(b) identical(sort(b), 1:4))))
  expect_gt(length(unique(apply(blocks, 2, paste, collapse=""))), 5)
  expect_error(generateAnovaData(n=c(2, 3), deltaTrue=0, allocation="block"), "equal group sizes")

  simple <- generateAnovaData(n=c(3000, 1000), deltaTrue=0, allocation="simple", seed=3)
  expect_equal(nrow(simple), 4000)
  expect_equal(mean(simple$group=="group1"), 0.75, tolerance=0.03)
  expect_false(sum(simple$group=="group1")==3000)

  # All levels from the start
  expect_equal(nlevels(generateAnovaData(n=1, K=5, deltaTrue=0)$group), 5)
})

test_that("many data sets are arrays that convert to data frames", {
  sims <- generateAncovaData(n=c(6, 4, 5), groupMeans=c(a=0, b=1, c=2),
                             nCovariates=2, nSim=7, seed=4)
  expect_s3_class(sims, "saviSimData")
  expect_equal(dim(sims$outcome), c(7, 15))
  expect_equal(dim(sims$group), c(7, 15))
  expect_equal(dim(sims$covariates), c(7, 15, 2))
  expect_true(all(apply(sims$group, 1, function(g) identical(as.vector(table(g)), c(6L, 4L, 5L)))))

  dat3 <- as.data.frame(sims, sim=3)
  expect_s3_class(dat3, "data.frame")
  expect_equal(dat3$outcome, sims$outcome[3, ])
  expect_equal(as.integer(dat3$group), sims$group[3, ])
  expect_equal(levels(dat3$group), c("a", "b", "c"))
  expect_equal(dat3$covariate2, sims$covariates[3, , 2])

  simList <- as.list(sims)
  expect_length(simList, 7)
  expect_equal(simList[[3]], dat3)
  expect_error(as.data.frame(sims, sim=8), "between 1 and 7")
  expect_output(print(sims), "7 simulated data sets for the one-way ancova")

  # The rows of different data sets differ, and block allocation works for
  # many data sets too
  expect_false(identical(sims$outcome[1, ], sims$outcome[2, ]))
  blockSims <- generateAnovaData(n=5, K=3, deltaTrue=0, allocation="block", nSim=4, seed=5)
  expect_true(all(apply(blockSims$group, 1, function(g)
    all(apply(matrix(g, nrow=3), 2, function(b) identical(sort(b), 1:3))))))
})

test_that("the seed makes the data reproducible and leaves the session alone", {
  set.seed(99)
  first <- generateAnovaData(n=5, K=3, deltaTrue=0.5, seed=1)
  afterwards <- stats::runif(1)

  set.seed(99)
  expect_equal(stats::runif(1), afterwards)
  expect_equal(generateAnovaData(n=5, K=3, deltaTrue=0.5, seed=1), first)
  expect_false(identical(generateAnovaData(n=5, K=3, deltaTrue=0.5, seed=2), first))
})

test_that("the data run through the tests", {
  dat <- generateAncovaData(n=30, K=3, deltaTrue=1, seed=6)
  res <- saviAncovaOne(outcome ~ group + covariate1, data=dat,
                       designObj=designSaviAncova(deltaMin=1, K=3, p=1))
  expect_gt(res$eValue, 1)

  res <- saviAnovaOne(data=generateAnovaData(n=30, K=3, deltaTrue=1, seed=6),
                      outcome="outcome", group="group",
                      designObj=designSaviAnova(deltaMin=1, K=3))
  expect_gt(res$eValue, 1)
})
