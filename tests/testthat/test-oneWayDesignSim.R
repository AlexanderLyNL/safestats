test_that("stacks of small systems are solved", {
  set.seed(1)
  A <- array(0, dim=c(5, 3, 3)); b <- matrix(rnorm(15), 5)
  for (i in 1:5) A[i, , ] <- crossprod(matrix(rnorm(12), 4)) + diag(3)
  res <- safestats:::solveSymmetricStack(A, b)

  for (i in 1:5) {
    expect_equal(res$x[i, ], solve(A[i, , ], b[i, ]))
    expect_equal(res$logDet[i], as.numeric(determinant(A[i, , ])$modulus))
  }
  expect_true(all(res$ok))

  A[2, , ] <- matrix(1, 3, 3)
  expect_equal(safestats:::solveSymmetricStack(A, b)$ok, c(TRUE, FALSE, TRUE, TRUE, TRUE))
})

test_that("the vectorised e-values equal those of the tests", {
  for (cfg in list(list(K=3, p=0, known=FALSE), list(K=4, p=2, known=FALSE),
                   list(K=3, p=1, known=TRUE), list(K=2, p=3, known=FALSE))) {
    sims <- generateAnovaData(n=12, K=cfg$K, deltaTrue=0.7, nCovariates=cfg$p,
                              covariateCor=0.3, baseLineMean=5,
                              sigma=if (cfg$known) 1 else 2, nSim=3, seed=cfg$K+cfg$p)
    designObj <- if (cfg$p==0) designSaviAnova(deltaMin=0.7, K=cfg$K, sigmaKnown=cfg$known)
    else designSaviAncova(deltaMin=0.7, K=cfg$K, p=cfg$p, sigmaKnown=cfg$known)
    sigma <- if (cfg$known) 1

    paths <- computeOneWayLogEPaths(sims, designObj, sigma=sigma)

    for (i in 1:3) {
      dat <- as.data.frame(sims, sim=i)
      fml <- stats::reformulate(c("group", grep("covariate", names(dat), value=TRUE)), "outcome")
      res <- suppressWarnings(
        if (cfg$p==0) saviAnovaOne(fml, data=dat, designObj=designObj, sigma=sigma, sequential=TRUE)
        else saviAncovaOne(fml, data=dat, designObj=designObj, sigma=sigma, sequential=TRUE))
      expect_equal(paths[i, ], log(res$eValueVec), tolerance=1e-9)
    }

    # A data frame gives the same as the first data set
    expect_equal(computeOneWayLogEPaths(as.data.frame(sims, sim=1), designObj, sigma=sigma)[1, ],
                 paths[1, ])
  }
})

test_that("the e-value of the ancova does not depend on the slopes or on a linear map of the covariates", {
  sims <- generateAncovaData(n=15, K=3, deltaTrue=0.7, nCovariates=2,
                             covariateSlope=0, nSim=3, seed=5)
  paths <- computeOneWayLogEPaths(sims, 0.3)

  shifted <- sims
  shifted$outcome <- 7 + sims$outcome + 2*sims$covariates[, , 1] - 3*sims$covariates[, , 2]
  expect_equal(computeOneWayLogEPaths(shifted, 0.3), paths, tolerance=1e-8)

  mixed <- sims
  mixed$covariates[, , 1] <- sims$covariates[, , 1] + 0.8*sims$covariates[, , 2]
  mixed$covariates[, , 2] <- 2*sims$covariates[, , 2] - 0.5*sims$covariates[, , 1] + 1
  expect_equal(computeOneWayLogEPaths(mixed, 0.3), paths, tolerance=1e-8)
})

test_that("the stopping times are the first crossings of the paths", {
  res <- sampleStoppingTimesSaviAncova(deltaTrue=0.8, K=3, p=1, nMax=150, nSim=60,
                                       seed=1, pb=FALSE)
  stopped <- as.numeric(res$breakVector)==0

  expect_true(any(stopped) && any(!stopped) || all(stopped))
  expect_equal(dim(res$samplePaths), c(60, 150))

  for (i in which(stopped)) {
    path <- res$samplePaths[i, ]
    expect_equal(which(path >= 20)[1], res$stoppingTimes[i])
    expect_true(all(is.na(path[-seq_len(res$stoppingTimes[i])])))
    expect_equal(path[res$stoppingTimes[i]], res$eValuesStopped[i])
  }

  expect_equal(rowSums(res$groupCountsStopped)[stopped], res$stoppingTimes[stopped])
  expect_true(all(res$stoppingTimes[!stopped]==150))
  expect_true(all(is.na(res$groupCountsStopped[!stopped, 1])))

  # Reproducible, and the session is left alone
  set.seed(3); again <- sampleStoppingTimesSaviAncova(deltaTrue=0.8, K=3, p=1, nMax=150,
                                                      nSim=60, seed=1, pb=FALSE)
  afterwards <- stats::runif(1); set.seed(3)
  expect_equal(stats::runif(1), afterwards)
  expect_equal(again$stoppingTimes, res$stoppingTimes)

  # Blocks keep the groups balanced
  block <- sampleStoppingTimesSaviAnova(deltaTrue=0.8, K=3, nMax=150, nSim=60,
                                        allocation="block", seed=2, pb=FALSE)
  counts <- block$groupCountsStopped[as.numeric(block$breakVector)==0, , drop=FALSE]
  expect_true(all(apply(counts, 1, function(n) diff(range(n))) <= 1))

  # Unequal allocation
  unequal <- sampleStoppingTimesSaviAnova(deltaTrue=c(-1, -1), ratio=c(2, 1, 1), nMax=200,
                                          nSim=200, seed=4, pb=FALSE)
  shares <- colSums(unequal$groupCountsStopped, na.rm=TRUE)
  expect_equal(shares/sum(shares), c(0.5, 0.25, 0.25), tolerance=0.1)

  expect_error(sampleStoppingTimesSaviAnova(deltaTrue=0.5, K=3, p=1), "no covariates")
  expect_error(sampleStoppingTimesSaviAnova(deltaTrue=0.5, K=3, ratio=c(2, 1, 1), allocation="block"),
               "equal allocation")
})

test_that("under the null few studies stop", {
  res <- sampleStoppingTimesSaviAncova(deltaTrue=0, K=4, p=1, deltaMin=0.5, nMax=300,
                                       nSim=400, wantSamplePaths=FALSE, seed=7, pb=FALSE)
  expect_lt(mean(as.numeric(res$breakVector)==0), 0.05)
  expect_null(res$samplePaths)
})

test_that("the three simulated scenarios agree with each other", {
  design1a <- designSaviAnova(deltaMin=0.8, K=3, power=0.8, nSim=400, seed=1, pb=FALSE)

  expect_equal(design1a$designScenario, "1a")
  expect_equal(sum(design1a$nPlan), design1a$nPlanTotal)
  expect_equal(names(design1a$nPlan), c("n1Plan", "n2Plan", "n3Plan"))
  expect_equal(length(unique(design1a$nPlan)), 1)
  expect_lt(design1a$nMean, design1a$nPlanTotal)
  expect_equal(unname(design1a$parameter), 2/3*0.8^2)

  design2 <- designSaviAnova(deltaMin=0.8, nPlan=design1a$nPlan, nSim=400, seed=2, pb=FALSE)
  expect_equal(design2$designScenario, "2")
  expect_equal(design2$power, 0.8, tolerance=0.1)
  expect_true(is.finite(design2$logImpliedTarget))

  design3 <- designSaviAnova(nPlan=design1a$nPlan, power=0.8, nSim=400, seed=3, pb=FALSE)
  expect_equal(design3$designScenario, "3")
  expect_equal(design3$deltaMin, 0.8, tolerance=0.12)
  expect_equal(design3$power, 0.8)

  # More covariates, more groups and a higher power need more participants
  ancova <- designSaviAncova(deltaMin=0.8, K=3, p=3, power=0.8, nSim=400, seed=1, pb=FALSE)
  expect_equal(ancova$p, 3L)
  expect_lt(abs(ancova$nPlanTotal - design1a$nPlanTotal), 30)
  expect_equal(unname(design1a$esTrue), unname(design1a$esMin))
  expect_gt(designSaviAnova(deltaMin=0.8, K=6, power=0.8, nSim=300, seed=1, pb=FALSE)$nPlanTotal,
            design1a$nPlanTotal)
  expect_gt(designSaviAnova(deltaMin=0.8, K=3, power=0.95, nSim=300, seed=1, pb=FALSE)$nPlanTotal,
            design1a$nPlanTotal)

  # Unequal allocation
  unequal <- designSaviAnova(deltaMin=c(-0.8, -0.8), power=0.8, ratio=c(2, 1, 1),
                             nSim=300, seed=1, pb=FALSE)
  expect_equal(unname(unequal$nPlan[1]/unequal$nPlan[2]), 2, tolerance=0.05)

  # The design runs in the test and in the plot
  dat <- generateAnovaData(n=design1a$nPlan, deltaTrue=0.8, seed=5)
  expect_s3_class(saviAnovaOne(outcome ~ group, data=dat, designObj=design1a), "saviTest")
  expect_s3_class(ggplotSaviDesign(design1a), "ggplot")
  expect_s3_class(ggplotSaviDesign(design2), "ggplot")

  expect_error(designSaviAnova(deltaMin=0.8, K=3, power=0.8, nPlan=c(10, 10, 10)), "at most two")
  expect_error(designSaviAnova(deltaMin=0.8, nPlan=c(10, 10, 10), ratio=c(1, 1, 1), pb=FALSE),
               "do not provide ratio")
  expect_error(designSaviAnova(power=0.8), "Can't design")
  expect_error(designSaviAnova(deltaMin=0.05, K=3, power=0.8, nSim=50, highN=200, pb=FALSE),
               "Increase highN")
  expect_error(designSaviAnova(nPlan=c(4, 4, 4), power=0.99, nSim=50, highDelta=0.5, pb=FALSE),
               "not reached")
})

test_that("a design without sampling is as before", {
  designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1, nPlan=90, wantSampling=FALSE)
  expect_equal(designObj$designScenario, "1b")
  expect_equal(unname(designObj$parameter),
               computeGAnova(0.5, K=3, nPlan=90, p=1)$parameter)
  expect_null(designObj$power)
  expect_true(any(grepl("finite sample", designObj$note)))

  designObj <- designSaviAnova(deltaMin=0.5, K=3, power=0.8, wantSampling=FALSE)
  expect_equal(designObj$designScenario, "1b")
  expect_true(any(grepl("power argument is not used", designObj$note)))

  expect_equal(designSaviAnova(parameter=0.3, K=3)$designScenario, "1b")
})

test_that("the print of a one-way design stays short with many groups", {
  expect_output(print(designSaviAnova(deltaMin=0.5, K=8)), "number of groups: K = 8")

  designObj <- designSaviAncova(deltaMin=0.8, K=9, p=2, power=0.8, nSim=100, seed=1, pb=FALSE)
  out <- capture.output(print(designObj))
  expect_true(any(grepl("in each of the 9 groups", out)))
  expect_true(any(grepl("nPlan total", out)))
  expect_true(any(grepl("number of covariates: p = 2", out)))
  expect_true(any(grepl("one group differs from the others", out)))
  expect_lt(length(out), 30)

  expect_equal(safestats:::formatSaviGroupVector(c(120, 60, 60, 60, 60, 60, 60, 60, 60)),
               "120, 60, 60, 60, 60, 60, ... (9 groups)")
  expect_equal(safestats:::formatSaviGroupVector(c(56, 28, 28)), "56, 28, 28")
})
