makeOneWayData <- function(n=120, K=4, seed=1) {
  set.seed(seed)
  dat <- data.frame(g=factor(sample(letters[1:K], n, TRUE)), age=rnorm(n))
  dat$y <- c(0, 0.4, 0.8, 0.2, 1)[as.integer(dat$g)] + 0.5*dat$age + rnorm(n, sd=1.3)
  dat
}

# The e-value of the hypothesis that the mean differences equal theta0
eValueAt <- function(dat, theta0, designObj, sigma=NULL, covariates=TRUE) {
  L <- stats::model.matrix(~g, dat)[, -1, drop=FALSE]
  dat$y <- dat$y - as.numeric(L %*% theta0)
  res <- if (covariates)
    saviAncovaOne(y ~ g + age, data=dat, designObj=designObj, sigma=sigma, sequential=FALSE)
  else
    saviAnovaOne(y ~ g, data=dat, designObj=designObj, sigma=sigma, sequential=FALSE)
  unname(res$eValue)
}

test_that("the end points of the marginal intervals are on the boundary of the confidence set", {
  dat <- makeOneWayData()

  for (sigma in list(NULL, 1.3)) {
    designObj <- designSaviAncova(deltaMin=0.5, K=4, p=1, sigmaKnown=!is.null(sigma))
    res <- suppressWarnings(saviAncovaOne(y ~ g + age, data=dat, designObj=designObj,
                                          sigma=sigma, sequential=FALSE))
    refTab <- saviContrasts(res)$table
    thetaHat <- refTab$estimate

    expect_equal(thetaHat, unname(stats::coef(stats::lm(y ~ g + age, dat))[2:4]))

    # Inside the box, but outside the ellipsoid, the e-value exceeds 1/alpha.
    # The box touches the ellipsoid, thus, shrinking the box a bit along one
    # axis gives a point that is not rejected only at the touching point.
    halfWidth <- refTab$upper - thetaHat
    expect_true(all(is.finite(halfWidth)) && all(halfWidth > 0))

    # The e-value at the centre is below 1/alpha, and on the faces of the
    # box at least 1/alpha, with equality at one point per face
    expect_lt(eValueAt(dat, thetaHat, designObj, sigma), 20)

    for (k in 1:3) {
      face <- function(others) {
        theta0 <- thetaHat
        theta0[-k] <- others
        theta0[k] <- refTab$upper[k]
        log(eValueAt(dat, theta0, designObj, sigma))
      }
      opt <- stats::optim(thetaHat[-k], face)
      expect_equal(exp(opt$value), 20, tolerance=1e-4)
    }
  }
})

test_that("another reference group and the pairwise differences agree", {
  dat <- makeOneWayData()
  designObj <- designSaviAncova(deltaMin=0.5, K=4, p=1)
  res <- saviAncovaOne(y ~ g + age, data=dat, designObj=designObj, sequential=FALSE)

  pairs <- saviContrasts(res, type="pairwise")
  refC <- saviContrasts(res, reference="c")$table

  expect_equal(nrow(pairs$table), 6)
  expect_equal(refC$group, c("a", "b", "d"))
  expect_equal(refC$estimate, unname(pairs$estimate[c("a", "b", "d"), "c"]))
  expect_equal(refC$lower, unname(pairs$lower[c("a", "b", "d"), "c"]))
  expect_equal(refC$upper, unname(pairs$upper[c("a", "b", "d"), "c"]))
  expect_equal(pairs$lower, -t(pairs$upper))
  expect_equal(saviContrasts(res, reference=3)$table, refC)

  # Label invariance: the same intervals from the analysis with c first
  dat2 <- dat
  dat2$g <- stats::relevel(dat2$g, "c")
  res2 <- saviAncovaOne(y ~ g + age, data=dat2, designObj=designObj, sequential=FALSE)
  expect_equal(unname(res2$eValue), unname(res$eValue))
  expect_equal(saviContrasts(res2)$table, refC, tolerance=1e-8)

  # The reference given to the test is the default
  res3 <- saviAncovaOne(y ~ g + age, data=dat, designObj=designObj,
                        sequential=FALSE, reference="c", ciValue=0.9)
  expect_equal(saviContrasts(res3)$table$reference, rep("c", 3))
  expect_equal(saviContrasts(res3)$ciValue, 0.9)
  expect_lt(diff(unlist(saviContrasts(res3)$table[1, c("lower", "upper")])),
            diff(unlist(refC[1, c("lower", "upper")])))
  expect_error(saviAncovaOne(y ~ g + age, data=dat, designObj=designObj, reference="z"),
               "not a group")
})

test_that("the balanced anova has the closed-form half-width", {
  m <- 25; K <- 3; g <- 0.3; alpha <- 0.05
  set.seed(3)
  dat <- data.frame(g=factor(rep(letters[1:K], each=m)), y=rnorm(K*m, sd=2))
  designObj <- designSaviAnova(deltaMin=0.5, K=K)
  designObj$parameter <- c(g=g)

  resKnown <- suppressWarnings(saviAnovaOne(y ~ g, data=dat, designObj=designObj,
                                            sigma=2, sequential=FALSE))
  pairsKnown <- saviContrasts(resKnown, type="pairwise")$table
  expected <- 2*sqrt((2*log(1/alpha) + (K-1)*log(1+g*m/2))*2/m*(1+2/(g*m)))
  expect_equal(pairsKnown$upper - pairsKnown$estimate, rep(expected, 3))

  res <- saviAnovaOne(y ~ g, data=dat, designObj=designObj, sequential=FALSE)
  pairsTab <- saviContrasts(res, type="pairwise")$table
  rss1 <- sum(stats::resid(stats::lm(y ~ g, dat))^2)
  kappa <- exp((2*log(1/alpha) + (K-1)*log(1+g*m/2))/(K*m-1))
  expected <- sqrt((kappa-1)*rss1*2/m*(1+g*m/2)/(1+g*m/2-kappa))
  expect_equal(pairsTab$upper - pairsTab$estimate, rep(expected, 3))
  expect_equal(pairsTab$estimate[1], mean(dat$y[dat$g=="b"]) - mean(dat$y[dat$g=="a"]))
})

test_that("little data give unbounded intervals, and updates and prints work", {
  dat <- makeOneWayData(n=60, K=3, seed=5)
  designObj <- designSaviAnova(deltaMin=0.5, K=3)

  res <- saviAnovaOne(y ~ g, data=dat[1:4, ], designObj=designObj)
  early <- saviContrasts(res)
  expect_false(early$bounded)
  expect_true(all(early$table$lower == -Inf) && all(early$table$upper == Inf))
  expect_output(print(res), "Not enough data yet")

  res <- update(res, data=dat[5:60, ])
  full <- saviAnovaOne(y ~ g, data=dat, designObj=designObj)
  expect_equal(saviContrasts(res)$table, saviContrasts(full)$table)
  expect_true(saviContrasts(res)$bounded)

  expect_output(print(full), "confidence sequences of the mean differences with a")
  expect_output(print(saviContrasts(full, type="pairwise")), "with b")
  expect_output(print(saviContrasts(full, type="pairwise"), format="matrix"), "row minus column")
  expect_error(saviContrasts(saviTTest(rnorm(10), designObj=designSaviT(deltaMin=0.5))),
               "saviAnovaOne")
})
