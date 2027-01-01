# Unit tests for the confidence sequence of saviMa() for the t-test measures
# "MD" and "MN".
#
# First for ciScale="standardised", then for the default
# ciScale="meanDifference".
#
# With ciScale="standardised" the sequence is for the standardised effect
# size delta. The meta e-value of
# the null "the effect size is delta0 in all studies" is
#
#   E(delta0) = E(0) / prod_i LR_i(delta0),
#
# with E(0) the meta e-value against no effect, and LR_i(delta0) the ratio
# of the noncentral t density of t_i with noncentrality delta0*sqrt(nEff_i)
# to the central one. At the bounds of the sequence E(delta0) = 1/(1-ciValue).

# Three two-sample studies with a moderate effect and unequal standard
# deviations
makeTArgs <- function(designObj) {
  list(measure="MD", m1i=c(5.3, 5.1, 5.6), m2i=c(4.9, 4.8, 5.0),
       sd1i=c(1.0, 2.1, 0.7), sd2i=c(1.0, 2.1, 0.7),
       n1i=c(30, 45, 25), n2i=c(30, 40, 25), designObj=designObj)
}

# Log of E(delta0), with the densities of R, which are accurate for the
# moderate t-statistics used here
computeLogEAt <- function(res, delta0) {
  studies <- res$studies
  logLr <- stats::dt(studies$ti, df=studies$nu, ncp=delta0*sqrt(studies$nEff),
                     log=TRUE)-stats::dt(studies$ti, df=studies$nu, log=TRUE)
  res$logMetaE-sum(logLr)
}

test_that("standardised, MD: the bounds are where the e-value of delta0 equals 1/(1-ciValue)", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  for (method in c("product", "CE")) {
    res <- do.call(saviMa, c(makeTArgs(designObj), method=method, ciValue=0.95, ciScale="standardised"))

    expect_length(res$confSeq, 2)
    expect_true(all(is.finite(res$confSeq)))
    expect_lt(res$confSeq[1], res$confSeq[2])

    # At both bounds the log e-value is log(20), inside it is smaller,
    # outside it is larger
    expect_equal(computeLogEAt(res, res$confSeq[1]), log(20), tolerance=1e-5)
    expect_equal(computeLogEAt(res, res$confSeq[2]), log(20), tolerance=1e-5)
    expect_lt(computeLogEAt(res, mean(res$confSeq)), log(20))
    expect_gt(computeLogEAt(res, res$confSeq[1]-0.05), log(20))
    expect_gt(computeLogEAt(res, res$confSeq[2]+0.05), log(20))

    # The standardised effect sizes of the studies are 0.4, about 0.14 and
    # about 0.86: the sequence lies around them and excludes large effects
    effects <- res$studies$ti/sqrt(res$studies$nEff)
    expect_gt(res$confSeq[2], min(effects))
    expect_lt(res$confSeq[1], max(effects))
    expect_lt(res$confSeq[2], 2)
    expect_gt(res$confSeq[1], -1)
  }
})

test_that("standardised, MD: the sequence does not depend on the standard deviations", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  # Same standardised effects, all standard deviations ten times as large
  args <- makeTArgs(designObj)
  scaled <- args
  scaled$m1i <- 10*args$m1i
  scaled$m2i <- 10*args$m2i
  scaled$sd1i <- 10*args$sd1i
  scaled$sd2i <- 10*args$sd2i

  expect_equal(do.call(saviMa, c(scaled, ciScale="standardised"))$confSeq,
               do.call(saviMa, c(args, ciScale="standardised"))$confSeq,
               tolerance=1e-8)
})

test_that("standardised, MD: running bounds, level and ciValue=NULL", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  args <- makeTArgs(designObj)
  res <- do.call(saviMa, c(args, ciValue=0.95, ciScale="standardised"))

  # The last running interval is that of all studies
  expect_equal(c(res$studies$ciLower[3], res$studies$ciUpper[3]), res$confSeq)

  # The interval after the first study is that of the first study alone
  firstArgs <- lapply(args, function(x) if (length(x)==3) x[1] else x)
  resFirst <- do.call(saviMa, c(firstArgs, ciValue=0.95, ciScale="standardised"))
  expect_equal(c(res$studies$ciLower[1], res$studies$ciUpper[1]),
               resFirst$confSeq)

  # A higher level gives a wider interval
  resWide <- do.call(saviMa, c(args, ciValue=0.99, ciScale="standardised"))
  expect_lt(resWide$confSeq[1], res$confSeq[1])
  expect_gt(resWide$confSeq[2], res$confSeq[2])

  # The default level is 1-alphaMeta
  resDefault <- do.call(saviMa, c(args, alphaMeta=0.01, ciScale="standardised"))
  expect_equal(resDefault$confSeq, resWide$confSeq)

  expect_null(do.call(saviMa, c(args, list(ciValue=NULL)))$confSeq)
  expect_true(all(is.na(do.call(saviMa, c(args, list(ciValue=NULL)))$studies$ciLower)))
})

test_that("standardised, MD: studies that contradict each other give an empty product sequence", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  # Standardised effects of 1.5 and -1.5, 60 per group
  args <- list(measure="MD", m1i=c(6.5, 3.5), m2i=c(5, 5), sd1i=c(1, 1),
               sd2i=c(1, 1), n1i=c(60, 60), n2i=c(60, 60), designObj=designObj)

  resProduct <- do.call(saviMa, c(args, ciValue=0.95, ciScale="standardised"))
  expect_true(all(is.na(resProduct$confSeq)))

  # After the first study alone it is not empty
  expect_true(is.finite(resProduct$studies$ciLower[1]))

  # The common-effect sequence is never empty
  resCe <- do.call(saviMa, c(args, method="CE", ciValue=0.95, ciScale="standardised"))
  expect_true(all(is.finite(resCe$confSeq)))
  expect_lt(resCe$confSeq[1], 0)
  expect_gt(resCe$confSeq[2], 0)

  expect_output(print(resProduct), "empty")
  expect_output(print(resCe), "standardised effect size")
})

test_that("standardised, MN: one-sample studies, and studies with too few degrees of freedom", {
  designObj <- designSaviT(deltaMin=0.5, testType="oneSample")

  res <- saviMa(measure="MN", mi=c(0.6, 0.4), sdi=c(1, 1.5), ni=c(25, 40),
                designObj=designObj, ciValue=0.95, ciScale="standardised")

  expect_true(all(is.finite(res$confSeq)))
  expect_equal(computeLogEAt(res, res$confSeq[1]), log(20), tolerance=1e-5)
  expect_equal(computeLogEAt(res, res$confSeq[2]), log(20), tolerance=1e-5)

  # A study with at most nuMin degrees of freedom carries no evidence: before
  # any usable study everything is possible, and adding such a study to the
  # two above changes nothing
  resSmall <- saviMa(measure="MN", mi=c(2, 0.6, 0.4), sdi=c(1, 1, 1.5),
                     ni=c(3, 25, 40), designObj=designObj, ciValue=0.95, ciScale="standardised")

  expect_equal(c(resSmall$studies$ciLower[1], resSmall$studies$ciUpper[1]),
               c(-Inf, Inf))
  expect_equal(resSmall$confSeq, res$confSeq)
})

test_that("standardised, MD: the sequence covers the true effect size at any number of studies", {
  skip_on_cran()

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  deltaTrue <- 0.4
  # Note: Fewer repetitions for the common-effect e-value, which takes longer
  nReps <- c("product"=300, "CE"=50)
  set.seed(1)

  # Five studies with the same standardised effect and different standard
  # deviations. A miss: the true value is outside the interval after some
  # study, or the interval is empty
  misses <- vapply(c("product", "CE"), function(method) {
    sum(vapply(seq_len(nReps[[method]]), function(i) {
      sds <- stats::runif(5, 0.5, 3)
      n <- 30
      x <- lapply(sds, function(s) stats::rnorm(n, deltaTrue*s, s))
      y <- lapply(sds, function(s) stats::rnorm(n, 0, s))

      res <- saviMa(measure="MD", m1i=vapply(x, mean, numeric(1)),
                    m2i=vapply(y, mean, numeric(1)),
                    sd1i=vapply(x, stats::sd, numeric(1)),
                    sd2i=vapply(y, stats::sd, numeric(1)),
                    n1i=rep(n, 5), n2i=rep(n, 5), designObj=designObj,
                    method=method, ciValue=0.9, ciScale="standardised")

      lower <- res$studies$ciLower
      upper <- res$studies$ciUpper
      any(is.na(lower) | deltaTrue < lower | deltaTrue > upper)
    }, logical(1)))
  }, numeric(1))

  # At most 10 percent in expectation: 30 of 300 and 5 of 50. Counts of 45
  # and 12 or more have probability below 0.005 if the rate were exactly
  # 10 percent
  expect_lt(misses[["product"]], 45)
  expect_lt(misses[["CE"]], 12)
})

test_that("standardised, MD: the confidence sequence plot runs", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  res <- do.call(saviMa, c(makeTArgs(designObj), ciValue=0.95, ciScale="standardised"))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(res, wantConfSeqPlot=TRUE))
})

# ciScale="meanDifference" (default) ----
#
# The sequence is for the mean (difference) mu. The null value mu0 is
# subtracted from the mean (difference) of each study, as in a classical
# t-test, and the meta e-value of the resulting t-statistics is compared to
# 1/(1-ciValue).

# The log meta e-value of the null mu0, by saviMa itself on the data with
# mu0 subtracted from the first group
computeLogEAtMean <- function(args, mu0, ...) {
  args$m1i <- args$m1i-mu0
  do.call(saviMa, c(args, list(ciValue=NULL), list(...)))$logMetaE
}

test_that("meanDifference is the default, and is on the scale of the data", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  args <- makeTArgs(designObj)

  res <- do.call(saviMa, args)
  resStandardised <- do.call(saviMa, c(args, ciScale="standardised"))

  expect_equal(res$settings$ciScale, "meanDifference")
  expect_equal(resStandardised$settings$ciScale, "standardised")
  expect_false(isTRUE(all.equal(res$confSeq, resStandardised$confSeq)))

  expect_true(all(is.finite(res$confSeq)))
  expect_lt(res$confSeq[1], res$confSeq[2])

  # The mean differences of the studies are 0.4, 0.3 and 0.6
  expect_lt(res$confSeq[1], 0.6)
  expect_gt(res$confSeq[2], 0.3)

  # A constant added to the first group shifts the interval by it
  shifted <- args
  shifted$m1i <- args$m1i+2
  expect_equal(do.call(saviMa, shifted)$confSeq, res$confSeq+2, tolerance=1e-6)

  # Another unit of measurement scales the interval
  scaled <- args
  for (name in c("m1i", "m2i", "sd1i", "sd2i"))
    scaled[[name]] <- 10*args[[name]]
  expect_equal(do.call(saviMa, scaled)$confSeq, 10*res$confSeq, tolerance=1e-6)

  expect_output(print(res), "difference in means")
  expect_output(print(resStandardised), "standardised effect size")
})

test_that("meanDifference: at the bounds the e-value of mu0 equals 1/(1-ciValue)", {
  skip_on_cran()

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  args <- makeTArgs(designObj)

  for (method in c("product", "CE")) {
    res <- do.call(saviMa, c(args, method=method, ciValue=0.95))

    expect_true(all(is.finite(res$confSeq)))
    expect_equal(computeLogEAtMean(args, res$confSeq[1], method=method),
                 log(20), tolerance=1e-4)
    expect_equal(computeLogEAtMean(args, res$confSeq[2], method=method),
                 log(20), tolerance=1e-4)
    expect_lt(computeLogEAtMean(args, mean(res$confSeq), method=method), log(20))
    expect_gt(computeLogEAtMean(args, res$confSeq[1]-0.05, method=method), log(20))
    expect_gt(computeLogEAtMean(args, res$confSeq[2]+0.05, method=method), log(20))
  }

  # Running bounds, level and ciValue=NULL
  res <- do.call(saviMa, c(args, ciValue=0.95))
  expect_equal(c(res$studies$ciLower[3], res$studies$ciUpper[3]), res$confSeq)

  resWide <- do.call(saviMa, c(args, ciValue=0.99))
  expect_lt(resWide$confSeq[1], res$confSeq[1])
  expect_gt(resWide$confSeq[2], res$confSeq[2])

  expect_null(do.call(saviMa, c(args, list(ciValue=NULL)))$confSeq)
})

test_that("meanDifference: one study gives the interval of the t-test e-value", {
  designObj <- designSaviT(deltaMin=0.5, testType="oneSample")

  res <- saviMa(measure="MN", mi=0.6, sdi=1.3, ni=30, designObj=designObj,
                ciValue=0.95)

  # At the bounds the one-sample t-test e-value of the shifted mean is 20
  for (bound in res$confSeq) {
    eValue <- safestats:::saviTTestStatNEffNu(
      t=(0.6-bound)/(1.3/sqrt(30)), nEff=30, nu=29,
      parameter=designObj$parameter, alternative="twoSided",
      eType=designObj$eType)$eValue
    expect_equal(unname(eValue), 20, tolerance=1e-5)
  }

  # Symmetric around the observed mean
  expect_equal(mean(res$confSeq), 0.6, tolerance=1e-6)
  expect_output(print(res), "the mean")
})

test_that("meanDifference: contradicting studies, one-sided designs, small studies", {
  skip_on_cran()
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")

  # Mean differences of 1.5 and -1.5, 60 per group
  args <- list(measure="MD", m1i=c(6.5, 3.5), m2i=c(5, 5), sd1i=c(1, 1),
               sd2i=c(1, 1), n1i=c(60, 60), n2i=c(60, 60), designObj=designObj)

  resProduct <- do.call(saviMa, args)
  expect_true(all(is.na(resProduct$confSeq)))
  expect_true(is.finite(resProduct$studies$ciLower[1]))
  expect_output(print(resProduct), "empty")

  # Two studies that differ less: the values that are not rejected lie
  # between and around the two estimates
  args$m1i <- c(5.5, 4.9)
  resClose <- do.call(saviMa, args)
  expect_lt(resClose$confSeq[1], 0.5)
  expect_gt(resClose$confSeq[2], -0.1)

  # One-sided designs: the confidence sequence is still two-sided, and is
  # that of the two-sided design with the same parameter, for both scales
  # and both methods
  designGreater <- designSaviT(deltaMin=0.5, testType="twoSample",
                               alternative="greater")
  designLess <- designSaviT(deltaMin=-0.5, testType="twoSample",
                            alternative="less")
  expect_equal(unname(designGreater$parameter), unname(designObj$parameter))

  for (ciScale in c("meanDifference", "standardised")) {
    for (method in c("product", "CE")) {
      resTwoSided <- do.call(saviMa, c(makeTArgs(designObj), ciValue=0.95,
                                       ciScale=ciScale, method=method))
      resGreater <- do.call(saviMa, c(makeTArgs(designGreater), ciValue=0.95,
                                      ciScale=ciScale, method=method))
      resLess <- do.call(saviMa, c(makeTArgs(designLess), ciValue=0.95,
                                   ciScale=ciScale, method=method))

      expect_true(all(is.finite(resGreater$confSeq)))
      expect_equal(resGreater$confSeq, resTwoSided$confSeq, tolerance=1e-6)
      expect_equal(resLess$confSeq, resTwoSided$confSeq, tolerance=1e-6)
      expect_equal(resGreater$studies$ciLower, resTwoSided$studies$ciLower,
                   tolerance=1e-6)
    }
  }

  # The test itself stays one-sided
  resGreater <- do.call(saviMa, makeTArgs(designGreater))
  resTwoSided <- do.call(saviMa, makeTArgs(designObj))
  expect_gt(resGreater$logMetaE, resTwoSided$logMetaE)

  # A study with at most nuMin degrees of freedom carries no evidence
  designOne <- designSaviT(deltaMin=0.5, testType="oneSample")
  res <- saviMa(measure="MN", mi=c(0.6, 0.4), sdi=c(1, 1.5), ni=c(25, 40),
                designObj=designOne)
  resSmall <- saviMa(measure="MN", mi=c(2, 0.6, 0.4), sdi=c(1, 1, 1.5),
                     ni=c(3, 25, 40), designObj=designOne)
  expect_equal(c(resSmall$studies$ciLower[1], resSmall$studies$ciUpper[1]),
               c(-Inf, Inf))
  expect_equal(resSmall$confSeq, res$confSeq)
})

test_that("meanDifference: covers the true mean difference at any number of studies", {
  skip_on_cran()

  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  muTrue <- 0.4
  nRep <- 300
  set.seed(2)

  # Five studies with the same mean difference, and different baselines and
  # standard deviations
  misses <- sum(vapply(seq_len(nRep), function(i) {
    sds <- stats::runif(5, 0.5, 3)
    baselines <- stats::rnorm(5, 0, 5)
    n <- 30
    x <- lapply(1:5, function(j) stats::rnorm(n, baselines[j]+muTrue, sds[j]))
    y <- lapply(1:5, function(j) stats::rnorm(n, baselines[j], sds[j]))

    res <- saviMa(measure="MD", m1i=vapply(x, mean, numeric(1)),
                  m2i=vapply(y, mean, numeric(1)),
                  sd1i=vapply(x, stats::sd, numeric(1)),
                  sd2i=vapply(y, stats::sd, numeric(1)),
                  n1i=rep(n, 5), n2i=rep(n, 5), designObj=designObj,
                  ciValue=0.9)

    lower <- res$studies$ciLower
    upper <- res$studies$ciUpper
    any(is.na(lower) | muTrue < lower | muTrue > upper)
  }, logical(1)))

  # At most 10 percent in expectation; see the test for "standardised"
  expect_lt(misses, 45)
})

test_that("meanDifference: update keeps the scale, and the plot runs", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  args <- makeTArgs(designObj)
  res <- do.call(saviMa, args)

  firstTwo <- lapply(args, function(x) if (length(x)==3) x[1:2] else x)
  resTwo <- do.call(saviMa, c(firstTwo, ciScale="standardised"))
  resUpdated <- update(resTwo, m1i=5.6, m2i=5.0, sd1i=0.7, sd2i=0.7, n1i=25,
                       n2i=25)
  expect_equal(resUpdated$settings$ciScale, "standardised")
  expect_equal(resUpdated$confSeq,
               do.call(saviMa, c(args, ciScale="standardised"))$confSeq)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(res, wantConfSeqPlot=TRUE))
})

test_that("a very small alphaMeta gives a confidence sequence at the level 1-alphaMeta", {
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  args <- makeTArgs(designObj)

  # 1-alphaMeta is 1 in floating point. The threshold is 1/alphaMeta
  for (ciScale in c("meanDifference", "standardised")) {
    res <- do.call(saviMa, c(args, alphaMeta=1e-40, ciScale=ciScale))
    resWide <- do.call(saviMa, c(args, ciValue=1-1e-12, ciScale=ciScale))

    expect_true(all(is.finite(res$confSeq)))
    expect_lt(res$confSeq[1], resWide$confSeq[1])
    expect_gt(res$confSeq[2], resWide$confSeq[2])
  }

  res <- do.call(saviMa, c(args, alphaMeta=1e-40))
  expect_equal(computeLogEAtMean(args, res$confSeq[2]), -log(1e-40),
               tolerance=1e-4)

  # The level is printed as it is defined, not as 100 percent
  expect_output(print(res), "Confidence sequence of level 1 - 1e-40 for",
                fixed=TRUE)
  expect_output(print(do.call(saviMa, c(args, alphaMeta=0.05))),
                "95 percent confidence sequence for", fixed=TRUE)
  expect_output(print(do.call(saviMa, c(args, alphaMeta=0.05^4))),
                "99[.]9993[78] percent confidence sequence for")

  # update() keeps following alphaMeta
  firstTwo <- lapply(args, function(x) if (length(x)==3) x[1:2] else x)
  resTwo <- do.call(saviMa, c(firstTwo, alphaMeta=1e-40))
  resUpdated <- update(resTwo, m1i=5.6, m2i=5.0, sd1i=0.7, sd2i=0.7, n1i=25,
                       n2i=25)
  expect_equal(resUpdated$confSeq, res$confSeq)

  # An explicit level of 1 is still refused
  expect_error(do.call(saviMa, c(args, ciValue=1)))

  # The z-test measures as well
  designZ <- designSaviZ(meanDiffMin=0.3, testType="twoSample")
  resZ <- saviMa(yi=c(0.3, 0.2, 0.4), vi=c(0.02, 0.03, 0.02),
                 designObj=designZ, alphaMeta=1e-40)
  expect_true(all(is.finite(resZ$confSeq)))
})
