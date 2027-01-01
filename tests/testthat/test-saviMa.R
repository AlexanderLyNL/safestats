# Unit tests for saviMa(), generateMaData() and their S3 methods
#
# The hand computed examples use the eGauss e-value of the z-test,
#
#   e = (1 + nEff*g)^(-1/2) * exp( nEff*g*z^2 / (2*(1 + nEff*g)) ),
#
# with g and the data chosen such that nEff*g = 1, so that
#
#   e = exp(z^2/4)/sqrt(2).

# Design with g = 1, sigma = 1 and relevance size 1
makeGaussDesign <- function(g=1, testType="twoSample", relevanceTest=TRUE) {
  designObj <- designSaviZ(meanDiffMin=1, testType=testType, eType="eGauss",
                           relevanceTest=relevanceTest)
  designObj[["parameter"]] <- c("g"=g)
  designObj
}

test_that("GEN: hand computed product, common-effect and relevance values", {
  designObj <- makeGaussDesign()

  # Study 1: yi = 2, vi = 1, so nEff = 1, z = 2 and e = exp(1)/sqrt(2)
  # Study 2: yi = 0, vi = 1, so nEff = 1, z = 0 and e = 1/sqrt(2)
  res <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj)

  expect_equal(res$studies$nEff, c(1, 1))
  expect_equal(res$studies$zi, c(2, 0))
  expect_equal(res$studies$eValue, c(exp(1), 1)/sqrt(2))

  # Product: exp(1)/2
  expect_equal(exp(res$logMetaE), exp(1)/2)

  # Relevance size 1: exp(yi/vi - 1/(2*vi)) for the positive side, which is
  # the larger one: exp(3/2) and exp(-1/2), with product exp(1)
  expect_equal(res$studies$eRelevance, c(exp(3/2), exp(-1/2)))
  expect_equal(exp(res$logMetaERelevance), exp(1))

  # Common-effect: estimate 1 with variance 1/2, so z = sqrt(2) and nEff = 2:
  # e = 3^(-1/2)*exp(2*2/(2*3)) = exp(2/3)/sqrt(3)
  resFe <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj, method="CE")

  expect_equal(unname(resFe$estimate), c(1, sqrt(1/2)))
  expect_equal(exp(resFe$logMetaE), exp(2/3)/sqrt(3))
  expect_equal(resFe$studies$eValue, res$studies$eValue)

  # Common-effect relevance: positive side exp(3/2 - 1/2), negative side
  # exp(-5/2 - 1/2), so exp(1)
  expect_equal(exp(resFe$logMetaERelevance), exp(1))

  # Running values after each study
  expect_equal(exp(res$studies$logMetaE), c(exp(1)/sqrt(2), exp(1)/2))
  expect_equal(exp(resFe$studies$logMetaE), c(exp(1)/sqrt(2), exp(2/3)/sqrt(3)))
})

test_that("GEN: decisions, thresholds and aliases of the method", {
  designObj <- makeGaussDesign()

  # z = 4 gives e = exp(4)/sqrt(2) = 38.6 >= 20
  res <- saviMa(yi=c(4, 0), vi=c(1, 1), designObj=designObj)

  expect_equal(res$studies$decision, c(1L, 0L))
  expect_equal(res$metaDecision, 1L)
  expect_equal(saviMa(yi=c(4, 0), vi=c(1, 1), designObj=designObj,
                      alphaMeta=0.01)$metaDecision, 0L)

  # No effect: e-relevance exp(-1/2)^8 = exp(-4) <= 0.05, e-value 2^(-4)
  resNull <- saviMa(yi=rep(0, 8), vi=rep(1, 8), designObj=designObj)

  expect_equal(exp(resNull$logMetaE), 2^(-4))
  expect_equal(exp(resNull$logMetaERelevance), exp(-4))
  expect_equal(resNull$metaDecision, -1L)

  resFe <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj, method="CE")

  expect_equal(resFe$settings$method, "CE")

  for (alias in c("FE", "EE")) {
    resAlias <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj, method=alias)
    expect_equal(resAlias$logMetaE, resFe$logMetaE)
    expect_equal(resAlias$settings$method, "CE")
  }
})

test_that("GEN: data lookup, sei, slab, subset and sample sizes", {
  designObj <- makeGaussDesign()

  dat <- data.frame(study=c("a", "b", "c"), yi=c(2, 0, 1), vi=c(1, 1, 4),
                    se=c(1, 1, 2), n1i=c(10, 20, 30), n2i=c(10, 20, 30))

  res <- saviMa(yi, vi, data=dat, designObj=designObj)
  resColumns <- saviMa(data=dat, designObj=designObj)
  resSe <- saviMa(yi, sei=se, data=dat, designObj=designObj)
  resVectors <- saviMa(yi=dat$yi, vi=dat$vi, designObj=designObj)

  expect_equal(resColumns$logMetaE, res$logMetaE)
  expect_equal(resSe$logMetaE, res$logMetaE)
  expect_equal(resVectors$logMetaE, res$logMetaE)
  expect_equal(rownames(res$studies), c("a", "b", "c"))
  expect_equal(rownames(resVectors$studies), paste("Study", 1:3))

  # Variables in the calling environment with the names of the arguments
  yi <- dat$yi
  vi <- dat$vi
  expect_equal(saviMa(yi=yi, vi=vi, designObj=designObj)$logMetaE, res$logMetaE)

  # nEff = sigma^2/vi, whatever the sample sizes, which are only reported
  expect_equal(res$studies$nEff, c(1, 1, 1/4))
  expect_equal(res$studies$nSamples, c(20, 40, 60))

  resSubset <- saviMa(yi, vi, data=dat, designObj=designObj, subset=c(1, 2))
  expect_equal(exp(resSubset$logMetaE), exp(1)/2)

  # Studies that can't be used are dropped with a warning
  dat$yi[3] <- NA
  expect_warning(resNa <- saviMa(yi, vi, data=dat, designObj=designObj),
                 "1 studies")
  expect_equal(exp(resNa$logMetaE), exp(1)/2)
})

test_that("ZCOR: hand computed example and agreement with GEN", {
  # ri = tanh(1/2) and ni = 7: yi = 1/2, vi = 1/4, nEff = 4 and z = 1.
  # With g = 1/4, nEff*g = 1 and e = exp(1/4)/sqrt(2)
  designObj <- makeGaussDesign(g=1/4, testType="oneSample", relevanceTest=FALSE)

  res <- saviMa(measure="ZCOR", ri=tanh(1/2), ni=7, designObj=designObj)

  expect_equal(res$studies$yi, 1/2)
  expect_equal(res$studies$vi, 1/4)
  expect_equal(res$studies$nEff, 4)
  expect_equal(res$studies$zi, 1)
  expect_equal(exp(res$logMetaE), exp(1/4)/sqrt(2))
  expect_true(is.na(res$logMetaERelevance))

  ri <- c(0.31, 0.12, 0.25)
  ni <- c(40, 85, 60)

  resCor <- saviMa(ri=ri, ni=ni, designObj=designObj)
  resGen <- saviMa(yi=atanh(ri), vi=1/(ni-3), designObj=designObj)

  expect_equal(resCor$settings$measure, "ZCOR")
  expect_equal(resCor$studies$eValue, resGen$studies$eValue)
  expect_equal(saviMa(ri=ri, ni=ni, designObj=designObj, method="CE")$logMetaE,
               saviMa(yi=atanh(ri), vi=1/(ni-3), designObj=designObj,
                      method="CE")$logMetaE)
})

test_that("PR: hand computed example", {
  # xi = 75 out of ni = 100 against p0 = 1/2: vi = 1/400 and z = 5.
  # With g = 1/100, nEff*g = 1 and e = exp(25/4)/sqrt(2)
  designObj <- makeGaussDesign(g=1/100, testType="oneSample", relevanceTest=FALSE)

  res <- saviMa(measure="PR", xi=75, ni=100, designObj=designObj)

  expect_equal(res$studies$yi, 0.75)
  expect_equal(res$studies$vi, 1/400)
  expect_equal(res$studies$zi, 5)
  expect_equal(exp(res$logMetaE), exp(25/4)/sqrt(2))
  expect_equal(res$settings$h0, 0.5)

  # Against p0 = 3/4 the z-statistic is zero and e = 1/sqrt(1 + nEff*g)
  resP0 <- saviMa(measure="PR", xi=75, ni=100, p0=0.75, designObj=designObj)
  expect_equal(exp(resP0$logMetaE), 1/sqrt(2))
})

test_that("MN and MD: hand computed t-statistics and e-values of saviTTest", {
  designObj1 <- designSaviT(deltaMin=0.5, testType="oneSample", relevanceTest=TRUE)

  # mi = 1, sdi = 2, ni = 16: t = sqrt(16)*1/2 = 2 with 15 degrees of freedom
  res1 <- saviMa(measure="MN", mi=1, sdi=2, ni=16, designObj=designObj1)

  expect_equal(res1$studies$ti, 2)
  expect_equal(res1$studies$nu, 15)
  expect_equal(res1$studies$nEff, 16)
  expect_equal(res1$studies$pValue, 2*pt(-2, df=15))
  expect_equal(res1$studies$eValue,
               unname(saviTTestStatNEffNu(
                 t=2, nEff=16, nu=15, parameter=designObj1$parameter,
                 eType=designObj1$eType)$eValue))
  expect_equal(res1$studies$eRelevance,
               unname(saviRelevanceTStatNEffNu(
                 t=2, nEff=16, nu=15,
                 parameter=designObj1$relevanceTestSim$parameter)$eValue))

  designObj2 <- designSaviT(deltaMin=0.5, testType="twoSample")

  # Means 3 and 1, both sd 2, both n = 8: nEff = 4, pooled sd 2, so
  # t = sqrt(4)*2/2 = 2 with 14 degrees of freedom
  res2 <- saviMa(measure="MD", m1i=3, m2i=1, sd1i=2, sd2i=2, n1i=8, n2i=8,
                 designObj=designObj2)

  expect_equal(res2$studies$yi, 2)
  expect_equal(res2$studies$ti, 2)
  expect_equal(res2$studies$nu, 14)
  expect_equal(res2$studies$nEff, 4)
  expect_equal(res2$studies$eValue,
               unname(saviTTestStatNEffNu(
                 t=2, nEff=4, nu=14, parameter=designObj2$parameter,
                 eType=designObj2$eType)$eValue))

  # Welch: sd 1 and 3 with n = 10 each: vi = 1/10 + 9/10 = 1, and
  # nu = 1/((1/10)^2/9 + (9/10)^2/9) = 900/82
  designObjW <- designSaviT(deltaMin=0.5, testType="twoSample", varEqual=FALSE)
  resW <- saviMa(measure="MD", m1i=3, m2i=1, sd1i=1, sd2i=3, n1i=10, n2i=10,
                 designObj=designObjW)

  expect_equal(resW$studies$vi, 1)
  expect_equal(resW$studies$ti, 2)
  expect_equal(resW$studies$nu, 900/82)

  # Raw data with exactly these summaries give the same e-value
  set.seed(1)
  x <- rnorm(8)
  y <- rnorm(8)
  x <- 3+2*(x-mean(x))/sd(x)
  y <- 1+2*(y-mean(y))/sd(y)

  rawRes <- suppressWarnings(saviTTest(x, y, designObj=designObj2, sequential=FALSE))
  expect_equal(res2$studies$eValue, unname(rawRes$eValue))
})

test_that("MD: common-effect e-value", {
  skip_on_cran()
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample", relevanceTest=TRUE)

  # With one study it is the e-value of that study
  resOne <- saviMa(measure="MD", m1i=5.1, m2i=4.5, sd1i=1.1, sd2i=1, n1i=40,
                   n2i=45, designObj=designObj, method="CE")

  expect_equal(exp(resOne$logMetaE), resOne$studies$eValue, tolerance=1e-8)
  expect_equal(exp(resOne$logMetaERelevance), resOne$studies$eRelevance)

  # Two studies with the same effect: more evidence than the product
  args <- list(measure="MD", m1i=c(5.1, 5.0), m2i=c(4.6, 4.5), sd1i=c(1, 1),
               sd2i=c(1, 1), n1i=c(40, 40), n2i=c(40, 40), designObj=designObj)

  resProduct <- do.call(saviMa, args)
  resFe <- do.call(saviMa, c(args, method="CE"))

  expect_gt(resFe$logMetaE, resProduct$logMetaE)

  # Opposite effects: the product keeps the evidence, common-effect loses it
  args$m1i <- c(5.1, 4.0)
  resProduct <- do.call(saviMa, args)
  resFe <- do.call(saviMa, c(args, method="CE"))

  expect_gt(resProduct$logMetaE, log(10))
  expect_gt(resProduct$logMetaE, resFe$logMetaE+log(10))
  expect_lt(resFe$logMetaE, 0)

  # Other types than mom, eGauss and grow are refused
  designObjCauchy <- designSaviT(deltaMin=0.5, testType="twoSample", eType="eCauchy")
  expect_error(do.call(saviMa, c(utils::modifyList(args, list(designObj=designObjCauchy)),
                                 method="CE")), "not available")
})

test_that("OR: hand computed conditional e-values", {
  # Table with 2 events out of 2 in group 1 and 0 out of 2 in group 2.
  # Given 2 events in total, the number in group 1 is 0, 1 or 2 with weights
  # 1, 4*psi and psi^2 at odds ratio psi. For x = 2:
  #   psi = 1:   1/6
  #   psi = 2:   4/13
  #   psi = 1/2: (1/4)/(13/4) = 1/13
  expect_equal(saviTwoPropConditionalStat(ya=2, na=2, nb=2, n1=2,
                                          logOddsRatio=log(2), eType="grow")$eValue,
               ((4/13+1/13)/2)/(1/6))
  expect_equal(saviTwoPropConditionalStat(ya=2, na=2, nb=2, n1=2,
                                          logOddsRatio=log(2), eType="grow",
                                          alternative="greater")$eValue,
               (4/13)/(1/6))
  expect_equal(saviRelevanceTwoPropConditionalStat(ya=2, na=2, nb=2, n1=2,
                                                   logOddsRatio=log(2))$eValue,
               24/13)

  designObj <- designSaviMaOddsRatio(logOddsRatioMin=log(2), eType="grow",
                                     relevanceTest=TRUE)

  # The second table has no events and is not informative
  res <- saviMa(measure="OR", ai=c(2, 0), bi=c(0, 2), ci=c(0, 0), di=c(2, 2),
                designObj=designObj)

  expect_equal(res$studies$eValue, c(15/13, 1))
  expect_equal(res$studies$eRelevance, c(24/13, 1))
  expect_equal(exp(res$logMetaE), 15/13)
  expect_equal(res$studies$nSamples, c(4, 4))

  # Common-effect with the two point prior: the same table twice gives
  # ((4/13)^2 + (1/13)^2)/2 / (1/6)^2 = 306/169
  resFe <- saviMa(measure="OR", ai=c(2, 2), bi=c(0, 0), ci=c(0, 0), di=c(2, 2),
                  designObj=designObj, method="CE")

  expect_equal(exp(resFe$logMetaE), 306/169)
  expect_equal(exp(resFe$logMetaERelevance), (24/13)^2)

  # The eGauss e-value has expectation one under the null
  xs <- 0:19
  probs <- BiasedUrn::dFNCHypergeo(xs, 20, 20, 19, 1)
  eValues <- vapply(xs, function(x) saviTwoPropConditionalStat(
    ya=x, na=20, nb=20, n1=19, logOddsRatio=log(2))$eValue, numeric(1))

  expect_equal(sum(probs*eValues), 1, tolerance=1e-6)
})

test_that("saviMa: errors", {
  designObj <- makeGaussDesign()

  expect_error(saviMa(yi=1, vi=1), "designObj")
  expect_error(saviMa(yi=1, designObj=designObj), "needs vi")
  expect_error(saviMa(yi=c(1, 2), vi=1, designObj=designObj), "same length")
  expect_error(saviMa(measure="ZCOR", ri=0.3, designObj=designObj), "needs ni")
  expect_error(saviMa(measure="ZCOR", ri=0.3, ni=20, designObj=designObj),
               "testType")
  expect_error(saviMa(yi=NA, vi=1, designObj=designObj), "No studies left") |>
    suppressWarnings()
  expect_warning(saviMa(measure="MN", mi=1, sdi=2, ni=16,
                        designObj=makeGaussDesign(testType="oneSample")),
                 "T-Test")
})

test_that("generateMaData: format, reproducibility and use in saviMa", {
  columns <- list(
    "GEN"=c("study", "yi", "vi", "n1i", "n2i", "esTrue"),
    "ZCOR"=c("study", "ri", "ni", "esTrue"),
    "PR"=c("study", "xi", "ni", "esTrue"),
    "MD"=c("study", "m1i", "m2i", "sd1i", "sd2i", "n1i", "n2i", "esTrue"),
    "MN"=c("study", "mi", "sdi", "ni", "esTrue"),
    "OR"=c("study", "ai", "bi", "ci", "di", "esTrue"))

  esTrue <- c("GEN"=0.3, "ZCOR"=0.25, "PR"=0.6, "MD"=0.4, "MN"=0.3, "OR"=log(2))

  for (measure in names(columns)) {
    dat <- generateMaData(nStudies=4, n=30, esTrue=esTrue[[measure]],
                          measure=measure, seed=1)

    expect_equal(names(dat), columns[[measure]])
    expect_equal(nrow(dat), 4)
    expect_equal(attr(dat, "measure"), measure)
    expect_equal(dat$esTrue, rep(esTrue[[measure]], 4))
    expect_equal(dat, generateMaData(nStudies=4, n=30, esTrue=esTrue[[measure]],
                                     measure=measure, seed=1))
  }

  dat <- generateMaData(nStudies=3, n=c(20, 30, 40), esTrue=0.3, ratio=2, seed=1)
  expect_equal(dat$n1i, c(20, 30, 40))
  expect_equal(dat$n2i, c(40, 60, 80))
  expect_equal(dat$vi, 1/dat$n1i+1/dat$n2i)

  # Effects per study, and effects that vary between studies
  expect_equal(generateMaData(3, n=20, esTrue=c(0.1, 0.2, 0.3), seed=1)$esTrue,
               c(0.1, 0.2, 0.3))
  expect_gt(sd(generateMaData(50, n=20, esTrue=0, tau=1, seed=1)$esTrue), 0.5)

  datCor <- generateMaData(50, n=20, esTrue=0.9, tau=1, measure="ZCOR", seed=1)
  expect_true(all(abs(datCor$esTrue) < 1))
  expect_error(generateMaData(3, n=20, esTrue=1.2, measure="ZCOR"), "correlation")
  expect_error(generateMaData(3, n=20, esTrue=1.2, measure="PR"), "proportion")

  # saviMa finds the columns and the measure
  datT <- generateMaData(nStudies=3, n=40, esTrue=0.5, measure="MD", seed=2)
  designObj <- designSaviT(deltaMin=0.5, testType="twoSample")
  res <- saviMa(data=datT, designObj=designObj)

  expect_equal(res$settings$measure, "MD")
  expect_equal(res$studies$yi, datT$m1i-datT$m2i)
  expect_equal(rownames(res$studies), datT$study)
})

test_that("saviMa: same effect favours common-effect, opposite effects the product", {
  designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample")

  sameData <- generateMaData(nStudies=6, n=50, esTrue=0.3, seed=1)
  mixedData <- generateMaData(nStudies=6, n=50, seed=1,
                              esTrue=c(0.45, -0.45, 0.45, -0.45, 0.45, -0.45))

  expect_equal(exp(saviMa(data=sameData, designObj=designObj)$logMetaE),
               10.35, tolerance=1e-3)
  expect_equal(exp(saviMa(data=sameData, designObj=designObj, method="CE")$logMetaE),
               162.78, tolerance=1e-4)
  expect_equal(exp(saviMa(data=mixedData, designObj=designObj)$logMetaE),
               505.5, tolerance=1e-4)
  expect_lt(exp(saviMa(data=mixedData, designObj=designObj, method="CE")$logMetaE),
            0.1)
})

test_that("saviMa: print and plot", {
  designObj <- makeGaussDesign()
  res <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj)
  resFe <- saviMa(yi=c(2, 0), vi=c(1, 1), designObj=designObj, method="CE")

  expect_s3_class(res, "saviMa")
  expect_output(print(res), "Savi Two Sample Z-Test Meta-Analysis")
  expect_output(print(res), "meta e-value = 1.359")
  expect_output(print(res), "meta e-relevance = 2.718")
  expect_output(print(res), "product of the study e-values")
  expect_output(print(resFe), "common-effect")
  expect_output(print(res, maxStudies=1), "studies: e-value")

  pdf(NULL)
  on.exit(dev.off())

  expect_null(plot(res))
  expect_null(plot(resFe, type="eValue"))
  expect_null(plot(res, type="eRelevance", wantStudies=FALSE))

  resNoRelevance <- saviMa(yi=c(2, 0), vi=c(1, 1),
                           designObj=makeGaussDesign(relevanceTest=FALSE))
  expect_warning(plot(resNoRelevance, type="eRelevance"), "No relevance test")
})

test_that("saviMa: confidence sequence", {
  yi <- c(0.25, 0.42, 0.02, 0.24, 0.33)
  vi <- c(0.020, 0.030, 0.025, 0.015, 0.020)

  # Common-effect with the normal prior: after each study
  #   estimate -/+ se*sqrt((1+g)/g*log((1+g)/alpha^2)), g = psiMin^2/se^2
  designGauss <- designSaviZ(meanDiffMin=0.3, testType="twoSample", eType="eGauss")
  resGauss <- saviMa(yi=yi, vi=vi, designObj=designGauss, method="CE")

  se2 <- 1/cumsum(1/vi)
  estimate <- cumsum(yi/vi)*se2
  g <- 0.3^2/se2
  width <- sqrt(se2)*sqrt((1+g)/g*log((1+g)/0.05^2))

  expect_equal(resGauss$studies$ciLower, estimate-width)
  expect_equal(resGauss$studies$ciUpper, estimate+width)
  expect_equal(resGauss$confSeq, c(estimate[5]-width[5], estimate[5]+width[5]))

  # Hand computed: one study with yi = 0, vi = 1 and g = 1 at level 1 - 2/e^2:
  # log((1+g)/alpha^2) = log(2*e^4/4) = 4 - log(2), so the width is
  # sqrt(2*(4 - log(2)))
  designHand <- makeGaussDesign(relevanceTest=FALSE)
  resHand <- saviMa(yi=0, vi=1, designObj=designHand, ciValue=1-2/exp(2))

  expect_equal(resHand$confSeq, c(-1, 1)*sqrt(2*(4-log(2))))

  # The moment prior: the null value at a bound has meta e-value 1/alpha
  designMom <- designSaviZ(meanDiffMin=0.3, testType="twoSample")

  for (method in c("product", "CE")) {
    res <- saviMa(yi=yi, vi=vi, designObj=designMom, method=method)

    expect_true(all(is.finite(res$confSeq)))
    expect_lt(res$confSeq[1], res$confSeq[2])

    for (bound in res$confSeq) {
      designBound <- designMom
      designBound[["h0"]] <- c("mu"=bound)

      expect_equal(exp(saviMa(yi=yi, vi=vi, designObj=designBound, method=method,
                              ciValue=NULL)$logMetaE), 20, tolerance=1e-6)
    }
  }

  # The product interval is the wider one when the studies agree
  resProduct <- saviMa(yi=yi, vi=vi, designObj=designMom)
  resFe <- saviMa(yi=yi, vi=vi, designObj=designMom, method="CE")

  expect_lt(resProduct$confSeq[1], resFe$confSeq[1])
  expect_gt(resProduct$confSeq[2], resFe$confSeq[2])
  expect_equal(resFe$confSeq,
               computeConfidenceIntervalZ(nEff=1/se2[5], meanObs=estimate[5],
                                          parameter=designMom$parameter,
                                          eType="mom"), tolerance=1e-8)

  # A higher level gives a wider interval, NULL skips it
  resWide <- saviMa(yi=yi, vi=vi, designObj=designMom, method="CE", ciValue=0.99)
  expect_lt(resWide$confSeq[1], resFe$confSeq[1])
  expect_null(saviMa(yi=yi, vi=vi, designObj=designMom, ciValue=NULL)$confSeq)

  # Studies that contradict each other: no common effect is left
  resEmpty <- saviMa(yi=c(1, -1), vi=c(0.02, 0.02), designObj=designMom)
  expect_true(all(is.na(resEmpty$confSeq)))
  expect_output(print(resEmpty), "empty")

  # One-sided design: the confidence sequence is still two-sided, with the
  # prior of the design on both sides
  designGreater <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
                               alternative="greater")
  resGreater <- saviMa(yi=yi, vi=vi, designObj=designGreater, method="CE")

  expect_true(all(is.finite(resGreater$confSeq)))
  expect_lt(resGreater$confSeq[1], resGreater$confSeq[2])

  # For the t-test measures see test-saviMaConfSeqT.R. Without a ciValue
  # there is no confidence sequence, and nothing to plot
  designT <- designSaviT(deltaMin=0.5, testType="oneSample")
  resT <- saviMa(measure="MN", mi=1, sdi=2, ni=16, designObj=designT,
                 ciValue=NULL)
  expect_null(resT$confSeq)

  pdf(NULL)
  on.exit(dev.off())

  expect_null(plot(resFe, wantConfSeqPlot=TRUE))
  expect_null(plot(resEmpty, wantConfSeqPlot=TRUE))
  expect_null(plot(resGreater, wantConfSeqPlot=TRUE))
  expect_warning(plot(resT, wantConfSeqPlot=TRUE), "only available")
  expect_output(print(resFe), "95 percent confidence sequence")
})

test_that("GEN: smallest example of product versus common-effect", {
  designObj <- makeGaussDesign(relevanceTest=FALSE)

  metaE <- function(yi, method) {
    exp(saviMa(yi=yi, vi=c(1, 1), designObj=designObj, method=method,
               ciValue=NULL)$logMetaE)
  }

  # Product: exp((z1^2 + z2^2)/4)/2, which does not see the signs
  expect_equal(metaE(c(2, 2), "product"), exp(2)/2)
  expect_equal(metaE(c(2, -2), "product"), exp(2)/2)

  # Common-effect: exp((z1 + z2)^2/6)/sqrt(3)
  expect_equal(metaE(c(2, 2), "CE"), exp(8/3)/sqrt(3))
  expect_equal(metaE(c(2, -2), "CE"), 1/sqrt(3))
})

test_that("plot.saviMa follows the style of plot.saviIpdMa", {
  designObj <- designSaviZ(meanDiffMin=0.3, testType="twoSample",
                           relevanceTest=TRUE)
  res <- saviMa(yi=c(0.25, 0.42, 0.02, 0.24, 0.33),
                vi=c(0.020, 0.030, 0.025, 0.015, 0.020),
                n1i=c(100, 70, 80, 130, 100), n2i=c(100, 65, 80, 135, 100),
                designObj=designObj, alphaMeta=0.01)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_null(plot(res))
  expect_equal(graphics::par("mfrow"), c(1, 1))

  for (someLog in c("", "x", "y", "xy"))
    expect_null(plot(res, type="eValue", log=someLog))

  expect_error(plot(res, log="z"), "log should be one of")

  expect_null(plot(res, main="Some title", wantStudyLabels=FALSE))
  expect_null(plot(res, wantStudyThresholds=FALSE, wantRegions=FALSE,
                   wantLegend=FALSE, wantStudies=FALSE))
  expect_null(plot(res, style=saviMetaPlotStyle(continueColour="grey70")))
  expect_null(plot(res, type="eValue", ylim=c(0.01, 1000), xlim=c(0, 1200)))

  # Many studies with long names, without sample sizes
  k <- 9
  resMany <- saviMa(yi=seq(0.1, 0.5, length.out=k), vi=rep(0.02, k),
                    designObj=designSaviZ(meanDiffMin=0.3, testType="twoSample"),
                    alphaMeta=0.001, slab=paste("Author", 2010+1:k))

  expect_null(plot(resMany))
  expect_null(plot(resMany, main="Some title"))

  # The plot can be placed in a layout
  graphics::par(mfrow=c(1, 2))
  expect_null(plot(res, type="eValue"))
  expect_null(plot(res, type="eRelevance"))
  expect_equal(graphics::par("mfrow"), c(1, 2))
})
