test_that("Functions with a seed leave the random number generator as it was", {
  expectUnchangedGenerator <- function(expr, info) {
    set.seed(321)
    expected <- runif(3)

    set.seed(321)
    force(expr)
    expect_equal(runif(3), expected, info=info)
  }

  expectUnchangedGenerator(
    designSaviT(deltaMin=0.7, power=0.8, nSim=20, seed=1, pb=FALSE),
    "designSaviT")
  expectUnchangedGenerator(
    designSaviZ(meanDiffMin=0.7, power=0.8, nSim=20, seed=1, pb=FALSE),
    "designSaviZ")
  expectUnchangedGenerator(
    generateNormalData(nPlan=5, nSim=2, deltaTrue=0.3, seed=1),
    "generateNormalData")
  expectUnchangedGenerator(
    generateMaData(nStudies=3, n=10, esTrue=0.3, seed=1), "generateMaData")
  expectUnchangedGenerator(
    sampleStoppingTimesSaviZ(meanDiffTrue=0.5, nMax=10, nSim=5, seed=1,
                             pb=FALSE),
    "sampleStoppingTimesSaviZ")
  expectUnchangedGenerator(
    designSaviLogrank(hrMin=0.5, power=0.8, alternative="less", nSim=10,
                      seed=1, pb=FALSE),
    "designSaviLogrank")
})

test_that("A seed still fixes the result, and no seed still uses the session", {
  first <- designSaviT(deltaMin=0.7, power=0.8, nSim=30, seed=4, pb=FALSE)
  second <- designSaviT(deltaMin=0.7, power=0.8, nSim=30, seed=4, pb=FALSE)

  expect_equal(first$nPlan, second$nPlan)
  expect_equal(first$bootObjN1Plan$data, second$bootObjN1Plan$data)
  expect_equal(first$nPlanTwoSe, second$nPlanTwoSe)

  # Without a seed the generator of the session is used and moves on
  set.seed(9)
  withoutSeed <- generateNormalData(nPlan=4, nSim=1, deltaTrue=0)
  afterwards <- runif(1)

  set.seed(9)
  expect_equal(generateNormalData(nPlan=4, nSim=1, deltaTrue=0), withoutSeed)

  set.seed(9)
  expect_false(isTRUE(all.equal(runif(1), afterwards)))
})

test_that("preserveSeedOnExit restores only once, at the outermost call", {
  inner <- function(seed=NULL) {
    preserveSeedOnExit(seed)

    if (!is.null(seed))
      set.seed(seed)

    rnorm(1)
  }

  outer <- function(seed=NULL) {
    preserveSeedOnExit(seed)
    first <- inner(seed)

    # Continues the seeded stream of the inner function
    c(first, rnorm(1))
  }

  set.seed(5)
  expected <- rnorm(2)

  expect_equal(outer(seed=5), expected)
  expect_equal(outer(seed=5), expected)

  # An error does not leave the package in the preserving state
  failing <- function(seed=NULL) {
    preserveSeedOnExit(seed)
    stop("some error")
  }

  expect_error(failing(seed=1))
  expect_true(preserveSeedOnExit(1, envir=environment()))
})

test_that("The progress bar can be silenced and replaced", {
  silent <- createSaviProgressBar(FALSE)
  expect_silent(silent$update(0.5))
  expect_silent(silent$close())

  expect_output({
    textBar <- createSaviProgressBar(TRUE, title="Test", delay=0)
    textBar$update(1)
    textBar$close()
  })

  calls <- character(0)

  oldOptions <- options(safestats.progressBar=function(title) {
    calls <<- c(calls, paste("open", title))

    list(update=function(fraction) calls <<- c(calls, "update"),
         close=function() calls <<- c(calls, "close"))
  })
  on.exit(options(oldOptions))

  # No console output, and the front end is told about the progress
  expect_silent(
    designSaviZ(meanDiffMin=0.7, power=0.8, nSim=5, seed=1, pb=TRUE)
  )

  expect_true(any(grepl("^open", calls)))
  expect_true(sum(calls=="update") >= 5)
  expect_true("close" %in% calls)

  options(safestats.progressBar="not a function")
  expect_output({someBar <- createSaviProgressBar(TRUE, delay=0); someBar$update(1); someBar$close()})
})
