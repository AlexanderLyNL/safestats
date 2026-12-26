# Simulated stopping times of the one-way anova and ancova -----
#
# The e-value of saviAncovaStat() is computed for many simulated studies at
# once. With tau^2 = g/2 the prior N(0, g J) on the mean differences with the
# first group is that of independent group effects with variance tau^2, and
# the e-value can be written in terms of sums per group:
#
#   C = D'Z (group sums of the constant and the covariates), Lambda =
#   diag(1 + tau^2 n_k), b = D'Y - C (Z'Z)^{-1} Z'Y, S = Z'Z - tau^2 C'
#   Lambda^{-1} C, u = C' Lambda^{-1} b
#
#   log|G| = sum_k log(Lambda_k) + log|S| - log|Z'Z|
#   g b' G^{-1} J b = tau^2 (sum_k b_k^2/Lambda_k + tau^2 u' S^{-1} u)
#
# Thus, per study only matrices of the size of the nuisance part (1+p) are
# solved, and all studies are updated together after each observation.

#' Helper function: Solves many small symmetric positive definite systems
#'
#' Cholesky decomposition and solve of A x = b for a stack of matrices, with
#' all operations vectorised over the stack.
#'
#' @param A numeric array of dimension nStack by m by m, each slice
#' \code{A[i, , ]} symmetric.
#' @param b numeric matrix of dimension nStack by m.
#'
#' @returns a list with x (nStack by m matrix), logDet (the log determinants)
#' and ok (logical, \code{FALSE} for slices that are not positive definite,
#' of which x and logDet should not be used).
#' @keywords internal
#'
#' @examples
#' A <- array(0, dim=c(2, 2, 2))
#' A[1, , ] <- matrix(c(2, 1, 1, 3), 2)
#' A[2, , ] <- matrix(c(4, 0, 0, 1), 2)
#' b <- rbind(c(1, 2), c(3, 4))
#' res <- safestats:::solveSymmetricStack(A, b)
#' res$x[1, ]
#' solve(A[1, , ], b[1, ])
solveSymmetricStack <- function(A, b) {
  nStack <- dim(A)[1L]
  m <- dim(A)[2L]

  cholFactor <- array(0, dim=c(nStack, m, m))
  ok <- rep(TRUE, nStack)
  logDet <- numeric(nStack)

  for (j in seq_len(m)) {
    pivot <- A[, j, j]

    for (k in seq_len(j-1L))
      pivot <- pivot - cholFactor[, j, k]^2

    bad <- !is.finite(pivot) | pivot <= 1e-10*abs(A[, j, j]) | pivot <= 0
    ok[bad] <- FALSE
    pivot[bad] <- 1

    diagNow <- sqrt(pivot)
    cholFactor[, j, j] <- diagNow
    logDet <- logDet + 2*log(diagNow)

    for (i in seq_len(m)[-seq_len(j)]) {
      entry <- A[, i, j]

      for (k in seq_len(j-1L))
        entry <- entry - cholFactor[, i, k]*cholFactor[, j, k]

      cholFactor[, i, j] <- entry/diagNow
    }
  }

  # Forward and backward substitution
  x <- matrix(0, nrow=nStack, ncol=m)

  for (j in seq_len(m)) {
    entry <- b[, j]

    for (k in seq_len(j-1L))
      entry <- entry - cholFactor[, j, k]*x[, k]

    x[, j] <- entry/cholFactor[, j, j]
  }

  for (j in rev(seq_len(m))) {
    entry <- x[, j]

    for (k in seq_len(m)[-seq_len(j)])
      entry <- entry - cholFactor[, k, j]*x[, k]

    x[, j] <- entry/cholFactor[, j, j]
  }

  list("x"=x, "logDet"=logDet, "ok"=ok)
}

#' Helper function: The running sums of many simulated one-way studies
#'
#' @param nStudies integer, the number of studies.
#' @param K integer, the number of groups.
#' @param p integer, the number of covariates.
#'
#' @returns a list with the running sums, all zero.
#' @keywords internal
#'
#' @examples
#' str(safestats:::constructOneWaySimState(nStudies=2, K=3, p=1))
constructOneWaySimState <- function(nStudies, K, p) {
  list("nObs"=0L,
       "n"=matrix(0, nrow=nStudies, ncol=K),
       "sumY"=matrix(0, nrow=nStudies, ncol=K),
       "sumX"=array(0, dim=c(nStudies, K, p)),
       "crossZ"=array(0, dim=c(nStudies, p+1L, p+1L)),
       "crossZY"=matrix(0, nrow=nStudies, ncol=p+1L),
       "sumYY"=numeric(nStudies))
}

#' Helper function: Adds one observation to each simulated one-way study
#'
#' @param state a list made by \code{constructOneWaySimState}.
#' @param group integer vector, the group of the new observation of each
#' study.
#' @param outcome numeric vector, the new outcome of each study.
#' @param covariates numeric matrix with one row per study and one column
#' per covariate, or \code{NULL} without covariates.
#'
#' @returns the updated state.
#' @keywords internal
#'
#' @examples
#' state <- safestats:::constructOneWaySimState(nStudies=2, K=3, p=0)
#' state <- safestats:::addOneWaySimObservation(state, group=c(1, 3), outcome=c(0.2, 1))
#' state$n
addOneWaySimObservation <- function(state, group, outcome, covariates=NULL) {
  nStudies <- length(outcome)
  p <- dim(state[["sumX"]])[3L]
  index <- cbind(seq_len(nStudies), group)

  state[["nObs"]] <- state[["nObs"]] + 1L
  state[["n"]][index] <- state[["n"]][index] + 1
  state[["sumY"]][index] <- state[["sumY"]][index] + outcome
  state[["sumYY"]] <- state[["sumYY"]] + outcome^2

  # Note: z = (1, covariates)
  state[["crossZ"]][, 1L, 1L] <- state[["crossZ"]][, 1L, 1L] + 1
  state[["crossZY"]][, 1L] <- state[["crossZY"]][, 1L] + outcome

  for (j in seq_len(p)) {
    xj <- covariates[, j]
    indexJ <- cbind(index, j)

    state[["sumX"]][indexJ] <- state[["sumX"]][indexJ] + xj
    state[["crossZY"]][, j+1L] <- state[["crossZY"]][, j+1L] + xj*outcome
    state[["crossZ"]][, 1L, j+1L] <- state[["crossZ"]][, j+1L, 1L] <-
      state[["crossZ"]][, 1L, j+1L] + xj

    for (i in seq_len(j)) {
      state[["crossZ"]][, i+1L, j+1L] <- state[["crossZ"]][, j+1L, i+1L] <-
        state[["crossZ"]][, i+1L, j+1L] + covariates[, i]*xj
    }
  }

  return(state)
}

#' Helper function: Keeps a subset of the simulated one-way studies
#'
#' @param state a list made by \code{constructOneWaySimState}.
#' @param keep logical or integer vector, the studies to keep.
#'
#' @returns the state of the kept studies.
#' @keywords internal
#'
#' @examples
#' state <- safestats:::constructOneWaySimState(nStudies=3, K=2, p=1)
#' dim(safestats:::subsetOneWaySimState(state, c(TRUE, FALSE, TRUE))$n)
subsetOneWaySimState <- function(state, keep) {
  state[["n"]] <- state[["n"]][keep, , drop=FALSE]
  state[["sumY"]] <- state[["sumY"]][keep, , drop=FALSE]
  state[["sumX"]] <- state[["sumX"]][keep, , , drop=FALSE]
  state[["crossZ"]] <- state[["crossZ"]][keep, , , drop=FALSE]
  state[["crossZY"]] <- state[["crossZY"]][keep, , drop=FALSE]
  state[["sumYY"]] <- state[["sumYY"]][keep]

  return(state)
}

#' Helper function: The log e-values of many simulated one-way studies
#'
#' The e-value of \code{\link{saviAncovaStat}()} for each study of the state,
#' computed from the sums per group, see the top of the file
#' \code{oneWayDesignSim.R}. As for the test the e-value is one, thus its
#' logarithm zero, as long as there are fewer than p + 2 observations, or the
#' covariates are collinear.
#'
#' @param state a list made by \code{constructOneWaySimState}.
#' @param parameter numeric > 0, the parameter g.
#' @param sigma numeric > 0 if the standard deviation is known, otherwise
#' \code{NULL}.
#'
#' @returns numeric vector, the log e-value of each study.
#' @keywords internal
#'
#' @examples
#' state <- safestats:::constructOneWaySimState(nStudies=1, K=2, p=0)
#' y <- c(0.1, 1.2, -0.3, 1.9, 0.4, 1.1)
#' g <- c(1, 2, 1, 2, 1, 2)
#' for (i in 1:6)
#'   state <- safestats:::addOneWaySimObservation(state, group=g[i], outcome=y[i])
#'
#' safestats:::computeOneWaySimLogE(state, parameter=0.25)
#' designObj <- designSaviAnova(deltaMin=0.5, K=2)
#' saviAnovaOne(y ~ factor(g), data=data.frame(y=y, g=g), designObj=designObj)$logEValue
computeOneWaySimLogE <- function(state, parameter, sigma=NULL) {
  nMat <- state[["n"]]
  nStudies <- nrow(nMat)
  K <- ncol(nMat)
  p <- dim(state[["sumX"]])[3L]
  nObs <- state[["nObs"]]

  result <- numeric(nStudies)

  if (nObs < p + 2L || nStudies==0L)
    return(result)

  tauSq <- unname(parameter)/2
  crossZ <- state[["crossZ"]]
  crossZY <- state[["crossZY"]]

  nuisanceFit <- solveSymmetricStack(crossZ, crossZY)
  betaHat <- nuisanceFit[["x"]]
  ok <- nuisanceFit[["ok"]]

  rss0 <- state[["sumYY"]] - rowSums(crossZY*betaHat)

  # b = D'Y - C betaHat, with C = (n, group sums of the covariates)
  b <- state[["sumY"]] - nMat*betaHat[, 1L]

  for (j in seq_len(p))
    b <- b - state[["sumX"]][, , j]*betaHat[, j+1L]

  lambda <- 1 + tauSq*nMat
  bScaled <- b/lambda

  # u = C' Lambda^{-1} b and S = Z'Z - tau^2 C' Lambda^{-1} C
  u <- matrix(0, nrow=nStudies, ncol=p+1L)
  shrunk <- crossZ

  groupSums <- function(j) if (j==1L) nMat else matrix(state[["sumX"]][, , j-1L], nrow=nStudies)

  for (j in seq_len(p+1L)) {
    columnJ <- groupSums(j)
    u[, j] <- rowSums(columnJ*bScaled)

    for (i in seq_len(j)) {
      entry <- tauSq*rowSums(groupSums(i)*columnJ/lambda)
      shrunk[, i, j] <- shrunk[, i, j] - entry

      if (i != j)
        shrunk[, j, i] <- shrunk[, j, i] - entry
    }
  }

  shrunkFit <- solveSymmetricStack(shrunk, u)
  ok <- ok & shrunkFit[["ok"]]

  quadForm <- tauSq*(rowSums(b*bScaled) + tauSq*rowSums(u*shrunkFit[["x"]]))
  logDet <- rowSums(log(lambda)) + shrunkFit[["logDet"]] - nuisanceFit[["logDet"]]

  if (is.null(sigma)) {
    ok <- ok & is.finite(rss0) & rss0 > 0 & (rss0 - quadForm) > 0
    logE <- suppressWarnings(
      -logDet/2 + (nObs-p-1)/2*(log(rss0) - log(rss0 - quadForm)))
  } else {
    logE <- -logDet/2 + quadForm/(2*sigma^2)
  }

  ok <- ok & is.finite(logE)
  result[ok] <- logE[ok]

  return(result)
}

#' The log e-values of simulated one-way studies after each observation
#'
#' Computes the sample paths of the e-values of the savi one-way anova or
#' ancova for many data sets at once, for instance those of
#' \code{\link{generateAnovaData}()} with \code{nSim > 1}. Per data set the
#' result equals the e-values of \code{\link{saviAnovaOne}()} or
#' \code{\link{saviAncovaOne}()} with \code{sequential=TRUE}.
#'
#' @param x a 'saviSimData' object, or a data frame of
#' \code{\link{generateAnovaData}()}.
#' @param parameter numeric > 0, the parameter g, or a design object of
#' \code{\link{designSaviAnova}()} or \code{\link{designSaviAncova}()}.
#' @param sigma numeric > 0 if the standard deviation is taken to be known,
#' otherwise \code{NULL} (default).
#'
#' @returns a matrix with one row per data set and one column per
#' observation, with the log e-values.
#' @export
#'
#' @examples
#' sims <- generateAncovaData(n=20, K=3, deltaTrue=0.8, nSim=5, seed=1)
#' designObj <- designSaviAncova(deltaMin=0.8, K=3, p=1)
#' logEPaths <- computeOneWayLogEPaths(sims, designObj)
#' dim(logEPaths)
#'
#' # The same as the test on one of the data sets
#' res <- saviAncovaOne(outcome ~ group + covariate1, data=as.data.frame(sims, sim=2),
#'                      designObj=designObj, sequential=TRUE)
#' all.equal(logEPaths[2, ], log(res$eValueVec))
computeOneWayLogEPaths <- function(x, parameter, sigma=NULL) {
  if (inherits(parameter, "saviDesign"))
    parameter <- parameter[["parameter"]]

  if (is.data.frame(x)) {
    covariateNames <- setdiff(names(x), c("outcome", "group"))
    covariates <- if (length(covariateNames) > 0L)
      array(as.matrix(x[, covariateNames, drop=FALSE]),
            dim=c(1L, nrow(x), length(covariateNames)))

    x <- list("outcome"=matrix(x[["outcome"]], nrow=1L),
              "group"=matrix(as.integer(x[["group"]]), nrow=1L),
              "covariates"=covariates,
              "groupNames"=levels(x[["group"]]))
  } else if (!inherits(x, "saviSimData")) {
    saviStop("x should be a 'saviSimData' object or a data frame of ",
             "generateAnovaData().")
  }

  outcome <- x[["outcome"]]
  group <- x[["group"]]
  covariates <- x[["covariates"]]

  nStudies <- nrow(outcome)
  nTotal <- ncol(outcome)
  p <- if (is.null(covariates)) 0L else dim(covariates)[3L]

  state <- constructOneWaySimState(nStudies, "K"=length(x[["groupNames"]]), "p"=p)
  result <- matrix(0, nrow=nStudies, ncol=nTotal)

  for (j in seq_len(nTotal)) {
    state <- addOneWaySimObservation(
      state, "group"=group[, j], "outcome"=outcome[, j],
      "covariates"=if (p > 0L) matrix(covariates[, j, ], nrow=nStudies))

    result[, j] <- computeOneWaySimLogE(state, "parameter"=parameter, "sigma"=sigma)
  }

  return(result)
}

#' Helper function: Random groups in order of arrival
#'
#' @param nStudies integer, the number of studies.
#' @param nTotal integer, the number of participants per study.
#' @param prob numeric vector of length K, the allocation probabilities.
#' @param allocation "simple" for independent assignments, "block" for
#' permuted blocks of K (equal probabilities only).
#'
#' @returns an nStudies by nTotal integer matrix.
#' @keywords internal
#'
#' @examples
#' safestats:::sampleOneWayGroups(2, 9, prob=rep(1/3, 3), allocation="block")
sampleOneWayGroups <- function(nStudies, nTotal, prob, allocation=c("simple", "block")) {
  allocation <- match.arg(allocation)
  K <- length(prob)

  if (allocation=="simple")
    return(matrix(sample.int(K, size=nStudies*nTotal, replace=TRUE, prob=prob),
                  nrow=nStudies, ncol=nTotal))

  nBlocks <- ceiling(nTotal/K)
  uniforms <- matrix(stats::runif(K*nBlocks*nStudies), nrow=K)
  groups <- matrix(apply(uniforms, 2L, order), nrow=nStudies, ncol=nBlocks*K,
                   byrow=TRUE)

  groups[, seq_len(nTotal), drop=FALSE]
}

#' Helper function: Simulates stopping times of the one-way anova or ancova
#'
#' The engine of \code{\link{sampleStoppingTimesSaviAncova}()}: the studies
#' are generated and analysed in chunks of observations, all studies at
#' once, and studies that have stopped are dropped.
#'
#' @inheritParams sampleStoppingTimesSaviAncova
#' @param standardisedMeans numeric vector of length K, the true means in
#' units of sigma.
#' @param prob numeric vector of length K, the allocation probabilities.
#' @param minStoppedFraction numeric in (0, 1], the sampling ends once this
#' fraction of the studies has stopped. Default 1: until nMax.
#' @param randomParts optional list with group (nSim by nMax integer
#' matrix), noise (nSim by nMax matrix) and covariates (nSim by nMax by p
#' array or \code{NULL}), to use instead of new draws. With it different
#' effects can be compared on the same random numbers.
#' @param chunkSize integer, the number of observations per chunk.
#'
#' @returns a list as returned by \code{\link{sampleStoppingTimesSaviAncova}()}.
#' @keywords internal
#'
#' @examples
#' res <- safestats:::simulateOneWayStopping(
#'   standardisedMeans=c(0, 0, 1), parameter=0.5, nMax=100, nSim=20,
#'   prob=rep(1/3, 3), pb=FALSE)
#' res$stoppingTimes
simulateOneWayStopping <- function(standardisedMeans, parameter, p=0L,
                                   alpha=0.05, sigmaKnown=FALSE, nMax=1000L,
                                   prob, allocation="simple", nSim=1000L,
                                   wantSamplePaths=TRUE,
                                   wantEValuesAtNMax=FALSE,
                                   minStoppedFraction=1, randomParts=NULL,
                                   chunkSize=100L, pb=FALSE) {
  K <- length(standardisedMeans)
  nMax <- as.integer(nMax)
  nSim <- as.integer(nSim)
  threshold <- log(1/alpha)
  sigma <- if (sigmaKnown) 1

  if (allocation=="block")
    chunkSize <- K*ceiling(chunkSize/K)

  stoppingTimes <- rep(NA_integer_, nSim)
  eValuesStopped <- numeric(nSim)
  groupCountsStopped <- matrix(NA_real_, nrow=nSim, ncol=K)
  lastLogE <- numeric(nSim)
  pathChunks <- list()

  ids <- seq_len(nSim)
  state <- constructOneWaySimState(nSim, "K"=K, "p"=p)
  nDone <- 0L

  pbSavi <- createSaviProgressBar(pb, title="Savi test threshold crossing")

  while (nDone < nMax && length(ids) > 0L &&
         (wantEValuesAtNMax || mean(!is.na(stoppingTimes)) < minStoppedFraction)) {
    nNow <- min(chunkSize, nMax-nDone)
    nActive <- length(ids)
    columns <- nDone + seq_len(nNow)

    if (is.null(randomParts)) {
      groupChunk <- sampleOneWayGroups(nActive, nNow, "prob"=prob, "allocation"=allocation)
      covariateChunk <- if (p > 0L)
        array(stats::rnorm(nActive*nNow*p), dim=c(nActive, nNow, p))
      noiseChunk <- matrix(stats::rnorm(nActive*nNow), nrow=nActive, ncol=nNow)
    } else {
      groupChunk <- randomParts[["group"]][ids, columns, drop=FALSE]
      covariateChunk <- if (p > 0L)
        randomParts[["covariates"]][ids, columns, , drop=FALSE]
      noiseChunk <- randomParts[["noise"]][ids, columns, drop=FALSE]
    }

    outcomeChunk <- matrix(standardisedMeans[groupChunk], nrow=nActive) + noiseChunk
    pathChunk <- if (wantSamplePaths) matrix(NA_real_, nrow=nSim, ncol=nNow)
    stoppedNow <- !is.na(stoppingTimes[ids])

    for (j in seq_len(nNow)) {
      state <- addOneWaySimObservation(
        state, "group"=groupChunk[, j], "outcome"=outcomeChunk[, j],
        "covariates"=if (p > 0L) matrix(covariateChunk[, j, ], nrow=nActive))

      logE <- computeOneWaySimLogE(state, "parameter"=parameter, "sigma"=sigma)

      if (wantSamplePaths)
        pathChunk[ids[!stoppedNow], j] <- exp(logE[!stoppedNow])

      newlyStopped <- !stoppedNow & logE >= threshold

      if (any(newlyStopped)) {
        stoppedIds <- ids[newlyStopped]
        stoppingTimes[stoppedIds] <- nDone + j
        eValuesStopped[stoppedIds] <- exp(logE[newlyStopped])
        groupCountsStopped[stoppedIds, ] <- state[["n"]][newlyStopped, ]
        stoppedNow[newlyStopped] <- TRUE
      }
    }

    lastLogE[ids] <- logE
    nDone <- nDone + nNow

    if (wantSamplePaths)
      pathChunks[[length(pathChunks)+1L]] <- pathChunk

    # Note: Studies that have stopped are dropped, unless their e-value at
    # nMax is wanted
    if (!wantEValuesAtNMax && any(stoppedNow)) {
      state <- subsetOneWaySimState(state, !stoppedNow)
      ids <- ids[!stoppedNow]
    }

    pbSavi[["update"]](max(nDone/nMax, mean(!is.na(stoppingTimes))))
  }

  pbSavi[["close"]]()

  notStopped <- is.na(stoppingTimes)
  breakVector <- Matrix::sparseVector(x=rep(1, sum(notStopped)),
                                      i=which(notStopped), length=nSim)

  # Note: As for the other tests, a study that did not stop gets the last
  # sample size, and is marked in the breakVector
  stoppingTimes[notStopped] <- nDone
  eValuesStopped[notStopped] <- exp(lastLogE[notStopped])

  list("parameter"=parameter, "stoppingTimes"=stoppingTimes,
       "breakVector"=breakVector, "eValuesStopped"=eValuesStopped,
       "eValuesAtNMax"=if (wantEValuesAtNMax) exp(lastLogE),
       "samplePaths"=if (wantSamplePaths) do.call(cbind, pathChunks),
       "groupCountsStopped"=groupCountsStopped, "nSampled"=nDone,
       "allocation"=list("groupOrder"=integer(nDone),
                         "stoppingTimes"=stoppingTimes,
                         "type"=allocation, "prob"=prob))
}

#' Helper function: Checks and completes the allocation probabilities
#'
#' @param ratio numeric vector of length K with positive entries, or
#' \code{NULL} for equal allocation.
#' @param K integer, the number of groups.
#' @param allocation "simple" or "block".
#'
#' @returns numeric vector of length K that sums to one.
#' @keywords internal
#'
#' @examples
#' safestats:::checkOneWayAllocation(c(2, 1, 1), K=3, allocation="simple")
checkOneWayAllocation <- function(ratio=NULL, K, allocation="simple") {
  if (is.null(ratio))
    return(rep(1/K, K))

  if (!is.numeric(ratio) || length(ratio) != K || anyNA(ratio) || any(ratio <= 0))
    saviStop("ratio should hold K=", K, " positive numbers: the relative ",
             "sizes of the groups.")

  prob <- ratio/sum(ratio)

  if (allocation=="block" && !isTRUE(all.equal(prob, rep(1/K, K))))
    saviStop('allocation="block" needs equal allocation. Use ',
             'allocation="simple" for unequal group sizes.')

  return(prob)
}

#' Simulate stopping times for the savi one-way anova and ancova
#'
#' Simulates studies with K groups in which the participants arrive one by
#' one and are assigned to a group at random, computes the e-value after
#' each participant, and records the total sample size at which it first
#' reaches 1/alpha. \code{sampleStoppingTimesSaviAnova()} is the same
#' function without covariates.
#'
#' Each simulated study draws its own allocation sequence and covariates.
#' The stopping times thus describe the design averaged over these, which is
#' what holds before the study starts.
#'
#' The distribution of the e-value of the ancova does not depend on the
#' slopes of the covariates, on their correlation, or on the baseline mean,
#' as long as the covariates are normal and unrelated to the groups, which
#' holds under randomisation. Therefore only their number p is needed, and
#' the studies are simulated with independent standard normal covariates
#' without effect, and with residual standard deviation one.
#'
#' @inheritParams designSaviAnova
#' @param p integer >= 0, the number of covariates. Default 1, and 0 for
#' \code{sampleStoppingTimesSaviAnova()}.
#' @param deltaTrue the true standardised effect with which the data are
#' simulated: a single number with K, or a vector of length K-1, see
#' \code{\link{generateAnovaData}()}.
#' @param cohensF,etaSq the true effect as Cohen's f or as (partial) eta
#' squared, instead of deltaTrue, see
#' \code{\link{computeAnovaEffectSizes}()}.
#' @param deltaMin the minimal relevant standardised effect that sets the
#' parameter g if \code{parameter} is not given. Default \code{NULL} for
#' deltaTrue.
#' @param parameter optional numeric > 0, the parameter g.
#' @param nMax integer, the largest total sample size of a study.
#' @param ratio numeric vector of length K, the relative sizes of the
#' groups, that is, the allocation probabilities up to a constant. Default
#' \code{NULL} for equal allocation.
#' @param wantSamplePaths logical, if \code{TRUE} (default) the e-values of
#' each study up to its stopping time are returned.
#' @param wantEValuesAtNMax logical, if \code{TRUE} all studies are also
#' continued to nMax and their e-values there are returned. Default
#' \code{FALSE}.
#' @param ... for \code{sampleStoppingTimesSaviAnova()}: the arguments of
#' \code{sampleStoppingTimesSaviAncova()}, without p.
#'
#' @returns a list with
#' \describe{
#'   \item{stoppingTimes}{the total sample size at which each study stopped,
#'   and nMax for studies that did not stop.}
#'   \item{breakVector}{1 for studies that did not stop, 0 otherwise.}
#'   \item{eValuesStopped}{the e-values at the stopping times.}
#'   \item{eValuesAtNMax}{if wanted, the e-values at nMax.}
#'   \item{samplePaths}{if wanted, an nSim by nMax matrix with the e-values
#'   up to the stopping times.}
#'   \item{groupCountsStopped}{an nSim by K matrix with the group sizes at
#'   the stopping times, \code{NA} for studies that did not stop.}
#'   \item{parameter, allocation, standardisedMeans}{the settings.}
#' }
#' @export
#'
#' @examples
#' res <- sampleStoppingTimesSaviAnova(deltaTrue=0.8, K=3, nMax=300,
#'                                     nSim=100, seed=1)
#' # The proportion of studies that stopped, and when
#' mean(res$breakVector==0)
#' quantile(res$stoppingTimes, 0.8)
#'
#' # With two covariates
#' res <- sampleStoppingTimesSaviAncova(deltaTrue=0.8, K=3, p=2, nMax=300,
#'                                      nSim=100, seed=1)
#' colMeans(res$groupCountsStopped, na.rm=TRUE)
sampleStoppingTimesSaviAncova <- function(
    deltaTrue=NULL, K=NULL, p=1L, alpha=0.05, deltaMin=NULL, deltaMinRule=c("worstCase", "oneGroup"),
    parameter=NULL, sigmaKnown=FALSE, nMax=1000L, ratio=NULL, allocation=c("simple", "block"),
    nSim=1000L, wantSamplePaths=TRUE, wantEValuesAtNMax=FALSE, seed=NULL, pb=TRUE,
    cohensF=NULL, etaSq=NULL) {
  deltaMinRule <- match.arg(deltaMinRule)
  allocation <- match.arg(allocation)

  checkSaviInput(alpha > 0, alpha < 1, nMax >= 1, nSim >= 1, p >= 0, length(p)==1)

  if (is.null(K) && length(deltaTrue) > 1L)
    K <- length(deltaTrue)+1L

  if (is.null(K) && length(ratio) > 1L)
    K <- length(ratio)

  if (is.null(K))
    saviStop("Please provide the number of groups K.")

  prob <- checkOneWayAllocation(ratio, "K"=K, "allocation"=allocation)

  trueSizes <- computeAnovaEffectSizes("deltaMin"=deltaTrue, "cohensF"=cohensF, "etaSq"=etaSq,
                                       "K"=K, "deltaMinRule"=deltaMinRule, "prob"=prob)
  standardisedMeans <- trueSizes[["standardisedMeans"]]

  if (is.null(parameter)) {
    # Note: Without deltaMin the test is designed for the true effect
    if (is.null(deltaMin))
      deltaMin <- if (trueSizes[["esType"]]=="deltaMin") deltaTrue else trueSizes[["deltaVec"]]

    parameter <- computeGAnova("deltaMin"=deltaMin, "K"=K, "sigmaKnown"=sigmaKnown, "p"=p,
                               "deltaMinRule"=deltaMinRule)[["parameter"]]
  }

  if (length(parameter) != 1L || parameter <= 0)
    saviStop("The parameter g must be positive")

  preserveSeedOnExit(seed)

  if (!is.null(seed))
    set.seed(seed)

  result <- simulateOneWayStopping(
    "standardisedMeans"=standardisedMeans, "parameter"=unname(parameter), "p"=as.integer(p),
    "alpha"=alpha, "sigmaKnown"=sigmaKnown, "nMax"=nMax, "prob"=prob, "allocation"=allocation,
    "nSim"=nSim, "wantSamplePaths"=wantSamplePaths, "wantEValuesAtNMax"=wantEValuesAtNMax,
    "pb"=pb)

  result[["standardisedMeans"]] <- standardisedMeans
  return(result)
}

#' @rdname sampleStoppingTimesSaviAncova
#' @export
sampleStoppingTimesSaviAnova <- function(deltaTrue=NULL, ...) {
  if ("p" %in% names(list(...)))
    saviStop("The anova has no covariates: use sampleStoppingTimesSaviAncova() ",
             "for p > 0.")

  sampleStoppingTimesSaviAncova("deltaTrue"=deltaTrue, ..., "p"=0L)
}

# The design scenarios -----

#' Helper function: The planned sample size of a savi one-way design
#' (scenario 1.a)
#'
#' Simulates stopping times until enough studies have stopped, and takes
#' the power-quantile as the planned total sample size.
#'
#' @inheritParams sampleStoppingTimesSaviAncova
#' @inheritParams simulateOneWayStopping
#' @param power numeric in (0, 1), the targeted power.
#' @param nBoot integer, the number of bootstrap samples for the standard
#' errors.
#' @param highN integer, the largest total sample size that is tried.
#'
#' @returns a list with the fields of the design.
#' @keywords internal
#'
#' @examples
#' res <- safestats:::computeNPlanSaviOneWay(
#'   standardisedMeans=c(0, 0, 1), parameter=2/3, power=0.8,
#'   prob=rep(1/3, 3), nSim=50, nBoot=50, pb=FALSE)
#' res$nPlan
computeNPlanSaviOneWay <- function(standardisedMeans, parameter, power, p=0L,
                                   alpha=0.05, sigmaKnown=FALSE, prob,
                                   allocation="simple", nSim=1000L,
                                   nBoot=nSim, highN=1e4L,
                                   wantSamplePaths=TRUE, pb=FALSE) {
  # Note: Sampling ends once clearly more than the targeted fraction of the
  # studies has stopped: later stopping times do not affect the quantile
  samplingResult <- simulateOneWayStopping(
    "standardisedMeans"=standardisedMeans, "parameter"=parameter, "p"=p,
    "alpha"=alpha, "sigmaKnown"=sigmaKnown, "nMax"=highN, "prob"=prob,
    "allocation"=allocation, "nSim"=nSim, "wantSamplePaths"=wantSamplePaths,
    "minStoppedFraction"=power + (1-power)/2, "pb"=pb)

  times <- samplingResult[["stoppingTimes"]]
  stoppedFraction <- mean(as.numeric(samplingResult[["breakVector"]])==0)

  if (stoppedFraction < power)
    saviStop("Only ", round(100*stoppedFraction), "% of the simulated studies ",
             "stopped within a total sample size of highN=", highN, ", which ",
             "is less than the targeted power. Increase highN, or the ",
             "minimal effect size.")

  bootObjN1Plan <- computeBootObj("values"=times, "objType"="nPlan",
                                  "power"=power, "nBoot"=nBoot)

  # Note: The planned total is rounded up to whole participants per group
  nPlan <- ceiling(ceiling(bootObjN1Plan[["t0"]])*prob - 1e-8)
  names(nPlan) <- paste0("n", seq_along(nPlan), "Plan")
  nPlanTotal <- sum(nPlan)

  bootObjN1Mean <- computeBootObj("values"=times, "objType"="nMean",
                                  "nPlan"=nPlanTotal, "nBoot"=nBoot)

  list("nPlan"=nPlan, "nPlanTotal"=nPlanTotal,
       "nPlanTwoSe"=2*bootObjN1Plan[["bootSe"]],
       "nMean"=ceiling(bootObjN1Mean[["t0"]]),
       "nMeanTwoSe"=2*bootObjN1Mean[["bootSe"]],
       "power"=power, "nPlanBatch"=samplingResult[["nSampled"]],
       "bootObjN1Plan"=bootObjN1Plan, "bootObjN1Mean"=bootObjN1Mean,
       "samplePaths"=samplingResult[["samplePaths"]],
       "breakVector"=samplingResult[["breakVector"]],
       "allocation"=samplingResult[["allocation"]],
       "groupCountsStopped"=samplingResult[["groupCountsStopped"]])
}

#' Helper function: The power of a savi one-way design (scenario 2)
#'
#' @inheritParams computeNPlanSaviOneWay
#' @param nPlan numeric vector of length K, the planned sample sizes of the
#' groups.
#'
#' @returns a list with the fields of the design.
#' @keywords internal
#'
#' @examples
#' res <- safestats:::computePowerSaviOneWay(
#'   standardisedMeans=c(0, 0, 1), parameter=2/3, nPlan=c(20, 20, 20),
#'   nSim=50, nBoot=50, pb=FALSE)
#' res$power
computePowerSaviOneWay <- function(standardisedMeans, parameter, nPlan, p=0L,
                                   alpha=0.05, sigmaKnown=FALSE,
                                   allocation="simple", nSim=1000L,
                                   nBoot=nSim, wantSamplePaths=TRUE,
                                   randomParts=NULL, pb=FALSE) {
  nPlanTotal <- as.integer(round(sum(nPlan)))
  prob <- nPlan/sum(nPlan)

  samplingResult <- simulateOneWayStopping(
    "standardisedMeans"=standardisedMeans, "parameter"=parameter, "p"=p,
    "alpha"=alpha, "sigmaKnown"=sigmaKnown, "nMax"=nPlanTotal, "prob"=prob,
    "allocation"=allocation, "nSim"=nSim, "wantSamplePaths"=wantSamplePaths,
    "wantEValuesAtNMax"=TRUE, "randomParts"=randomParts, "pb"=pb)

  times <- samplingResult[["stoppingTimes"]]
  times[Matrix::which(samplingResult[["breakVector"]] != 0)] <- Inf

  bootObjPower <- computeBootObj("values"=times, "objType"="power",
                                 "nPlan"=nPlanTotal, "nBoot"=nBoot)
  bootObjLogImpliedTarget <- computeBootObj(
    "values"=samplingResult[["eValuesAtNMax"]], "objType"="logImpliedTarget",
    "nBoot"=nBoot)

  stoppedTimes <- pmin(times, nPlanTotal)

  list("power"=bootObjPower[["t0"]],
       "powerTwoSe"=2*bootObjPower[["bootSe"]],
       "bootObjPower"=bootObjPower,
       "logImpliedTarget"=bootObjLogImpliedTarget[["t0"]],
       "logImpliedTargetTwoSe"=2*bootObjLogImpliedTarget[["bootSe"]],
       "bootObjLogImpliedTarget"=bootObjLogImpliedTarget,
       "nMean"=ceiling(mean(stoppedTimes)),
       "nMeanTwoSe"=2*stats::sd(stoppedTimes)/sqrt(length(stoppedTimes)),
       "nPlanTotal"=nPlanTotal, "nPlanBatch"=nPlanTotal,
       "samplePaths"=samplingResult[["samplePaths"]],
       "breakVector"=samplingResult[["breakVector"]],
       "allocation"=samplingResult[["allocation"]],
       "groupCountsStopped"=samplingResult[["groupCountsStopped"]])
}

#' Helper function: The minimal effect size of a savi one-way design
#' (scenario 3)
#'
#' Finds the standardised effect at which the planned sample sizes give the
#' targeted power. Each candidate effect sets its own parameter g, and is
#' evaluated on the same simulated allocations, covariates and noise, so
#' that the power is a smooth function of the effect.
#'
#' @inheritParams computePowerSaviOneWay
#' @inheritParams computeNPlanSaviOneWay
#' @inheritParams designSaviAnova
#' @param lowDelta,highDelta numeric, the range in which the minimal effect
#' size is searched.
#' @param tol numeric, the tolerance of the search on the scale of the
#' effect size.
#'
#' @returns a list with deltaMin, and the fields of the design at deltaMin.
#' @keywords internal
#'
#' @examples
#' res <- safestats:::computeEsMinSaviOneWay(
#'   nPlan=c(30, 30, 30), power=0.8, nSim=50, nBoot=50, pb=FALSE)
#' res$deltaMin
computeEsMinSaviOneWay <- function(nPlan, power, p=0L, alpha=0.05,
                                   sigmaKnown=FALSE,
                                   deltaMinRule="worstCase",
                                   allocation="simple", nSim=1000L,
                                   nBoot=nSim, lowDelta=0.01, highDelta=3,
                                   tol=1e-3, wantSamplePaths=TRUE, pb=FALSE) {
  K <- length(nPlan)
  nPlanTotal <- as.integer(round(sum(nPlan)))
  prob <- nPlan/sum(nPlan)

  randomParts <- list(
    "group"=sampleOneWayGroups(nSim, nPlanTotal, "prob"=prob, "allocation"=allocation),
    "covariates"=if (p > 0L) array(stats::rnorm(nSim*nPlanTotal*p),
                                   dim=c(nSim, nPlanTotal, p)),
    "noise"=matrix(stats::rnorm(nSim*nPlanTotal), nrow=nSim, ncol=nPlanTotal))

  computeParameter <- function(delta) {
    unname(suppressWarnings(computeGAnova(
      "deltaMin"=delta, "K"=K, "nPlan"=nPlan, "sigmaKnown"=sigmaKnown,
      "p"=p, "deltaMinRule"=deltaMinRule))[["parameter"]])
  }

  computePowerAt <- function(delta) {
    samplingResult <- simulateOneWayStopping(
      "standardisedMeans"=computeAnovaStandardisedMeans(delta, "K"=K, "deltaMinRule"=deltaMinRule),
      "parameter"=computeParameter(delta), "p"=p, "alpha"=alpha,
      "sigmaKnown"=sigmaKnown, "nMax"=nPlanTotal, "prob"=prob,
      "allocation"=allocation, "nSim"=nSim, "wantSamplePaths"=FALSE,
      "randomParts"=randomParts, "pb"=FALSE)

    mean(as.numeric(samplingResult[["breakVector"]])==0)
  }

  pbSavi <- createSaviProgressBar(pb, title="Savi minimal effect size")
  nEvaluations <- 0L

  target <- function(delta) {
    nEvaluations <<- nEvaluations + 1L
    pbSavi[["update"]](min(1, nEvaluations/20))
    computePowerAt(delta) - power
  }

  highValue <- target(highDelta)

  if (highValue < 0) {
    pbSavi[["close"]]()
    saviStop("The targeted power is not reached with the planned sample ",
             "sizes, even for an effect size of highDelta=", highDelta, ".")
  }

  lowValue <- target(lowDelta)

  deltaMin <- if (lowValue >= 0) lowDelta else
    stats::uniroot(target, interval=c(lowDelta, highDelta), "f.lower"=lowValue,
                   "f.upper"=highValue, tol=tol)[["root"]]

  pbSavi[["close"]]()

  parameter <- computeParameter(deltaMin)

  result <- computePowerSaviOneWay(
    "standardisedMeans"=computeAnovaStandardisedMeans(deltaMin, "K"=K, "deltaMinRule"=deltaMinRule),
    "parameter"=parameter, "nPlan"=nPlan, "p"=p, "alpha"=alpha,
    "sigmaKnown"=sigmaKnown, "allocation"=allocation, "nSim"=nSim,
    "nBoot"=nBoot, "wantSamplePaths"=wantSamplePaths,
    "randomParts"=randomParts, "pb"=FALSE)

  result[["deltaMin"]] <- deltaMin
  result[["parameter"]] <- parameter
  result[["powerSimulated"]] <- result[["power"]]
  result[["power"]] <- power

  return(result)
}
