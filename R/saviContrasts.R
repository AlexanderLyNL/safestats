# Marginal confidence sequences of the one-way anova and ancova -----

#' Helper function: Marginal confidence intervals of contrasts from the
#' confidence ellipsoid of the one-way anova or ancova
#'
#' The e-value of \code{\link{saviAncovaStat}()} for the null hypothesis that
#' the vector of (adjusted) mean differences with the first group equals
#' theta0 is the e-value of the data with the outcomes of group k shifted by
#' theta0_k. The set of all theta0 with an e-value below 1/alpha is a
#' confidence sequence, and an ellipsoid centred at the least-squares
#' estimate. The interval of a contrast a is the projection of the ellipsoid,
#' that is, a' estimate plus and minus a half-width. With A = nQZ, b = nQRZ,
#' G = I + g J A, and J the matrix with ones on the diagonal and 1/2
#' elsewhere:
#'
#' \itemize{
#'   \item sigma known: halfWidth^2 = sigma^2 (2 log(1/alpha) + log |G|)
#'   a' (A^(-1) + A^(-1) J^(-1) A^(-1)/g) a.
#'   \item sigma unknown: halfWidth^2 = (kappa-1) rss1 a' (A - kappa B)^(-1) a,
#'   with kappa = (|G|^(1/2)/alpha)^(2/(n-p-1)), B = (A^(-1) + g J)^(-1), and
#'   rss1 the residual sum of squares of the model with the groups. As long
#'   as A - kappa B is not positive definite the ellipsoid is unbounded and
#'   all intervals are the real line.
#' }
#'
#' The intervals are projections of one confidence set. Hence, they cover
#' simultaneously for all contrasts and all sample sizes with probability at
#' least 1-alpha. See \code{inst/notes/marginalConfSeqAnova.tex} for the
#' derivations.
#'
#' @inheritParams saviAncovaStat
#' @param contrastMatrix numeric matrix with K-1 columns, each row a contrast
#' of the mean differences with the first group.
#' @param alpha numeric in (0, 1), one minus the coverage.
#'
#' @returns a list with the vectors estimate, lower, upper and halfWidth, one
#' entry per contrast, and the logical bounded.
#' @keywords internal
#'
#' @examples
#' y <- c(rnorm(20), rnorm(20, mean=1), rnorm(20, mean=2))
#' groupingFactor <- factor(rep(1:3, each=20))
#' projStats <- computeAncovaProjections(y, groupingFactor)
#'
#' # Groups 2 and 3 minus group 1, and group 3 minus group 2
#' contrastMatrix <- rbind(c(1, 0), c(0, 1), c(-1, 1))
#'
#' safestats:::computeOneWayContrastIntervals(
#'   projStats$rss0, projStats$nQZ, projStats$nQRZ, n=projStats$n,
#'   parameter=0.25, alpha=0.05, contrastMatrix=contrastMatrix)
computeOneWayContrastIntervals <- function(rss0, nQZ, nQRZ, n, p=0L, parameter,
                                           alpha=0.05, sigma=NULL,
                                           contrastMatrix) {
  nQZ <- as.matrix(nQZ)
  nQRZ <- as.vector(nQRZ)
  contrastMatrix <- as.matrix(contrastMatrix)

  kMinOne <- length(nQRZ)
  nContrasts <- nrow(contrastMatrix)

  if (ncol(contrastMatrix) != kMinOne)
    saviStop("contrastMatrix should have K-1=", kMinOne, " columns.")

  g <- unname(parameter)

  result <- list("estimate"=rep(NA_real_, nContrasts),
                 "lower"=rep(-Inf, nContrasts), "upper"=rep(Inf, nContrasts),
                 "halfWidth"=rep(Inf, nContrasts), "bounded"=FALSE)

  # Note: Without an observation in each group, or with fewer observations
  # than nuisance parameters, the differences are not estimable
  if (n < p + 2L || any(!is.finite(nQZ)) || rcond(nQZ) < 1e-12)
    return(result)

  J <- matrix(1/2, nrow=kMinOne, ncol=kMinOne)
  diag(J) <- 1

  infoInverse <- solve(nQZ)
  thetaHat <- as.vector(infoInverse %*% nQRZ)

  result[["estimate"]] <- as.vector(contrastMatrix %*% thetaHat)

  logDetG <- as.numeric(determinant(diag(kMinOne) + g*(J %*% nQZ),
                                    logarithm=TRUE)[["modulus"]])
  threshold <- 2*log(1/alpha) + logDetG

  if (!is.null(sigma)) {
    # W^(-1) = A^(-1) + A^(-1) J^(-1) A^(-1) / g
    shapeInverse <- infoInverse + infoInverse %*% solve(J, infoInverse)/g
    radiusSquared <- sigma^2*threshold
  } else {
    rss1 <- rss0 - sum(nQRZ*thetaHat)
    df <- n - p - 1L

    if (!is.finite(rss1) || rss1 <= 0)
      return(result)

    kappa <- exp(threshold/df)

    # M = A - kappa B, with B = (A^(-1) + g J)^(-1)
    shapeMatrix <- nQZ - kappa*solve(infoInverse + g*J)
    shapeMatrix <- (shapeMatrix + t(shapeMatrix))/2

    minEigen <- min(eigen(shapeMatrix, symmetric=TRUE,
                          only.values=TRUE)[["values"]])

    # Note: Unbounded ellipsoid, thus, no information on any contrast yet
    if (!is.finite(kappa) || minEigen <= 1e-10*max(abs(diag(nQZ))))
      return(result)

    shapeInverse <- solve(shapeMatrix)
    radiusSquared <- (kappa - 1)*rss1
  }

  quadForms <- rowSums((contrastMatrix %*% shapeInverse)*contrastMatrix)
  halfWidth <- sqrt(radiusSquared*pmax(quadForms, 0))

  result[["halfWidth"]] <- halfWidth
  result[["lower"]] <- result[["estimate"]] - halfWidth
  result[["upper"]] <- result[["estimate"]] + halfWidth
  result[["bounded"]] <- TRUE

  return(result)
}

#' Marginal confidence sequences of the mean differences of a savi one-way
#' anova or ancova
#'
#' Gives an overview of the groups of \code{\link{saviAnovaOne}()} or
#' \code{\link{saviAncovaOne}()}: the estimates of the (adjusted) mean
#' differences with their confidence intervals. The intervals are the
#' projections of the confidence ellipsoid of the test, that is, of the set
#' of all vectors of mean differences that the e-value does not reject.
#'
#' The intervals hold simultaneously for all differences (in fact, for all
#' contrasts) and at all sample sizes: with probability at least
#' \code{ciValue} every interval covers its mean difference, whenever the data
#' are looked at. No correction for the number of differences is needed. If
#' an interval excludes zero, then the e-value of the test is at least
#' 1/alpha. The converse need not hold: the test can reject without any
#' pairwise interval excluding zero.
#'
#' The intervals are for the mean differences on the scale of the outcome,
#' not for standardised differences. With unknown sigma the intervals are
#' the real line until there are enough data, as for the t-test.
#'
#' @param object a 'saviTest' object of \code{\link{saviAnovaOne}()} or
#' \code{\link{saviAncovaOne}()}.
#' @param type character string. With "reference" (default) the K-1
#' differences with the reference group, with "pairwise" all K(K-1)/2
#' pairwise differences.
#' @param reference character string or integer, the name or index of the
#' reference group. Default \code{NULL} takes the reference given to the
#' test, and otherwise the first group. Not used with type "pairwise".
#' @param ciValue numeric in (0, 1), the coverage. Default \code{NULL} takes
#' the ciValue given to the test, and otherwise 1-alpha of the design.
#'
#' @returns an object of class 'saviContrasts', a list with
#' \describe{
#'   \item{table}{data frame with the columns group, reference, estimate,
#'   lower and upper: the difference is group minus reference.}
#'   \item{estimate, lower, upper}{for type "pairwise", K by K matrices of
#'   the row group minus the column group.}
#'   \item{type, reference, groupNames, ciValue, bounded, testName}{the
#'   settings.}
#' }
#' @export
#'
#' @examples
#' set.seed(1)
#' plantData <- data.frame(
#'   treatment = factor(rep(c("control", "fertiliserA", "fertiliserB"), each = 10)),
#'   sunHours = round(runif(30, 4, 10), 1)
#' )
#' plantData[["height"]] <- 10 + c(0, 6, 3)[plantData[["treatment"]]] +
#'   0.8*plantData[["sunHours"]] + rnorm(30)
#'
#' designObj <- designSaviAncova(deltaMin=0.5, K=3, p=1)
#' res <- saviAncovaOne(height ~ treatment + sunHours, data = plantData,
#'                      designObj=designObj)
#'
#' # Differences with the first group
#' saviContrasts(res)
#'
#' # Another reference group
#' saviContrasts(res, reference="fertiliserB")
#'
#' # All pairwise differences, as a list and as a matrix
#' pairs <- saviContrasts(res, type="pairwise")
#' pairs
#' print(pairs, format="matrix")
saviContrasts <- function(object, type=c("reference", "pairwise"),
                          reference=NULL, ciValue=NULL) {
  type <- match.arg(type)

  if (!inherits(object, "saviTest") ||
      !(isTRUE(object[["testName"]] %in% c("Anova", "Ancova"))))
    saviStop("saviContrasts() is for the 'saviTest' objects of saviAnovaOne() ",
             "and saviAncovaOne().")

  state <- object[["state"]]

  if (is.null(state))
    saviStop("This object has no state, thus, was made with an older ",
             "version of safestats. Please run the test again.")

  designObj <- object[["designObj"]]
  settings <- object[["analysisSettings"]]
  groupNames <- dimnames(state[["crossMat"]])[[3]]
  nGroups <- length(groupNames)

  if (is.null(ciValue))
    ciValue <- settings[["ciValue"]]

  if (is.null(ciValue))
    ciValue <- 1 - designObj[["alpha"]]

  if (!is.numeric(ciValue) || length(ciValue) != 1 || ciValue <= 0 || ciValue >= 1)
    saviStop("ciValue should be a number between 0 and 1.")

  if (is.null(reference))
    reference <- settings[["reference"]]

  referenceIndex <- checkSaviReference(reference, groupNames)

  ## The contrasts: group minus reference ----
  #
  pairs <- if (type=="reference") {
    cbind("group"=seq_len(nGroups)[-referenceIndex], "reference"=referenceIndex)
  } else {
    # Note: Each pair once, the later group minus the earlier group
    tempPairs <- t(utils::combn(nGroups, 2))
    cbind("group"=tempPairs[, 2], "reference"=tempPairs[, 1])
  }

  # Note: The parameters are the differences with the first group, and that
  # of the first group itself is zero
  contrastMatrix <- matrix(0, nrow=nrow(pairs), ncol=nGroups)
  contrastMatrix[cbind(seq_len(nrow(pairs)), pairs[, "group"])] <- 1
  contrastMatrix[cbind(seq_len(nrow(pairs)), pairs[, "reference"])] <- -1
  contrastMatrix <- contrastMatrix[, -1L, drop=FALSE]

  ## The projected statistics from the state ----
  #
  nCovariates <- dim(state[["crossMat"]])[1] - 2L
  crossMat <- computeOneWayCrossMat(state)
  nTotal <- crossMat[1L, 1L]

  intervals <- list("estimate"=rep(NA_real_, nrow(pairs)),
                    "lower"=rep(-Inf, nrow(pairs)),
                    "upper"=rep(Inf, nrow(pairs)), "bounded"=FALSE)

  nuisanceIndex <- seq_len(1L+nCovariates)
  nuisanceCross <- crossMat[nuisanceIndex, nuisanceIndex, drop=FALSE]

  if (nTotal >= nCovariates+2L && rcond(nuisanceCross) >= 1e-12) {
    d <- nrow(crossMat)
    groupIndex <- (2L+nCovariates):(d-1L)
    kMinOne <- length(groupIndex)

    rest <- crossMat[nuisanceIndex, c(groupIndex, d), drop=FALSE]
    adjusted <- crossMat[c(groupIndex, d), c(groupIndex, d), drop=FALSE] -
      crossprod(rest, solve(nuisanceCross, rest))

    intervals <- computeOneWayContrastIntervals(
      "rss0"=adjusted[kMinOne+1L, kMinOne+1L],
      "nQZ"=adjusted[seq_len(kMinOne), seq_len(kMinOne), drop=FALSE],
      "nQRZ"=adjusted[seq_len(kMinOne), kMinOne+1L], "n"=nTotal,
      "p"=nCovariates, "parameter"=designObj[["parameter"]],
      "alpha"=1-ciValue, "sigma"=object[["sigma"]],
      "contrastMatrix"=contrastMatrix)
  }

  result <- list(
    "table"=data.frame(
      "group"=groupNames[pairs[, "group"]],
      "reference"=groupNames[pairs[, "reference"]],
      "estimate"=intervals[["estimate"]], "lower"=intervals[["lower"]],
      "upper"=intervals[["upper"]], stringsAsFactors=FALSE),
    "type"=type, "reference"=if (type=="reference") groupNames[referenceIndex],
    "groupNames"=groupNames, "ciValue"=ciValue,
    "bounded"=intervals[["bounded"]], "testName"=object[["testName"]],
    "nCovariates"=nCovariates, "n"=nTotal)

  if (type=="pairwise") {
    # Note: Row group minus column group, thus, antisymmetric
    for (item in c("estimate", "lower", "upper")) {
      tempMat <- matrix(NA_real_, nrow=nGroups, ncol=nGroups,
                        dimnames=list(groupNames, groupNames))
      tempMat[pairs] <- intervals[[item]]
      result[[item]] <- tempMat
    }

    result[["estimate"]][pairs[, 2:1, drop=FALSE]] <- -intervals[["estimate"]]
    result[["lower"]][pairs[, 2:1, drop=FALSE]] <- -intervals[["upper"]]
    result[["upper"]][pairs[, 2:1, drop=FALSE]] <- -intervals[["lower"]]
  }

  class(result) <- "saviContrasts"
  return(result)
}

#' Helper function: Checks the reference group of a one-way analysis
#'
#' @param reference character string or integer, the name or the index of the
#' reference group, or \code{NULL} for the first group.
#' @param groupNames character vector, the names of the groups.
#'
#' @returns integer, the index of the reference group.
#' @keywords internal
#'
#' @examples
#' safestats:::checkSaviReference("b", c("a", "b", "c"))
checkSaviReference <- function(reference, groupNames) {
  if (is.null(reference))
    return(1L)

  if (length(reference) != 1)
    saviStop("reference should be the name or the index of one group.")

  if (is.numeric(reference)) {
    if (!(reference %in% seq_along(groupNames)))
      saviStop("reference should be an index between 1 and ",
               length(groupNames), ".")

    return(as.integer(reference))
  }

  referenceIndex <- match(as.character(reference), groupNames)

  if (is.na(referenceIndex))
    saviStop("reference '", reference, "' is not a group. The groups are: ",
             paste(groupNames, collapse=", "), ".")

  return(referenceIndex)
}

#' Print method for the marginal confidence sequences of a one-way analysis
#'
#' @param x a 'saviContrasts' object of \code{\link{saviContrasts}()}.
#' @param digits number of significant digits to be used.
#' @param format character string, only for the pairwise differences. With
#' "list" (default) an indented list: per group the differences of the later
#' groups with it. With "matrix" a K by K matrix of the row group minus the
#' column group.
#' @param ... further arguments to be passed to or from methods.
#'
#' @return x, invisibly. Called for side effects.
#' @export
#'
#' @examples
#' dat <- data.frame(y=c(rnorm(15), rnorm(15, mean=1), rnorm(15, mean=2)),
#'                   g=factor(rep(c("a", "b", "c"), each=15)))
#' res <- saviAnovaOne(y ~ g, data=dat, designObj=designSaviAnova(0.5, K=3))
#' print(saviContrasts(res, type="pairwise"), format="matrix")
print.saviContrasts <- function(x, digits=max(3L, getOption("digits") - 3L),
                                format=c("list", "matrix"), ...) {
  format <- match.arg(format)
  tab <- x[["table"]]

  differenceName <- if (isTRUE(x[["nCovariates"]] > 0))
    "adjusted mean differences" else "mean differences"

  cat(format(100*x[["ciValue"]]), " percent confidence sequences of the ",
      differenceName, if (x[["type"]]=="reference")
        paste0(" with ", x[["reference"]]) else " of all pairs", ":\n", sep="")

  numbers <- formatSaviContrastNumbers(tab, digits)

  if (x[["type"]]=="reference") {
    out <- data.frame("estimate"=numbers[["estimate"]],
                      "lower"=numbers[["lower"]], "upper"=numbers[["upper"]],
                      row.names=paste0("  ", tab[["group"]], " - ", tab[["reference"]]),
                      stringsAsFactors=FALSE)
    print(out, right=TRUE)
  } else if (format=="list") {
    cells <- paste0(numbers[["estimate"]], "  [", numbers[["lower"]], ", ",
                    numbers[["upper"]], "]")
    labels <- format(paste0(tab[["group"]], " - ", tab[["reference"]]))

    for (referenceName in unique(tab[["reference"]])) {
      index <- which(tab[["reference"]]==referenceName)
      cat("  with ", referenceName, "\n", sep="")
      cat(paste0("    ", labels[index], "   ", cells[index]), sep="\n")
    }
  } else {
    groupNames <- x[["groupNames"]]
    nGroups <- length(groupNames)
    out <- matrix(".", nrow=nGroups, ncol=nGroups,
                  dimnames=list(groupNames, groupNames))

    # Note: Row minus column, shown below the diagonal
    out[cbind(match(tab[["group"]], groupNames),
              match(tab[["reference"]], groupNames))] <-
      paste0(numbers[["estimate"]], " [", numbers[["lower"]], ", ",
             numbers[["upper"]], "]")

    cat("  (row minus column)\n")
    print(noquote(out[-1L, -nGroups, drop=FALSE]), right=TRUE)
  }

  if (!isTRUE(x[["bounded"]]))
    cat("  Not enough data yet for bounded intervals.\n")

  cat("  The intervals hold simultaneously, and at any sample size.\n")

  invisible(x)
}

#' Helper function: Formats the numbers of a table of contrasts jointly
#'
#' @param tab data frame with the columns estimate, lower and upper.
#' @param digits number of significant digits.
#'
#' @returns a list with the character vectors estimate, lower and upper.
#' @keywords internal
#'
#' @examples
#' safestats:::formatSaviContrastNumbers(
#'   data.frame(estimate=c(1.234, 0.5), lower=c(-Inf, 0.1), upper=c(Inf, 0.9)), 3)
formatSaviContrastNumbers <- function(tab, digits) {
  values <- c(tab[["estimate"]], tab[["lower"]], tab[["upper"]])
  finiteValues <- values[is.finite(values)]

  nSmall <- if (length(finiteValues)==0) 0 else
    max(0, digits - 1L - floor(log10(max(abs(finiteValues), 1e-8))))
  nSmall <- min(nSmall, 8)

  formatOne <- function(v) {
    out <- formatC(v, format="f", digits=nSmall)
    out[is.na(v)] <- "NA"
    out[is.infinite(v)] <- ifelse(v[is.infinite(v)] > 0, "Inf", "-Inf")
    out
  }

  list("estimate"=format(formatOne(tab[["estimate"]]), justify="right"),
       "lower"=format(formatOne(tab[["lower"]]), justify="right"),
       "upper"=format(formatOne(tab[["upper"]]), justify="right"))
}
