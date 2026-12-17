# Helpers that keep the package from changing the R session: the random
# number generator, and what is shown in the console

#' Helper function: Leaves the random number generator as it was
#'
#' To be called at the start of a function with a seed argument. If a seed
#' is given, then the state of the random number generator of the session is
#' stored, and put back when the calling function exits. The results for a
#' given seed do not change, but a call with a seed no longer changes the
#' random numbers that the user draws afterwards.
#'
#' Functions with a seed call each other. Only the outermost one stores and
#' restores the state, so that the random numbers within one call still
#' follow from the seed.
#'
#' @param seed the seed argument of the calling function. Nothing is done if
#' it is \code{NULL}.
#' @param envir the environment of the calling function, at the exit of which
#' the state is restored.
#'
#' @return logical, invisibly: whether the state will be restored at the exit
#' of the calling function.
#' @export
#'
#' @examples
#' drawWithSeed <- function(seed=NULL) {
#'   preserveSeedOnExit(seed)
#'
#'   if (!is.null(seed))
#'     set.seed(seed)
#'
#'   rnorm(1)
#' }
#'
#' set.seed(1)
#' drawWithSeed(seed=5)
#' first <- runif(1)
#'
#' set.seed(1)
#' first==runif(1)
preserveSeedOnExit <- function(seed, envir=parent.frame()) {
  if (is.null(seed) || isTRUE(saviCache[["isSeedPreserved"]]))
    return(invisible(FALSE))

  hasOldSeed <- exists(".Random.seed", envir=globalenv(), inherits=FALSE)
  oldSeed <- if (hasOldSeed) get(".Random.seed", envir=globalenv())

  restoreSeed <- function() {
    saviCache[["isSeedPreserved"]] <- FALSE

    if (hasOldSeed)
      assign(".Random.seed", oldSeed, envir=globalenv())
    else if (exists(".Random.seed", envir=globalenv(), inherits=FALSE))
      rm(".Random.seed", envir=globalenv())
  }

  saviCache[["isSeedPreserved"]] <- TRUE

  do.call(on.exit, list(substitute(restore(), list(restore=restoreSeed)),
                        add=TRUE), envir=envir)

  return(invisible(TRUE))
}

#' Helper function: A progress bar that can be replaced
#'
#' All simulations of the package show their progress through this function.
#' By default it is the text progress bar of \code{utils}. A front end can
#' provide its own: set the option \code{safestats.progressBar} to a function
#' of a title that returns a list with the functions \code{update(fraction)},
#' with fraction between 0 and 1, and \code{close()}.
#'
#' @param wantProgress logical, if \code{FALSE} a bar that does nothing is
#' returned, so the calling code does not have to check.
#' @param title character string, what is being computed.
#' @param style integer, the style of \code{\link[utils]{txtProgressBar}}.
#'
#' @param delay numeric, the number of seconds after which the default
#' progress bar appears. A computation that is done sooner shows nothing.
#' Default 2, or the option \code{safestats.progressDelay}. Use 0 to show the
#' bar at once.
#' @return list with the functions update and close.
#' @export
#'
#' @examples
#' progressBar <- createSaviProgressBar(TRUE, title="Example", delay=0)
#' for (i in 1:5)
#'   progressBar$update(i/5)
#' progressBar$close()
#'
#' # No output
#' progressBar <- createSaviProgressBar(FALSE)
#' progressBar$update(0.5)
#' progressBar$close()
#'
#' # A front end with its own bar
#' oldOptions <- options(safestats.progressBar=function(title) {
#'   list(update=function(fraction) invisible(NULL),
#'        close=function() invisible(NULL))
#' })
#' progressBar <- createSaviProgressBar(TRUE, title="Example")
#' progressBar$close()
#' options(oldOptions)
createSaviProgressBar <- function(wantProgress=TRUE, title="", style=3,
                                  delay=getOption("safestats.progressDelay", 2)) {
  silentBar <- list("update"=function(fraction) invisible(NULL),
                    "close"=function() invisible(NULL))

  if (!isTRUE(wantProgress))
    return(silentBar)

  customBar <- getOption("safestats.progressBar")

  if (is.function(customBar)) {
    result <- customBar(title)

    if (is.list(result) && is.function(result[["update"]]) &&
        is.function(result[["close"]]))
      return(result)

    warning("The option safestats.progressBar should be a function that ",
            "returns a list with the functions update and close. The ",
            "default progress bar is used.")
  }

  # Note: The bar only appears once the computation has taken longer than
  # delay seconds, so that quick computations stay silent
  if (!is.numeric(delay) || length(delay) != 1 || is.na(delay))
    delay <- 2

  startTime <- proc.time()[["elapsed"]]
  textBar <- NULL

  list(
    "update"=function(fraction) {
      if (is.null(textBar)) {
        if (proc.time()[["elapsed"]]-startTime < delay)
          return(invisible(NULL))

        if (nzchar(title))
          message(title)

        textBar <<- utils::txtProgressBar(style=style, title=title)
      }

      utils::setTxtProgressBar(textBar, value=min(max(fraction, 0), 1))
    },
    "close"=function() {
      if (!is.null(textBar))
        close(textBar)

      invisible(NULL)
    })
}
