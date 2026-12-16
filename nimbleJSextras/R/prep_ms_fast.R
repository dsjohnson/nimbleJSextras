#' Prepare Multistate Capture Histories for Fast Jolly-Seber Functions
#'
#' Collapses an observed multistate capture-history matrix (with \code{1} = not
#' captured and \code{2..O} = captured observation classes) to unique rows with
#' multiplicity \code{weight} (if \code{collapse = TRUE}) and computes per-row
#' \code{first_cap} and \code{last_cap} occasion indices required by
#' \code{\link{dJS_ms_fast}} and \code{\link{dJSCond_ms_fast}}.
#'
#' @param x Numeric or integer matrix of dimensions \code{n x K} containing
#'   observed multistate capture histories (\code{1} = uncaptured, \code{>= 2} =
#'   captured in observation class \code{o}). Every row must contain at least
#'   one capture (\code{x[i, t] > 1}).
#' @param weight Optional numeric vector of row multiplicities of length
#'   \code{nrow(x)}. Defaults to \code{rep(1, nrow(x))}.
#' @param collapse Logical; if \code{TRUE} (default), identical capture-history
#'   rows are collapsed and their \code{weight} values summed.
#'
#' @return A named list with elements:
#' \itemize{
#'   \item \code{x}: Numeric \code{n_hist x K} capture-history matrix.
#'   \item \code{weight}: Numeric vector of length \code{n_hist} giving row
#'     multiplicities (\code{sum(weight) == n_obs}).
#'   \item \code{first_cap}: Numeric vector of length \code{n_hist} giving the
#'     first capture occasion (\code{1..K}) of each row.
#'   \item \code{last_cap}: Numeric vector of length \code{n_hist} giving the
#'     last capture occasion (\code{1..K}) of each row.
#'   \item \code{n_obs}: Total number of observed individuals (\code{sum(weight)}).
#'   \item \code{n_hist}: Number of rows in \code{x}.
#'   \item \code{K}: Number of primary sampling occasions (\code{ncol(x)}).
#' }
#'
#' @export
prep_ms_fast <- function(x, weight = NULL, collapse = TRUE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  n_in <- nrow(x)
  K    <- ncol(x)

  if (n_in < 1L || K < 1L) {
    stop("`x` must have at least 1 row and 1 column.")
  }
  if (anyNA(x) || any(x < 1)) {
    stop("`x` cannot contain NAs or values < 1 (use 1 for uncaptured, 2..O for captured).")
  }

  if (is.null(weight)) {
    weight <- rep(1.0, n_in)
  } else {
    weight <- as.numeric(weight)
    if (length(weight) != n_in || anyNA(weight) || any(weight < 0)) {
      stop("`weight` must be a non-negative vector of length `nrow(x)`.")
    }
  }

  if (any(rowSums(x > 1.0) == 0L)) {
    stop("Every row of `x` must be captured at least once (at least one entry > 1).")
  }

  if (isTRUE(collapse) && n_in > 1L) {
    keys   <- do.call(paste, c(as.data.frame(x), sep = "\r"))
    u_keys <- unique(keys)
    idx_first <- match(u_keys, keys)
    grp       <- match(keys, u_keys)
    w_out     <- as.numeric(rowsum(weight, grp, reorder = FALSE))
    x_out     <- x[idx_first, , drop = FALSE]
  } else {
    x_out <- x
    w_out <- weight
  }

  n_hist    <- nrow(x_out)
  first_cap <- numeric(n_hist)
  last_cap  <- numeric(n_hist)
  for (i in seq_len(n_hist)) {
    caps <- which(x_out[i, ] > 1.0)
    first_cap[i] <- caps[1L]
    last_cap[i]  <- caps[length(caps)]
  }

  list(
    x         = x_out,
    weight    = w_out,
    first_cap = first_cap,
    last_cap  = last_cap,
    n_obs     = sum(w_out),
    n_hist    = n_hist,
    K         = K
  )
}
