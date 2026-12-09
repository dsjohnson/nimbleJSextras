# ==============================================================================
# marked_JS_helpers.R
#
# Preprocessing and post-processing utilities for banded-sparse continuous-mark
# Jolly-Seber HMMs.
# ==============================================================================

#' Precompute Banded Gaussian Mark Emission Windows and Capture Index Spans
#'
#' Precomputes active-state index bounds, banded Gaussian mark emission
#' densities, and first/last capture occasions required by
#' \code{\link{dJS_mark_fast}}.
#'
#' @param x_obs Numeric or integer matrix of dimensions \code{n_obs x K}
#'   (\code{0} = not captured, non-zero/1 = captured). Every row must contain
#'   at least one capture.
#' @param mark_obs Numeric matrix of dimensions \code{n_obs x K} containing
#'   observed continuous marks when \code{x_obs[i, t] != 0} (\code{NA} is
#'   permitted for missing marks on captured occasions or uncaptured occasions;
#'   if any captured occasion has \code{NA} mark, the band width \code{W}
#'   expands to \code{J} with unit emission weights on that occasion).
#' @param knots Non-decreasing numeric vector of length \code{J} (\code{J >= 2})
#'   specifying active-state knot locations.
#' @param sigma_knot Positive numeric scalar giving the Gaussian emission
#'   standard deviation around each knot.
#' @param z_cut Positive numeric scalar giving the truncation radius in units of
#'   \code{sigma_knot} (default \code{6.0}). Set to \code{Inf} to retain all
#'   \code{J} knots without banding.
#'
#' @return A named list with components:
#' \describe{
#'   \item{\code{W}}{Integer scalar maximum band width (\code{1 <= W <= J}).}
#'   \item{\code{emit_band}}{Numeric array of dimensions
#'     \code{n_obs x K x W} containing Gaussian mark densities
#'     \code{dnorm(mark_obs[i, t], knots[lo:hi], sigma_knot)} on capture
#'     occasions.}
#'   \item{\code{j_lo}}{Numeric \code{n_obs x K} matrix of lower active-state
#'     indices (\code{1..J}) for each capture occasion.}
#'   \item{\code{j_hi}}{Numeric \code{n_obs x K} matrix of upper active-state
#'     indices (\code{1..J}) for each capture occasion.}
#'   \item{\code{first_cap}}{Numeric vector of length \code{n_obs} giving each
#'     individual's first capture occasion (\code{1..K}).}
#'   \item{\code{last_cap}}{Numeric vector of length \code{n_obs} giving each
#'     individual's last capture occasion (\code{1..K}).}
#' }
#'
#' @importFrom stats dnorm
#' @export
prep_mark_bands <- function(x_obs, mark_obs, knots, sigma_knot, z_cut = 6.0) {
  x_obs    <- as.matrix(x_obs)
  mark_obs <- as.matrix(mark_obs)

  n_obs <- nrow(x_obs)
  K     <- ncol(x_obs)
  J     <- length(knots)

  stopifnot(
    identical(dim(x_obs), dim(mark_obs)),
    J >= 2L,
    !is.unsorted(knots),
    is.numeric(sigma_knot) && length(sigma_knot) == 1L && is.finite(sigma_knot) && sigma_knot > 0,
    is.numeric(z_cut) && length(z_cut) == 1L && !is.na(z_cut) && z_cut > 0
  )

  cap_counts <- rowSums(x_obs != 0)
  if (any(cap_counts == 0)) {
    stop("All rows in `x_obs` must have at least one capture (x_obs[i, t] != 0).")
  }
  first_cap <- max.col(x_obs != 0, ties.method = "first")
  last_cap  <- max.col(x_obs != 0, ties.method = "last")

  if (is.finite(z_cut)) {
    radius <- z_cut * sigma_knot
    dx_pos <- diff(knots)
    dx_pos <- dx_pos[dx_pos > 0]
    min_dx <- if (length(dx_pos) > 0L) min(dx_pos) else sigma_knot
    half_w <- ceiling(radius / min_dx)
    W      <- min(J, 2L * as.integer(half_w) + 1L)
  } else {
    radius <- Inf
    W      <- J
  }

  j_lo      <- matrix(1.0, nrow = n_obs, ncol = K)
  j_hi      <- matrix(as.numeric(J), nrow = n_obs, ncol = K)
  emit_band <- array(0.0, dim = c(n_obs, K, W))

  for (i in seq_len(n_obs)) {
    for (t in first_cap[i]:last_cap[i]) {
      if (x_obs[i, t] != 0) {
        m_it <- mark_obs[i, t]
        if (!is.na(m_it)) {
          if (is.finite(radius)) {
            in_band <- which(abs(knots - m_it) <= radius)
            if (length(in_band) == 0L) {
              k0 <- which.min(abs(knots - m_it))
              lo <- k0
              hi <- k0
            } else {
              lo <- in_band[1L]
              hi <- in_band[length(in_band)]
              if (hi - lo + 1L > W) {
                hi <- lo + W - 1L
              }
            }
          } else {
            lo <- 1L
            hi <- J
          }
          len_b <- hi - lo + 1L
          j_lo[i, t] <- as.numeric(lo)
          j_hi[i, t] <- as.numeric(hi)
          emit_band[i, t, seq_len(len_b)] <-
            dnorm(m_it, mean = knots[lo:hi], sd = sigma_knot)
        } else {
          if (W < J) {
            emit_band_new <- array(0.0, dim = c(n_obs, K, J))
            emit_band_new[, , seq_len(W)] <- emit_band
            emit_band <- emit_band_new
            W <- J
          }
          j_lo[i, t] <- 1.0
          j_hi[i, t] <- as.numeric(J)
          emit_band[i, t, seq_len(J)] <- 1.0
        }
      }
    }
  }

  list(
    W         = as.integer(W),
    emit_band = emit_band,
    j_lo      = j_lo,
    j_hi      = j_hi,
    first_cap = as.numeric(first_cap),
    last_cap  = as.numeric(last_cap)
  )
}


