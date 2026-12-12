#' Count Active Observed Individuals per Occasion
#'
#' Counts how many rows of an \code{n_obs x K} latent state matrix \code{z}
#' fall in the active states \code{2:(J + 1)} at each occasion \code{t = 1..K}
#' as a single vectorized NIMBLE model node.
#'
#' @param z Numeric \code{n_obs x K} latent state matrix sampled by
#'   \code{\link{dJSCond_mark_fast}}.
#' @param J Scalar number of active intermediate states.
#'
#' @return Numeric vector of length \code{K} giving the number of active
#'   observed individuals at each occasion.
#'
#' @export
#' @import nimble
count_active_obs <- nimble::nimbleFunction(
  run = function(z = double(2), J = double(0)) {
    returnType(double(1))
    n_obs <- dim(z)[1]
    K <- dim(z)[2]
    counts <- nimNumeric(value = 0.0, length = K)
    hi_state <- J + 1.0
    for (t in 1:K) {
      c_t <- 0.0
      for (i in 1:n_obs) {
        zit <- z[i, t]
        if (zit >= 2.0 & zit <= hi_state) {
          c_t <- c_t + 1.0
        }
      }
      counts[t] <- c_t
    }
    return(counts)
  }
)
