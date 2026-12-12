#' Marked and Multistate JS Unobserved Abundance Latent State Distributions
#'
#' @description
#' Custom NIMBLE distribution wrappers for sampling unobserved latent state
#' counts across occasions for undetected individuals in Jolly-Seber models
#' (\code{sample_undet_ms}, \code{sample_undet_binom}, \code{sample_undet_pois},
#' and \code{sample_undet_mark_fast}). Provides constant dummy density functions
#' (returning log-density \code{0.0}) and random simulation functions for
#' Forward-Filtering Backward-Sampling (FFBS) draws of unobserved abundance states.
#'
#' @name dJSUndet
#' @aliases dJSUndet dJSUndet_ms rJSUndet_ms dJSUndet_binom rJSUndet_binom dJSUndet_pois rJSUndet_pois dJSUndet_mark_fast rJSUndet_mark_fast
#'
#' @param x Matrix of sampled unobserved latent state counts across all system
#'   states and occasions of dimensions \code{(J + 2) x K}, where row \code{1}
#'   is unentered (pre-entry), rows \code{2:(J + 1)} are active states \code{1:J},
#'   and row \code{J + 2} is exited/dead.
#' @param n Integer number of draws to simulate (defaults to \code{1}).
#' @param Nu Non-negative scalar total number of unobserved individuals in the
#'   superpopulation.
#' @param init Numeric vector of initial state distribution probabilities of
#'   length \code{J + 2}.
#' @param probObs 3D array of state-to-observation probabilities
#'   (\code{(J + 2) x O x K}).
#' @param probTrans 3D array of state transition probability matrices
#'   (\code{(J + 2) x (J + 2) x (K - 1)}).
#' @param prob 2D matrix (\code{K x J}) of active-state detection probabilities.
#' @param size Numeric vector of binomial trial counts across occasions of
#'   length \code{K}.
#' @param rate 2D matrix (\code{K x J}) of Poisson detection rates.
#' @param xi Numeric vector of unconditional entry probabilities across occasions
#'   of length \code{K}.
#' @param alpha 2D matrix (\code{K x J}) of active-state entrance probabilities
#'   at each occasion.
#' @param phi 2D matrix (\code{(K - 1) x J}) of active-state survival
#'   probabilities across intervals.
#' @param Psi 3D array (\code{J x J x (K - 1)}) of active-state transition
#'   probability matrices conditional on survival.
#' @param log Integer/logical; if non-zero (\code{TRUE}), returns log-density
#'   (\code{0.0}), otherwise \code{1.0}.
#'
#' @return \code{dJSUndet_*} returns a scalar double (\code{0.0} on the log
#'   scale, \code{1.0} otherwise). \code{rJSUndet_*} returns a \code{(J + 2) x K}
#'   numeric matrix of sampled unobserved latent state counts across occasions.
#'
#' @export
#' @import nimble
dJSUndet_ms <- nimble::nimbleFunction(
  run = function(x = double(2),
                 Nu = double(0),
                 init = double(1),
                 probObs = double(3),
                 probTrans = double(3),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSUndet
rJSUndet_ms <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 Nu = double(0),
                 init = double(1),
                 probObs = double(3),
                 probTrans = double(3)) {
    returnType(double(2))
    sampled_nu <- sample_undet_ms(
      n = Nu,
      init = init,
      probObs = probObs,
      probTrans = probTrans
    )
    return(sampled_nu)
  }
)

# -----------------------------------------------------------------------------
# Binomial Observation JS Unobserved Sampler (Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSUndet
dJSUndet_binom <- nimble::nimbleFunction(
  run = function(x = double(2),
                 Nu = double(0),
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSUndet
rJSUndet_binom <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 Nu = double(0),
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3)) {
    returnType(double(2))
    sampled_nu <- sample_undet_binom(
      n = Nu,
      init = init,
      prob = prob,
      size = size,
      probTrans = probTrans
    )
    return(sampled_nu)
  }
)

# -----------------------------------------------------------------------------
# Poisson Observation JS Unobserved Sampler (Continuous-time Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSUndet
dJSUndet_pois <- nimble::nimbleFunction(
  run = function(x = double(2),
                 Nu = double(0),
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSUndet
rJSUndet_pois <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 Nu = double(0),
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3)) {
    returnType(double(2))
    sampled_nu <- sample_undet_pois(
      n = Nu,
      init = init,
      rate = rate,
      probTrans = probTrans
    )
    return(sampled_nu)
  }
)

# -----------------------------------------------------------------------------
# Fast Active-State Continuous-Mark JS Unobserved Sampler
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSUndet
dJSUndet_mark_fast <- nimble::nimbleFunction(
  run = function(x = double(2),
                 Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSUndet
rJSUndet_mark_fast <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2)) {
    returnType(double(2))
    sampled_nu <- sample_undet_mark_fast(
      Nu = Nu,
      xi = xi,
      alpha = alpha,
      phi = phi,
      Psi = Psi,
      prob = prob
    )
    return(sampled_nu)
  }
)
