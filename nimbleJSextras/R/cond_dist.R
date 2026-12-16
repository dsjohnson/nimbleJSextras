#' Marked and Multistate JS Observed History Conditional State Sampler Distributions
#'
#' @description
#' Custom NIMBLE distribution wrappers for \code{sample_det_ms}, \code{sample_det_binom},
#' \code{sample_det_pois}, and \code{sample_det_mark_fast}. Provides constant dummy density
#' functions (returning log-density 0.0) and random simulation functions for conditional
#' Forward-Filtering Backward-Sampling (FFBS) draws of latent state trajectories of
#' observed individuals under Jolly-Seber capture-recapture observation models.
#'
#' @aliases dJSCond_ms dJSCond_binom dJSCond_pois dJSCond_mark_fast rJSCond_ms rJSCond_binom rJSCond_pois rJSCond_mark_fast
#' @name dJSCond
#'
#' @param x Vector of sampled latent state histories of length \code{K} (for \code{_ms},
#'   \code{_binom}, and \code{_pois}) or matrix of dimensions \code{n_obs x K} (for
#'   \code{dJSCond_mark_fast}), coded as \code{1} (unentered), \code{2:(J + 1)}
#'   (active states \code{1:J}), and \code{J + 2} (exited/dead).
#' @param n Integer number of draws to simulate (defaults to \code{1}).
#' @param obs Vector of observed capture history / counts of length \code{K} (for \code{_ms},
#'   \code{_binom}, and \code{_pois}) or binary capture indicator matrix of dimensions
#'   \code{n_obs x K} (for \code{_mark_fast}).
#' @param init Vector of initial state distribution probabilities of length \code{J + 2}.
#' @param probObs 3D array of state-to-observation probabilities (\code{(J + 2) x O x K}).
#' @param probTrans 3D array of state transition probability matrices (\code{(J + 2) x (J + 2) x (K - 1)}).
#' @param prob 2D matrix (\code{K x J}) of active-state detection probabilities.
#' @param size Vector of binomial trial counts across occasions of length \code{K}.
#' @param rate 2D matrix (\code{K x J}) of Poisson detection rates.
#' @param weight Numeric vector of length \code{n_hist} giving the multiplicity
#'   (frequency) of each capture history row in \code{x} (used in
#'   \code{sample_det_ms_fast}).
#' @param xi Vector of unconditional entry probabilities across occasions of length \code{K}.
#' @param alpha 2D matrix (\code{K x J}) of active-state entrance probabilities at each occasion.
#' @param phi 2D matrix (\code{(K - 1) x J}) of active-state survival probabilities across intervals.
#' @param Psi 3D array (\code{J x J x (K - 1)}) of active-state transition probability matrices.
#' @param emit_band 3D array (\code{n_obs x K x W}) of precomputed Gaussian mark emission
#'   densities produced by \code{prep_mark_bands()}.
#' @param j_lo 2D matrix (\code{n_obs x K}) of lower active knot indices (\code{1..J})
#'   for each capture's emission band from \code{prep_mark_bands()}.
#' @param j_hi 2D matrix (\code{n_obs x K}) of upper active knot indices (\code{1..J})
#'   for each capture's emission band from \code{prep_mark_bands()}.
#' @param first_cap Vector of length \code{n_obs} giving each observed individual's first
#'   capture occasion (\code{1..K}).
#' @param last_cap Vector of length \code{n_obs} giving each observed individual's last
#'   capture occasion (\code{1..K}).
#' @param log Integer/logical; if non-zero (\code{TRUE}), returns log-density (\code{0.0}),
#'   otherwise \code{1.0}.
#'
#' @return \code{dJSCond_*} returns a scalar double (\code{0.0} on log scale, \code{1.0} otherwise).
#'   \code{rJSCond_ms}, \code{rJSCond_binom}, and \code{rJSCond_pois} return a numeric vector of
#'   length \code{K}; \code{rJSCond_mark_fast} returns an \code{n_obs x K} numeric matrix of
#'   sampled latent states in \code{1:(J + 2)}.
#'
#' @include sample_det.R
#' @export
#' @import nimble
dJSCond_ms <- nimbleFunction(
  run = function(x = double(1),
                 obs = double(1),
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
#' @rdname dJSCond
rJSCond_ms <- nimbleFunction(
  run = function(n = integer(0, default = 1),
                 obs = double(1),
                 init = double(1),
                 probObs = double(3),
                 probTrans = double(3)) {
    returnType(double(1))
    sampled_z <- sample_det_ms(
      x = obs,
      init = init,
      probObs = probObs,
      probTrans = probTrans
    )
    return(sampled_z)
  }
)

# -----------------------------------------------------------------------------
# Binomial Observation JS Conditional Sampler (Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSCond
dJSCond_binom <- nimbleFunction(
  run = function(x = double(1),
                 obs = double(1),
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
#' @rdname dJSCond
rJSCond_binom <- nimbleFunction(
  run = function(n = integer(0, default = 1),
                 obs = double(1),
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3)) {
    returnType(double(1))
    sampled_z <- sample_det_binom(
      x = obs,
      init = init,
      prob = prob,
      size = size,
      probTrans = probTrans
    )
    return(sampled_z)
  }
)

# -----------------------------------------------------------------------------
# Poisson Observation JS Conditional Sampler (Continuous-time Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSCond
dJSCond_pois <- nimbleFunction(
  run = function(x = double(1),
                 obs = double(1),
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
#' @rdname dJSCond
rJSCond_pois <- nimbleFunction(
  run = function(n = integer(0, default = 1),
                 obs = double(1),
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3)) {
    returnType(double(1))
    sampled_z <- sample_det_pois(
      x = obs,
      init = init,
      rate = rate,
      probTrans = probTrans
    )
    return(sampled_z)
  }
)

# -----------------------------------------------------------------------------
# Fast Banded Continuous-Mark JS Conditional Sampler (Vectorized over n_obs)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname dJSCond
dJSCond_mark_fast <- nimbleFunction(
  run = function(x = double(2),
                 obs = double(2),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2),
                 emit_band = double(3),
                 j_lo = double(2),
                 j_hi = double(2),
                 first_cap = double(1),
                 last_cap = double(1),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSCond
rJSCond_mark_fast <- nimbleFunction(
  run = function(n = integer(0, default = 1),
                 obs = double(2),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2),
                 emit_band = double(3),
                 j_lo = double(2),
                 j_hi = double(2),
                 first_cap = double(1),
                 last_cap = double(1)) {
    returnType(double(2))
    sampled_z <- sample_det_mark_fast(
      x = obs,
      xi = xi,
      alpha = alpha,
      phi = phi,
      Psi = Psi,
      prob = prob,
      emit_band = emit_band,
      j_lo = j_lo,
      j_hi = j_hi,
      first_cap = first_cap,
      last_cap = last_cap
    )
    return(sampled_z)
  }
)
