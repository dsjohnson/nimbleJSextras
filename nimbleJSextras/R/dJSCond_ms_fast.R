# -----------------------------------------------------------------------------
# Fast Active-State Multistate JS Observed State-Count Sampler
# -----------------------------------------------------------------------------
#' @include sample_det_ms_fast.R
#' @export
#' @import nimble
#' @rdname dJSCond
dJSCond_ms_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # (J + 2) x K state-by-occasion counts
                 obs = double(2),        # n_hist x K capture histories
                 weight = double(1),     # length n_hist multiplicities
                 xi = double(1),         # length K
                 alpha = double(2),      # K x J
                 phi = double(2),        # (K - 1) x J
                 Psi = double(3),        # J x J x (K - 1)
                 probObs = double(3),    # J x O x K (or (J + 2) x O x K)
                 first_cap = double(1),  # length n_hist
                 last_cap = double(1),   # length n_hist
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSCond
rJSCond_ms_fast <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 obs = double(2),
                 weight = double(1),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 probObs = double(3),
                 first_cap = double(1),
                 last_cap = double(1)) {
    returnType(double(2))
    sampled_counts <- sample_det_ms_fast(
      x = obs,
      weight = weight,
      xi = xi,
      alpha = alpha,
      phi = phi,
      Psi = Psi,
      probObs = probObs,
      first_cap = first_cap,
      last_cap = last_cap
    )
    return(sampled_counts)
  }
)
