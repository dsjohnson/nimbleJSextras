# -----------------------------------------------------------------------------
# Fast Active-State Multistate JS Unobserved Sampler
# -----------------------------------------------------------------------------
#' @include sample_undet_ms_fast.R
#' @export
#' @import nimble
#' @rdname dJSUndet
dJSUndet_ms_fast <- nimble::nimbleFunction(
  run = function(x = double(2),
                 Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 probObs = double(3),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    if (log) return(0.0)
    return(1.0)
  }
)

#' @export
#' @import nimble
#' @rdname dJSUndet
rJSUndet_ms_fast <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 probObs = double(3)) {
    returnType(double(2))
    sampled_nu <- sample_undet_ms_fast(
      Nu = Nu,
      xi = xi,
      alpha = alpha,
      phi = phi,
      Psi = Psi,
      probObs = probObs
    )
    return(sampled_nu)
  }
)
