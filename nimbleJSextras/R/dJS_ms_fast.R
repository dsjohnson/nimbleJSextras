# -----------------------------------------------------------------------------
# Fast Vectorized Active-State Multistate Jolly-Seber
# -----------------------------------------------------------------------------

#' @import nimble
#' @export
#' @rdname dJS
dJS_ms_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # n_hist x K (1 = uncaptured, 2..O = captured)
                 xi = double(1),         # length K
                 alpha = double(2),      # K x J
                 phi = double(2),        # (K - 1) x J
                 Psi = double(3),        # J x J x (K - 1)
                 probObs = double(3),    # J x O x K (or (J + 2) x O x K)
                 pstar = double(0),
                 weight = double(1),     # length n_hist
                 first_cap = double(1),  # length n_hist
                 last_cap = double(1),   # length n_hist
                 log = integer(0, default = 0)) {
    returnType(double(0))
    n_hist <- dim(x)[1]
    K      <- dim(x)[2]
    J      <- dim(alpha)[2]
    n_int  <- max(K - 1, 1)

    obs_off <- 0
    if (dim(probObs)[1] == J + 2) {
      obs_off <- 1
    }

    if (pstar <= 0.0) {
      if (log) return(-Inf)
      return(0.0)
    }

    # 1. Precompute Q[r, j, t] = phi[t, r] * Psi[r, j, t] once per evaluation
    Q <- nimArray(0.0, dim = c(J, J, n_int))
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          phi_tr <- phi[t, r]
          for (j in 1:J) {
            Q[r, j, t] <- phi_tr * Psi[r, j, t]
          }
        }
      }
    }

    # 2. Shared pre-first-capture forward table u_act[1:K, 1:J]
    u_act <- nimMatrix(0.0, nrow = K, ncol = J)
    s_act <- nimNumeric(length = J, value = 0.0)
    for (j in 1:J) {
      u_act[1, j] <- xi[1] * alpha[1, j]
    }
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[r] <- probObs[r + obs_off, 1, t] * u_act[t, r]
        }
        for (j in 1:J) {
          acc <- 0.0
          for (r in 1:J) {
            acc <- acc + s_act[r] * Q[r, j, t]
          }
          u_act[t + 1, j] <- xi[t + 1] * alpha[t + 1, j] + acc
        }
      }
    }

    # 3. Shared post-last-capture backward table v_act[1:K, 1:J]
    v_act <- nimMatrix(1.0, nrow = K, ncol = J)
    tmp   <- nimNumeric(length = J, value = 0.0)
    if (K >= 2) {
      for (step in 1:(K - 1)) {
        t <- K - step
        for (j in 1:J) {
          tmp[j] <- probObs[j + obs_off, 1, t + 1] * v_act[t + 1, j]
        }
        for (r in 1:J) {
          acc <- 0.0
          for (j in 1:J) {
            acc <- acc + Q[r, j, t] * tmp[j]
          }
          v_act[t, r] <- (1.0 - phi[t, r]) + acc
        }
      }
    }

    # 4. Sparse active-state forward pass over first_cap[i] .. last_cap[i]
    f_curr  <- nimNumeric(length = J, value = 0.0)
    f_next  <- nimNumeric(length = J, value = 0.0)
    nz_curr <- nimNumeric(length = J, value = 1.0)
    nz_next <- nimNumeric(length = J, value = 1.0)

    n_obs_tot <- sum(weight)
    logL      <- -n_obs_tot * log(pstar)

    for (i in 1:n_hist) {
      w_i <- weight[i]
      if (w_i > 0.0) {
        fc   <- first_cap[i]
        lc   <- last_cap[i]
        o_fc <- x[i, fc]
        sc   <- 0.0
        n_nz <- 0

        for (j in 1:J) {
          e_jo <- probObs[j + obs_off, o_fc, fc]
          if (e_jo > 0.0) {
            val <- u_act[fc, j] * e_jo
            if (val > 0.0) {
              f_curr[j] <- val
              sc <- sc + val
              n_nz <- n_nz + 1
              nz_curr[n_nz] <- j
            } else {
              f_curr[j] <- 0.0
            }
          } else {
            f_curr[j] <- 0.0
          }
        }
        if (sc <= 0.0) {
          if (log) return(-Inf)
          return(0.0)
        }
        log_p_i <- log(sc)
        for (idx in 1:n_nz) {
          j <- nz_curr[idx]
          f_curr[j] <- f_curr[j] / sc
        }

        if (lc > fc) {
          for (t in (fc + 1):lc) {
            o_t       <- x[i, t]
            sc        <- 0.0
            n_nz_next <- 0
            for (j in 1:J) {
              e_jo <- probObs[j + obs_off, o_t, t]
              if (e_jo > 0.0) {
                acc <- 0.0
                for (idx in 1:n_nz) {
                  r <- nz_curr[idx]
                  acc <- acc + f_curr[r] * Q[r, j, t - 1]
                }
                val <- acc * e_jo
                if (val > 0.0) {
                  f_next[j] <- val
                  sc <- sc + val
                  n_nz_next <- n_nz_next + 1
                  nz_next[n_nz_next] <- j
                } else {
                  f_next[j] <- 0.0
                }
              } else {
                f_next[j] <- 0.0
              }
            }
            if (sc <= 0.0) {
              if (log) return(-Inf)
              return(0.0)
            }
            log_p_i <- log_p_i + log(sc)
            n_nz <- n_nz_next
            for (idx in 1:n_nz) {
              j <- nz_next[idx]
              nz_curr[idx] <- j
              f_curr[j] <- f_next[j] / sc
            }
          }
        }

        tail_prob <- 0.0
        for (idx in 1:n_nz) {
          j <- nz_curr[idx]
          tail_prob <- tail_prob + f_curr[j] * v_act[lc, j]
        }
        if (tail_prob <= 0.0) {
          if (log) return(-Inf)
          return(0.0)
        }
        log_p_i <- log_p_i + log(tail_prob)
        logL    <- logL + w_i * log_p_i
      }
    }

    if (log) return(logL)
    return(exp(logL))
  }
)

# Dummy simulation function required by NIMBLE distribution registration
#' @import nimble
#' @export
#' @rdname dJS
rJS_ms_fast <- nimble::nimbleFunction(
  run = function(n = integer(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 probObs = double(3),
                 pstar = double(0),
                 weight = double(1),
                 first_cap = double(1),
                 last_cap = double(1)) {
    returnType(double(2))
    out <- nimMatrix(1.0, nrow = length(first_cap), ncol = length(xi))
    return(out)
  }
)

#' @import nimble
#' @export
#' @rdname dJS
pstar_ms_fast <- nimble::nimbleFunction(
  run = function(xi = double(1),       # length K
                 alpha = double(2),    # K x J
                 phi = double(2),      # (K - 1) x J
                 Psi = double(3),      # J x J x (K - 1)
                 probObs = double(3)) {# J x O x K (or (J + 2) x O x K)
    returnType(double(0))
    K <- length(xi)
    J <- dim(alpha)[2]

    obs_off <- 0
    if (dim(probObs)[1] == J + 2) {
      obs_off <- 1
    }

    u_act  <- nimNumeric(length = J, value = 0.0)
    s_act  <- nimNumeric(length = J, value = 0.0)
    u_next <- nimNumeric(length = J, value = 0.0)

    for (j in 1:J) {
      u_act[j] <- xi[1] * alpha[1, j]
    }

    u_dead <- 0.0
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[r] <- probObs[r + obs_off, 1, t] * u_act[r]
          u_dead   <- u_dead + s_act[r] * (1.0 - phi[t, r])
        }
        for (j in 1:J) {
          acc <- 0.0
          for (r in 1:J) {
            acc <- acc + s_act[r] * phi[t, r] * Psi[r, j, t]
          }
          u_next[j] <- xi[t + 1] * alpha[t + 1, j] + acc
        }
        for (j in 1:J) {
          u_act[j] <- u_next[j]
        }
      }
    }

    sum_xi <- sum(xi)
    p_zero <- (1.0 - sum_xi) + u_dead
    for (j in 1:J) {
      p_zero <- p_zero + probObs[j + obs_off, 1, K] * u_act[j]
    }
    return(1.0 - p_zero)
  }
)
