#' Sample latent states for detected individuals in Jolly-Seber models
#'
#' @description
#' Forward-filtering backward-sampling (FFBS) functions to sample latent state
#' trajectories given observed capture histories for Jolly-Seber HMM models.
#' State codes follow \code{1} = unentered (pre-entry), \code{2:(J + 1)} = active
#' states \code{1:J}, and \code{J + 2} = exited/dead.
#'
#' @aliases sample_det sample_det_ms sample_det_binom sample_det_pois sample_det_mark_fast sample_det_ms_fast sample_det_traj_ms_fast
#' @name sample_det
#'
#' @param x Vector of observed counts or capture status for an individual across time
#'   (length \code{K}, for \code{_ms}, \code{_binom}, and \code{_pois}) or binary capture
#'   indicator matrix of dimensions \code{n_obs x K} (for \code{sample_det_mark_fast}).
#' @param init Vector of initial state probabilities at time \code{t = 1} of length \code{J + 2}
#'   (where \code{J} is the number of intermediate active states, plus 1 initial unentered
#'   and 1 final exited state).
#' @param probObs Time-dependent 3D array of observation probabilities of dimensions
#'   \code{(J + 2) x O x K}.
#' @param probTrans Time-dependent 3D array of system state transition probabilities
#'   with dimensions \code{(J + 2) x (J + 2) x (K - 1)}. \code{probTrans[r, s, t]} is the
#'   probability of transitioning from state \code{r} at time \code{t} to state \code{s} at time \code{t + 1}.
#' @param prob 2D array (\code{K x J}) containing detection probabilities for each
#'   intermediate/active state \code{1:J} at time \code{t}.
#' @param size Vector of sizes (number of trials) for the binomial observation at each
#'   time (length \code{K}).
#' @param weight Numeric vector of length \code{n_hist} giving the multiplicity
#'   (frequency) of each capture history row in \code{x} (used in
#'   \code{sample_det_ms_fast}).
#' @param rate 2D array (\code{K x J}) containing Poisson detection rates for each
#'   intermediate/active state \code{1:J} at time \code{t}.
#' @param xi Vector of unconditional entry probabilities across occasions (length \code{K}).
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
#'
#' @return For \code{sample_det_ms}, \code{sample_det_binom}, and \code{sample_det_pois},
#'   a numeric vector of length \code{K} containing the sampled latent state sequence.
#'   For \code{sample_det_mark_fast}, a numeric matrix of dimensions \code{n_obs x K}
#'   containing sampled latent state trajectories in \code{1:(J + 2)} for all observed
#'   individuals.
#'
#' @export
#' @import nimble
sample_det_ms <- nimble::nimbleFunction(
  run = function(x = double(1),         # Observation sequence
                 init = double(1),      # Initial state probabilities
                 probObs = double(3),   # Emission probabilities
                 probTrans = double(3)  # Transition probabilities
  ) {
    # Dimensions
    n_states <- length(init)
    K <- length(x)  # Ensure len matches obs length
    # Forward probabilities
    alpha <- matrix(0, nrow = K, ncol = n_states)
    sampled_states <- numeric(K)  # To store sampled states
    # ---- Forward Pass ----
    for (t in 1:K) {
      if (t == 1) {
        alpha[t, ] <- init * probObs[, x[t], t]
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1]) * probObs[, x[t], t]
      }
      alpha[t, ] <- alpha[t, ] / sum(alpha[t, ])
    }
    # ---- Backward Sampling ----
    sampled_states[K] <- rcat(1, alpha[K, ])  # Sample final state
    for (t in 1:(K - 1)) {
      rev_t <- K - t  # rev_t goes from K-1 to 1
      # Compute conditional backward probabilities
      back_probs <- probTrans[, sampled_states[rev_t + 1], rev_t] * alpha[rev_t, ]
      back_probs <- back_probs / sum(back_probs)
      # Sample state directly
      sampled_states[rev_t] <- rcat(1, back_probs)
    }
    returnType(double(1))
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Binomial obs (robust design) JS
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_det
sample_det_binom <- nimble::nimbleFunction(
  run = function(x = double(1),         # Observation sequence
                 init = double(1),      # Initial state probabilities
                 prob = double(2),      # Emission probabilities
                 size = double(1),
                 probTrans = double(3)  # Transition probabilities
  ) {
    # Dimensions
    n_states <- length(init)
    K <- length(x)
    # Forward probabilities
    alpha <- matrix(0, nrow = K, ncol = n_states)
    sampled_states <- numeric(K)
    Pdiag <- nimNumeric(value = 0.0, length = n_states)
    # ---- Forward Pass ----
    for (t in 1:K) {
      xt <- x[t]
      Rt <- size[t]
      for (k in 1:n_states) {
        if (k == 1 | k == n_states) {
          Pdiag[k] <- dbinom(xt, Rt, 0.0)
        } else {
          Pdiag[k] <- dbinom(xt, Rt, prob[t, k - 1])
        }
      }
      if (t == 1) {
        alpha[t, ] <- init * Pdiag
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1]) * Pdiag
      }
      alpha[t, ] <- alpha[t, ] / sum(alpha[t, ])
    }
    # ---- Backward Sampling ----
    sampled_states[K] <- rcat(1, alpha[K, ])
    for (t in 1:(K - 1)) {
      rev_t <- K - t
      back_probs <- probTrans[, sampled_states[rev_t + 1], rev_t] * alpha[rev_t, ]
      back_probs <- back_probs / sum(back_probs)
      sampled_states[rev_t] <- rcat(1, back_probs)
    }
    returnType(double(1))
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Poisson JS (continuous-time robust design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_det
sample_det_pois <- nimble::nimbleFunction(
  run = function(x = double(1),         # Observation sequence
                 init = double(1),      # Initial state probabilities
                 rate = double(2),      # Emission probabilities
                 probTrans = double(3)  # Transition probabilities
  ) {
    # Dimensions
    n_states <- length(init)
    K <- length(x)
    J <- dim(rate)[2]
    # Forward (alpha) matrix
    alpha <- matrix(0, nrow = K, ncol = n_states)
    sampled_states <- numeric(K)
    lambda <- nimNumeric(value = 0.0, length = n_states)
    # ---- Forward Pass ----
    for (t in 1:K) {
      lambda[2:(J + 1)] <- rate[t, ]
      Pdiag <- dpois(x[t], lambda, log = 0)
      if (t == 1) {
        alpha[t, ] <- init * Pdiag
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1]) * Pdiag
      }
      alpha[t, ] <- alpha[t, ] / sum(alpha[t, ])
    }
    # ---- Backward Sampling ----
    sampled_states[K] <- rcat(1, alpha[K, ])
    for (t in 1:(K - 1)) {
      rev_t <- K - t
      back_probs <- probTrans[, sampled_states[rev_t + 1], rev_t] * alpha[rev_t, ]
      back_probs <- back_probs / sum(back_probs)
      sampled_states[rev_t] <- rcat(1, back_probs)
    }
    returnType(double(1))
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Fast Banded Continuous-Mark JS FFBS (Vectorized over n_obs)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_det
sample_det_mark_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # n_obs x K binary capture indicator matrix
                 xi = double(1),         # length K entry probabilities
                 alpha = double(2),      # K x J entrance state probabilities
                 phi = double(2),        # (K - 1) x J active-state survival probabilities
                 Psi = double(3),        # J x J x (K - 1) active-state transition matrices
                 prob = double(2),       # K x J active-state detection probabilities
                 emit_band = double(3),  # n_obs x K x W precomputed emission densities
                 j_lo = double(2),       # n_obs x K lower knot band index
                 j_hi = double(2),       # n_obs x K upper knot band index
                 first_cap = double(1),  # length n_obs first capture occasion
                 last_cap = double(1)    # length n_obs last capture occasion
  ) {
    returnType(double(2))

    n_obs <- dim(x)[1]
    K <- dim(x)[2]
    J <- dim(alpha)[2]
    W_max <- dim(emit_band)[3]
    n_int <- max(K - 1, 1)
    dead_state <- J + 2

    # ---- 1. Shared Active-State Tables (computed once across all individuals) ----
    Q <- nimArray(0.0, dim = c(J, J, n_int))
    u_act <- nimMatrix(0.0, nrow = K, ncol = J)
    s_act <- nimMatrix(0.0, nrow = n_int, ncol = J)
    v_act <- nimMatrix(1.0, nrow = K, ncol = J)
    w_post <- nimMatrix(0.0, nrow = n_int, ncol = J)

    for (j in 1:J) {
      u_act[1, j] <- xi[1] * alpha[1, j]
    }

    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          phi_tr <- phi[t, r]
          for (j in 1:J) {
            Q[r, j, t] <- phi_tr * Psi[r, j, t]
          }
        }
      }

      # Pre-first-capture forward recursion
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[t, r] <- (1.0 - prob[t, r]) * u_act[t, r]
        }
        for (j in 1:J) {
          acc_u <- 0.0
          for (r in 1:J) {
            acc_u <- acc_u + s_act[t, r] * Q[r, j, t]
          }
          u_act[t + 1, j] <- xi[t + 1] * alpha[t + 1, j] + acc_u
        }
      }

      # Post-last-capture backward recursion
      for (step in 1:(K - 1)) {
        t <- K - step
        for (j in 1:J) {
          w_post[t, j] <- (1.0 - prob[t + 1, j]) * v_act[t + 1, j]
        }
        for (r in 1:J) {
          acc_v <- 0.0
          for (j in 1:J) {
            acc_v <- acc_v + Q[r, j, t] * w_post[t, j]
          }
          v_act[t, r] <- (1.0 - phi[t, r]) + acc_v
        }
      }
    }

    # ---- 2. Reusable Per-Individual Buffers (no inner heap allocations) ----
    z_mat <- nimMatrix(0.0, nrow = n_obs, ncol = K)
    f_indiv <- nimMatrix(0.0, nrow = K, ncol = J)
    supp_lo <- nimNumeric(value = 1.0, length = K)
    supp_hi <- nimNumeric(value = 1.0, length = K)
    b_act <- nimNumeric(value = 0.0, length = J)
    pre_probs <- nimNumeric(value = 0.0, length = J + 1)
    post_probs <- nimNumeric(value = 0.0, length = J + 1)

    # ---- 3. Banded Two-Way Anchor FFBS per Observed Individual ----
    for (i in 1:n_obs) {
      fc <- first_cap[i]
      lc <- last_cap[i]

      # (a) Initialize at first capture occasion fc
      r_lo <- j_lo[i, fc]
      r_hi <- j_hi[i, fc]
      s_step <- 0.0
      for (j in r_lo:r_hi) {
        idx <- j - r_lo + 1
        e_val <- 1.0
        if (idx <= W_max) {
          e_val <- emit_band[i, fc, idx]
        }
        val <- u_act[fc, j] * prob[fc, j] * e_val
        f_indiv[fc, j] <- val
        s_step <- s_step + val
      }
      if (s_step > 0.0) {
        for (j in r_lo:r_hi) {
          f_indiv[fc, j] <- f_indiv[fc, j] / s_step
        }
      } else {
        unif_fc <- 1.0 / (r_hi - r_lo + 1.0)
        for (j in r_lo:r_hi) {
          f_indiv[fc, j] <- unif_fc
        }
      }
      supp_lo[fc] <- r_lo
      supp_hi[fc] <- r_hi

      # (b) Sparse forward filtering strictly over (fc + 1):lc
      if (lc > fc) {
        for (t in (fc + 1):lc) {
          if (x[i, t] != 0.0) {
            c_lo <- j_lo[i, t]
            c_hi <- j_hi[i, t]
            s_step <- 0.0
            for (j in c_lo:c_hi) {
              acc_f <- 0.0
              for (r in r_lo:r_hi) {
                acc_f <- acc_f + f_indiv[t - 1, r] * Q[r, j, t - 1]
              }
              idx <- j - c_lo + 1
              e_val <- 1.0
              if (idx <= W_max) {
                e_val <- emit_band[i, t, idx]
              }
              val <- acc_f * prob[t, j] * e_val
              f_indiv[t, j] <- val
              s_step <- s_step + val
            }
            if (s_step > 0.0) {
              for (j in c_lo:c_hi) {
                f_indiv[t, j] <- f_indiv[t, j] / s_step
              }
            } else {
              unif_c <- 1.0 / (c_hi - c_lo + 1.0)
              for (j in c_lo:c_hi) {
                f_indiv[t, j] <- unif_c
              }
            }
            r_lo <- c_lo
            r_hi <- c_hi
          } else {
            s_step <- 0.0
            for (j in 1:J) {
              acc_f <- 0.0
              for (r in r_lo:r_hi) {
                acc_f <- acc_f + f_indiv[t - 1, r] * Q[r, j, t - 1]
              }
              val <- acc_f * (1.0 - prob[t, j])
              f_indiv[t, j] <- val
              s_step <- s_step + val
            }
            if (s_step > 0.0) {
              for (j in 1:J) {
                f_indiv[t, j] <- f_indiv[t, j] / s_step
              }
            } else {
              unif_m <- 1.0 / J
              for (j in 1:J) {
                f_indiv[t, j] <- unif_m
              }
            }
            r_lo <- 1.0
            r_hi <- J
          }
          supp_lo[t] <- r_lo
          supp_hi[t] <- r_hi
        }
      }

      # (c) Sample anchor state at last capture lc against shared backward table v_act
      lo_lc <- supp_lo[lc]
      hi_lc <- supp_hi[lc]
      len_b <- hi_lc - lo_lc + 1
      sum_b <- 0.0
      for (idx in 1:len_b) {
        j <- lo_lc + idx - 1
        val <- f_indiv[lc, j] * v_act[lc, j]
        b_act[idx] <- val
        sum_b <- sum_b + val
      }
      if (len_b < J) {
        for (idx in (len_b + 1):J) {
          b_act[idx] <- 0.0
        }
      }
      if (sum_b > 0.0) {
        for (idx in 1:len_b) {
          b_act[idx] <- b_act[idx] / sum_b
        }
      } else {
        unif_b <- 1.0 / len_b
        for (idx in 1:len_b) {
          b_act[idx] <- unif_b
        }
      }
      k_draw <- rcat(1, b_act)
      if (k_draw > len_b) k_draw <- len_b
      if (k_draw < 1) k_draw <- 1
      z_mat[i, lc] <- lo_lc + k_draw

      # (d) Banded backward sampling across interior capture span fc:(lc - 1)
      if (lc > fc) {
        n_back_int <- lc - fc
        for (step in 1:n_back_int) {
          t <- lc - step
          j_next <- z_mat[i, t + 1] - 1
          lo_t <- supp_lo[t]
          hi_t <- supp_hi[t]
          len_b <- hi_t - lo_t + 1
          sum_b <- 0.0
          for (idx in 1:len_b) {
            r <- lo_t + idx - 1
            val <- f_indiv[t, r] * Q[r, j_next, t]
            b_act[idx] <- val
            sum_b <- sum_b + val
          }
          if (len_b < J) {
            for (idx in (len_b + 1):J) {
              b_act[idx] <- 0.0
            }
          }
          if (sum_b > 0.0) {
            for (idx in 1:len_b) {
              b_act[idx] <- b_act[idx] / sum_b
            }
          } else {
            unif_b <- 1.0 / len_b
            for (idx in 1:len_b) {
              b_act[idx] <- unif_b
            }
          }
          k_draw <- rcat(1, b_act)
          if (k_draw > len_b) k_draw <- len_b
          if (k_draw < 1) k_draw <- 1
          z_mat[i, t] <- lo_t + k_draw
        }
      }

      # (e) Backward sampling prior to first capture 1:(fc - 1) using shared s_act
      if (fc > 1) {
        n_pre <- fc - 1
        for (step in 1:n_pre) {
          t <- fc - step
          if (z_mat[i, t + 1] == 1.0) {
            # Unentered at t + 1 implies deterministically unentered at all earlier occasions
            z_mat[i, t] <- 1.0
          } else {
            j_next <- z_mat[i, t + 1] - 1
            val0 <- xi[t + 1] * alpha[t + 1, j_next]
            pre_probs[1] <- val0
            sum_pre <- val0
            for (r in 1:J) {
              val_r <- s_act[t, r] * Q[r, j_next, t]
              pre_probs[r + 1] <- val_r
              sum_pre <- sum_pre + val_r
            }
            if (sum_pre > 0.0) {
              for (idx in 1:(J + 1)) {
                pre_probs[idx] <- pre_probs[idx] / sum_pre
              }
            } else {
              unif_pre <- 1.0 / (J + 1.0)
              for (idx in 1:(J + 1)) {
                pre_probs[idx] <- unif_pre
              }
            }
            st_pre <- rcat(1, pre_probs)
            z_mat[i, t] <- st_pre
          }
        }
      }

      # (f) Forward sampling after last capture (lc + 1):K using shared w_post
      if (lc < K) {
        for (t in lc:(K - 1)) {
          if (z_mat[i, t] == dead_state) {
            # Dead/exited is absorbing for all subsequent occasions
            z_mat[i, t + 1] <- dead_state
          } else {
            r_curr <- z_mat[i, t] - 1
            sum_post <- 0.0
            for (j in 1:J) {
              val_j <- Q[r_curr, j, t] * w_post[t, j]
              post_probs[j] <- val_j
              sum_post <- sum_post + val_j
            }
            val_dead <- 1.0 - phi[t, r_curr]
            post_probs[J + 1] <- val_dead
            sum_post <- sum_post + val_dead
            if (sum_post > 0.0) {
              for (idx in 1:(J + 1)) {
                post_probs[idx] <- post_probs[idx] / sum_post
              }
            } else {
              post_probs[J + 1] <- 1.0
            }
            st_post <- rcat(1, post_probs)
            z_mat[i, t + 1] <- st_post + 1
          }
        }
      }
    }

    return(z_mat)
  }
)
