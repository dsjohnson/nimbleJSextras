#' Sample latent states for undetected individuals in Jolly-Seber models
#'
#' @description
#' Multinomial forward-filtering backward-sampling (FFBS) functions to simulate
#' latent state-by-occasion counts for superpopulation individuals that were
#' never observed during the capture-recapture study. Row \code{1} corresponds
#' to unentered (pre-entry), rows \code{2:(J + 1)} correspond to active states
#' \code{1:J}, and row \code{J + 2} corresponds to exited/dead.
#'
#' @name sample_undet
#' @aliases sample_undet sample_undet_ms sample_undet_binom sample_undet_pois sample_undet_mark_fast
#'
#' @param n Integer number of undetected individuals to simulate (for
#'   \code{sample_undet_ms}, \code{sample_undet_binom}, and \code{sample_undet_pois}).
#' @param Nu Non-negative scalar number of undetected individuals to simulate
#'   (for \code{sample_undet_mark_fast}).
#' @param init Numeric vector of initial state probabilities at time \code{t = 1}
#'   of length \code{J + 2} (where \code{J} is the number of intermediate active
#'   states, plus 1 initial unentered and 1 final exited state).
#' @param probObs Time-dependent 3D array of observation probabilities of
#'   dimensions \code{(J + 2) x O x K} (\code{O} = number of observation states).
#' @param probTrans Time-dependent 3D array of system state transition
#'   probabilities with dimensions \code{(J + 2) x (J + 2) x (K - 1)}.
#'   \code{probTrans[r, s, t]} is the probability of transitioning from state
#'   \code{r} at time \code{t} to state \code{s} at time \code{t + 1}.
#' @param prob 2D array (\code{K x J}) containing detection probabilities for
#'   each intermediate/active state \code{1:J} at time \code{t}.
#' @param size Numeric vector of trial counts for the binomial observation at
#'   each primary occasion (length \code{K}).
#' @param rate 2D array (\code{K x J}) containing Poisson detection rates for
#'   each intermediate/active state \code{1:J} at time \code{t}.
#' @param xi Numeric vector of unconditional entry probabilities across occasions
#'   (length \code{K}).
#' @param alpha 2D matrix (\code{K x J}) of active-state entrance probabilities
#'   at each occasion.
#' @param phi 2D matrix (\code{(K - 1) x J}) of active-state survival
#'   probabilities across intervals.
#' @param Psi 3D array (\code{J x J x (K - 1)}) of active-state transition
#'   probability matrices conditional on survival.
#'
#' @return A numeric matrix of dimensions \code{(J + 2) x K} containing the
#'   sampled count of undetected individuals in each system state across all
#'   occasions \code{1:K}.
#'
#' @export
#' @import nimble
sample_undet_ms <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 init = double(1),       # Initial state probabilities
                 probObs = double(3),    # Emission probabilities
                 probTrans = double(3)   # Transition probabilities
  ) {
    returnType(double(2))
    n_states <- dim(probTrans)[1]
    K <- dim(probObs)[3]
    sampled_states <- nimMatrix(0.0, nrow = n_states, ncol = K)
    if (n <= 0) {
      return(sampled_states)
    }

    alpha <- nimMatrix(0.0, nrow = K, ncol = n_states)
    draw_k <- nimNumeric(value = 0.0, length = n_states)

    # ---- Forward Pass ----
    for (t in 1:K) {
      if (t == 1) {
        alpha[t, ] <- init * probObs[, 1, t]
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1])[1, ] * probObs[, 1, t]
      }
      s_alpha <- sum(alpha[t, ])
      if (s_alpha > 0.0) {
        alpha[t, ] <- alpha[t, ] / s_alpha
      }
    }

    # ---- Backward Sampling ----
    sampled_states[, K] <- rmulti(1, n, alpha[K, ])
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        rev_t <- K - t
        for (k in 1:n_states) {
          n_next <- sampled_states[k, rev_t + 1]
          if (n_next > 0.0) {
            back_probs <- probTrans[, k, rev_t] * alpha[rev_t, ]
            s_bp <- sum(back_probs)
            if (s_bp > 0.0) {
              back_probs <- back_probs / s_bp
              draw_k <- rmulti(1, n_next, back_probs)
              for (r in 1:n_states) {
                sampled_states[r, rev_t] <- sampled_states[r, rev_t] + draw_k[r]
              }
            }
          }
        }
      }
    }
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Binomial (Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_undet
sample_undet_binom <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 init = double(1),       # Initial state probabilities
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3)   # Transition probabilities
  ) {
    returnType(double(2))
    n_states <- length(init)
    K <- dim(prob)[1]
    J <- dim(prob)[2]
    sampled_states <- nimMatrix(0.0, nrow = n_states, ncol = K)
    if (n <= 0) {
      return(sampled_states)
    }

    alpha <- nimMatrix(0.0, nrow = K, ncol = n_states)
    Pdiag <- nimNumeric(value = 1.0, length = n_states)
    draw_k <- nimNumeric(value = 0.0, length = n_states)

    # ---- Forward Pass ----
    for (t in 1:K) {
      for (k in 1:J) Pdiag[k + 1] <- (1.0 - prob[t, k])^size[t]
      if (t == 1) {
        alpha[t, ] <- init * Pdiag
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1])[1, ] * Pdiag
      }
      s_alpha <- sum(alpha[t, ])
      if (s_alpha > 0.0) {
        alpha[t, ] <- alpha[t, ] / s_alpha
      }
    }

    # ---- Backward Sampling ----
    sampled_states[, K] <- rmulti(1, n, alpha[K, ])
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        rev_t <- K - t
        for (k in 1:n_states) {
          n_next <- sampled_states[k, rev_t + 1]
          if (n_next > 0.0) {
            back_probs <- probTrans[, k, rev_t] * alpha[rev_t, ]
            s_bp <- sum(back_probs)
            if (s_bp > 0.0) {
              back_probs <- back_probs / s_bp
              draw_k <- rmulti(1, n_next, back_probs)
              for (r in 1:n_states) {
                sampled_states[r, rev_t] <- sampled_states[r, rev_t] + draw_k[r]
              }
            }
          }
        }
      }
    }
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Poisson (Continuous-Time Robust Design)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_undet
sample_undet_pois <- nimble::nimbleFunction(
  run = function(n = integer(0, default = 1),
                 init = double(1),       # Initial state probabilities
                 rate = double(2),
                 probTrans = double(3)   # Transition probabilities
  ) {
    returnType(double(2))
    n_states <- length(init)
    K <- dim(rate)[1]
    J <- dim(rate)[2]
    sampled_states <- nimMatrix(0.0, nrow = n_states, ncol = K)
    if (n <= 0) {
      return(sampled_states)
    }

    alpha <- nimMatrix(0.0, nrow = K, ncol = n_states)
    Pdiag <- nimNumeric(value = 1.0, length = n_states)
    draw_k <- nimNumeric(value = 0.0, length = n_states)

    # ---- Forward Pass ----
    for (t in 1:K) {
      Pdiag[2:(J + 1)] <- exp(-rate[t, ])
      if (t == 1) {
        alpha[t, ] <- init * Pdiag
      } else {
        alpha[t, ] <- (alpha[t - 1, ] %*% probTrans[, , t - 1])[1, ] * Pdiag
      }
      s_alpha <- sum(alpha[t, ])
      if (s_alpha > 0.0) {
        alpha[t, ] <- alpha[t, ] / s_alpha
      }
    }

    # ---- Backward Sampling ----
    sampled_states[, K] <- rmulti(1, n, alpha[K, ])
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        rev_t <- K - t
        for (k in 1:n_states) {
          n_next <- sampled_states[k, rev_t + 1]
          if (n_next > 0.0) {
            back_probs <- probTrans[, k, rev_t] * alpha[rev_t, ]
            s_bp <- sum(back_probs)
            if (s_bp > 0.0) {
              back_probs <- back_probs / s_bp
              draw_k <- rmulti(1, n_next, back_probs)
              for (r in 1:n_states) {
                sampled_states[r, rev_t] <- sampled_states[r, rev_t] + draw_k[r]
              }
            }
          }
        }
      }
    }
    return(sampled_states)
  }
)

# -----------------------------------------------------------------------------
# Fast Active-State Continuous-Mark JS Multinomial FFBS
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_undet
sample_undet_mark_fast <- nimble::nimbleFunction(
  run = function(Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2)) {
    returnType(double(2))
    K <- length(xi)
    J <- dim(alpha)[2]
    n_states <- J + 2
    n_int <- max(K - 1, 1)

    Nu_mat <- nimMatrix(0.0, nrow = n_states, ncol = K)
    if (Nu <= 0.0) {
      return(Nu_mat)
    }

    Q <- nimArray(0.0, dim = c(J, J, n_int))
    s_unent <- nimNumeric(value = 0.0, length = K)
    s_act <- nimMatrix(0.0, nrow = K, ncol = J)
    s_dead <- nimNumeric(value = 0.0, length = K)

    su1 <- 1.0 - xi[1]
    if (su1 < 0.0) su1 <- 0.0
    s_unent[1] <- su1
    for (j in 1:J) {
      s_act[1, j] <- (1.0 - prob[1, j]) * xi[1] * alpha[1, j]
    }
    s_dead[1] <- 0.0

    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          phi_tr <- phi[t, r]
          for (j in 1:J) {
            Q[r, j, t] <- phi_tr * Psi[r, j, t]
          }
        }
      }

      # Forward filtering pass conditioned on all-zero capture history
      for (t in 1:(K - 1)) {
        su_next <- s_unent[t] - xi[t + 1]
        if (su_next < 0.0) su_next <- 0.0
        s_unent[t + 1] <- su_next

        dead_add <- 0.0
        for (r in 1:J) {
          dead_add <- dead_add + s_act[t, r] * (1.0 - phi[t, r])
        }
        s_dead[t + 1] <- s_dead[t] + dead_add

        for (j in 1:J) {
          acc_u <- 0.0
          for (r in 1:J) {
            acc_u <- acc_u + s_act[t, r] * Q[r, j, t]
          }
          u_next_j <- xi[t + 1] * alpha[t + 1, j] + acc_u
          s_act[t + 1, j] <- (1.0 - prob[t + 1, j]) * u_next_j
        }
      }
    }

    # Sample terminal state counts at occasion K
    f_K <- nimNumeric(value = 0.0, length = n_states)
    f_K[1] <- s_unent[K]
    for (j in 1:J) {
      f_K[j + 1] <- s_act[K, j]
    }
    f_K[n_states] <- s_dead[K]
    sum_fK <- sum(f_K)
    if (sum_fK > 0.0) {
      for (m in 1:n_states) f_K[m] <- f_K[m] / sum_fK
    } else {
      f_K[n_states] <- 1.0
    }
    draw_K <- rmulti(1, size = Nu, prob = f_K)
    for (m in 1:n_states) {
      Nu_mat[m, K] <- draw_K[m]
    }

    # Backward Multinomial FFBS sweep across occasions (K - 1):1
    if (K >= 2) {
      w_act <- nimNumeric(value = 0.0, length = J + 1)
      w_dead <- nimNumeric(value = 0.0, length = J + 1)
      for (step in 1:(K - 1)) {
        t <- K - step

        # State 1 (unentered) at t + 1 was deterministically state 1 at t
        Nu_mat[1, t] <- Nu_mat[1, t] + Nu_mat[1, t + 1]

        # Active states 2:(J + 1) at t + 1 -> precursors in 1:(J + 1) at t
        for (j in 1:J) {
          n_act_j <- Nu_mat[j + 1, t + 1]
          if (n_act_j > 0.0) {
            w0 <- xi[t + 1] * alpha[t + 1, j]
            w_act[1] <- w0
            sum_w <- w0
            for (r in 1:J) {
              wr <- s_act[t, r] * Q[r, j, t]
              w_act[r + 1] <- wr
              sum_w <- sum_w + wr
            }
            if (sum_w > 0.0) {
              for (idx in 1:(J + 1)) w_act[idx] <- w_act[idx] / sum_w
            } else {
              for (idx in 1:(J + 1)) w_act[idx] <- 0.0
              w_act[1] <- 1.0
            }
            draw_act <- rmulti(1, size = n_act_j, prob = w_act)
            for (idx in 1:(J + 1)) {
              Nu_mat[idx, t] <- Nu_mat[idx, t] + draw_act[idx]
            }
          }
        }

        # Dead state J + 2 at t + 1 -> precursors in 2:(J + 2) at t
        n_dead_next <- Nu_mat[n_states, t + 1]
        if (n_dead_next > 0.0) {
          sum_d <- 0.0
          for (r in 1:J) {
            dr <- s_act[t, r] * (1.0 - phi[t, r])
            w_dead[r] <- dr
            sum_d <- sum_d + dr
          }
          d_stay <- s_dead[t]
          w_dead[J + 1] <- d_stay
          sum_d <- sum_d + d_stay
          if (sum_d > 0.0) {
            for (idx in 1:(J + 1)) w_dead[idx] <- w_dead[idx] / sum_d
          } else {
            for (idx in 1:(J + 1)) w_dead[idx] <- 0.0
            w_dead[J + 1] <- 1.0
          }
          draw_dead <- rmulti(1, size = n_dead_next, prob = w_dead)
          for (r in 1:J) {
            Nu_mat[r + 1, t] <- Nu_mat[r + 1, t] + draw_dead[r]
          }
          Nu_mat[n_states, t] <- Nu_mat[n_states, t] + draw_dead[J + 1]
        }
      }
    }

    return(Nu_mat)
  }
)
