# -----------------------------------------------------------------------------
# Fast Active-State Multistate JS Multinomial FFBS (Undetected Individuals)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_undet
sample_undet_ms_fast <- nimble::nimbleFunction(
  run = function(Nu = double(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 probObs = double(3)) {
    returnType(double(2))
    K        <- length(xi)
    J        <- dim(alpha)[2]
    n_states <- J + 2
    n_int    <- max(K - 1, 1)

    obs_off <- 0
    if (dim(probObs)[1] == J + 2) {
      obs_off <- 1
    }

    Nu_mat <- nimMatrix(0.0, nrow = n_states, ncol = K)
    if (Nu <= 0.0) {
      return(Nu_mat)
    }

    Q       <- nimArray(0.0, dim = c(J, J, n_int))
    s_unent <- nimNumeric(value = 0.0, length = K)
    s_act   <- nimMatrix(0.0, nrow = K, ncol = J)
    s_dead  <- nimNumeric(value = 0.0, length = K)

    su1 <- 1.0 - xi[1]
    if (su1 < 0.0) su1 <- 0.0
    s_unent[1] <- su1
    for (j in 1:J) {
      s_act[1, j] <- probObs[j + obs_off, 1, 1] * xi[1] * alpha[1, j]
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
          s_act[t + 1, j] <- probObs[j + obs_off, 1, t + 1] * u_next_j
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
      w_act  <- nimNumeric(value = 0.0, length = J + 1)
      w_dead <- nimNumeric(value = 0.0, length = J + 1)
      for (step in 1:(K - 1)) {
        t <- K - step

        Nu_mat[1, t] <- Nu_mat[1, t] + Nu_mat[1, t + 1]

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
