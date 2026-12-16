# -----------------------------------------------------------------------------
# Fast Active-State Multistate JS Weighted Multinomial FFBS (Abundance Counts)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_det
sample_det_ms_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # n_hist x K multistate capture matrix
                 weight = double(1),     # length n_hist row multiplicities
                 xi = double(1),         # length K entry probabilities
                 alpha = double(2),      # K x J entrance state probabilities
                 phi = double(2),        # (K - 1) x J active survival probabilities
                 Psi = double(3),        # J x J x (K - 1) active transition matrices
                 probObs = double(3),    # J x O x K (or (J + 2) x O x K)
                 first_cap = double(1),  # length n_hist first capture occasion
                 last_cap = double(1)    # length n_hist last capture occasion
  ) {
    returnType(double(2))

    n_hist   <- dim(x)[1]
    K        <- dim(x)[2]
    J        <- dim(alpha)[2]
    n_states <- J + 2
    n_int    <- max(K - 1, 1)
    b_cap    <- max(J, 2)

    obs_off <- 0
    if (dim(probObs)[1] == J + 2) {
      obs_off <- 1
    }

    # ---- 1. Shared Active-State Tables ----
    Q      <- nimArray(0.0, dim = c(J, J, n_int))
    u_act  <- nimMatrix(0.0, nrow = K, ncol = J)
    s_act  <- nimMatrix(0.0, nrow = n_int, ncol = J)
    v_act  <- nimMatrix(1.0, nrow = K, ncol = J)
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

      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[t, r] <- probObs[r + obs_off, 1, t] * u_act[t, r]
        }
        for (j in 1:J) {
          acc_u <- 0.0
          for (r in 1:J) {
            acc_u <- acc_u + s_act[t, r] * Q[r, j, t]
          }
          u_act[t + 1, j] <- xi[t + 1] * alpha[t + 1, j] + acc_u
        }
      }

      for (step in 1:(K - 1)) {
        t <- K - step
        for (j in 1:J) {
          w_post[t, j] <- probObs[j + obs_off, 1, t + 1] * v_act[t + 1, j]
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

    # ---- 2. Reusable Buffers ----
    N_obs_mat  <- nimMatrix(0.0, nrow = n_states, ncol = K)
    f_indiv    <- nimMatrix(0.0, nrow = K, ncol = J)
    supp_idx   <- nimMatrix(1.0, nrow = K, ncol = J)
    supp_len   <- nimNumeric(value = 1.0, length = K)
    b_act      <- nimNumeric(value = 0.0, length = b_cap)
    draw_b     <- nimNumeric(value = 0.0, length = b_cap)
    pre_probs  <- nimNumeric(value = 0.0, length = J + 1)
    draw_pre   <- nimNumeric(value = 0.0, length = J + 1)
    post_probs <- nimNumeric(value = 0.0, length = J + 1)
    draw_post  <- nimNumeric(value = 0.0, length = J + 1)
    c_anchor   <- nimNumeric(value = 0.0, length = J)
    c_curr     <- nimNumeric(value = 0.0, length = J)
    c_buf      <- nimNumeric(value = 0.0, length = J)

    # ---- 3. Weighted Two-Way Anchor Multinomial FFBS per Unique History ----
    for (i in 1:n_hist) {
      w_i <- weight[i]
      if (w_i > 0.0) {
        fc <- first_cap[i]
        lc <- last_cap[i]

        # (a) Initialize forward filter at first capture occasion fc
        o_fc   <- x[i, fc]
        s_step <- 0.0
        n_nz   <- 0
        for (j in 1:J) {
          e_jo <- probObs[j + obs_off, o_fc, fc]
          if (e_jo > 0.0) {
            val <- u_act[fc, j] * e_jo
            if (val > 0.0) {
              f_indiv[fc, j] <- val
              s_step <- s_step + val
              n_nz   <- n_nz + 1
              supp_idx[fc, n_nz] <- j
            } else {
              f_indiv[fc, j] <- 0.0
            }
          } else {
            f_indiv[fc, j] <- 0.0
          }
        }
        if (s_step > 0.0) {
          for (idx in 1:n_nz) {
            j <- supp_idx[fc, idx]
            f_indiv[fc, j] <- f_indiv[fc, j] / s_step
          }
          supp_len[fc] <- n_nz
        } else {
          unif_j <- 1.0 / J
          for (j in 1:J) {
            f_indiv[fc, j]  <- unif_j
            supp_idx[fc, j] <- j
          }
          supp_len[fc] <- J
        }

        # (b) Sparse forward filtering across (fc + 1):lc
        if (lc > fc) {
          for (t in (fc + 1):lc) {
            o_t       <- x[i, t]
            n_prev    <- supp_len[t - 1]
            s_step    <- 0.0
            n_nz      <- 0
            for (j in 1:J) {
              e_jo <- probObs[j + obs_off, o_t, t]
              if (e_jo > 0.0) {
                acc_f <- 0.0
                for (idx in 1:n_prev) {
                  r <- supp_idx[t - 1, idx]
                  acc_f <- acc_f + f_indiv[t - 1, r] * Q[r, j, t - 1]
                }
                val <- acc_f * e_jo
                if (val > 0.0) {
                  f_indiv[t, j] <- val
                  s_step <- s_step + val
                  n_nz   <- n_nz + 1
                  supp_idx[t, n_nz] <- j
                } else {
                  f_indiv[t, j] <- 0.0
                }
              } else {
                f_indiv[t, j] <- 0.0
              }
            }
            if (s_step > 0.0) {
              for (idx in 1:n_nz) {
                j <- supp_idx[t, idx]
                f_indiv[t, j] <- f_indiv[t, j] / s_step
              }
              supp_len[t] <- n_nz
            } else {
              unif_j <- 1.0 / J
              for (j in 1:J) {
                f_indiv[t, j]  <- unif_j
                supp_idx[t, j] <- j
              }
              supp_len[t] <- J
            }
          }
        }

        # (c) Sample anchor state counts at last capture lc
        for (j in 1:J) {
          c_anchor[j] <- 0.0
        }
        len_b <- supp_len[lc]
        if (len_b <= 1) {
          j_only <- supp_idx[lc, 1]
          c_anchor[j_only] <- w_i
        } else {
          sum_b <- 0.0
          for (idx in 1:len_b) {
            j <- supp_idx[lc, idx]
            val <- f_indiv[lc, j] * v_act[lc, j]
            b_act[idx] <- val
            sum_b <- sum_b + val
          }
          if (len_b < b_cap) {
            for (idx in (len_b + 1):b_cap) {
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
          if (w_i == 1.0) {
            k_draw <- rcat(1, b_act)
            if (k_draw > len_b) k_draw <- len_b
            if (k_draw < 1) k_draw <- 1
            j_sel <- supp_idx[lc, k_draw]
            c_anchor[j_sel] <- 1.0
          } else {
            draw_b <- rmulti(1, size = w_i, prob = b_act)
            for (idx in 1:len_b) {
              j_sel <- supp_idx[lc, idx]
              c_anchor[j_sel] <- draw_b[idx]
            }
          }
        }
        for (j in 1:J) {
          c_curr[j] <- c_anchor[j]
          N_obs_mat[j + 1, lc] <- N_obs_mat[j + 1, lc] + c_anchor[j]
        }

        # (d) Backward multinomial sampling across interior span fc:(lc - 1)
        if (lc > fc) {
          n_back_int <- lc - fc
          for (step in 1:n_back_int) {
            t <- lc - step
            for (r in 1:J) {
              c_buf[r] <- 0.0
            }
            len_b <- supp_len[t]
            if (len_b <= 1) {
              r_only <- supp_idx[t, 1]
              c_buf[r_only] <- w_i
            } else {
              if (len_b < b_cap) {
                for (idx in (len_b + 1):b_cap) {
                  b_act[idx] <- 0.0
                }
              }
              for (j_next in 1:J) {
                cnt <- c_curr[j_next]
                if (cnt > 0.0) {
                  sum_b <- 0.0
                  for (idx in 1:len_b) {
                    r <- supp_idx[t, idx]
                    val <- f_indiv[t, r] * Q[r, j_next, t]
                    b_act[idx] <- val
                    sum_b <- sum_b + val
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
                  if (cnt == 1.0) {
                    k_draw <- rcat(1, b_act)
                    if (k_draw > len_b) k_draw <- len_b
                    if (k_draw < 1) k_draw <- 1
                    r_sel <- supp_idx[t, k_draw]
                    c_buf[r_sel] <- c_buf[r_sel] + 1.0
                  } else {
                    draw_b <- rmulti(1, size = cnt, prob = b_act)
                    for (idx in 1:len_b) {
                      r_sel <- supp_idx[t, idx]
                      c_buf[r_sel] <- c_buf[r_sel] + draw_b[idx]
                    }
                  }
                }
              }
            }
            for (r in 1:J) {
              c_curr[r] <- c_buf[r]
              N_obs_mat[r + 1, t] <- N_obs_mat[r + 1, t] + c_buf[r]
            }
          }
        }

        # (e) Backward sampling prior to first capture 1:(fc - 1)
        if (fc > 1) {
          c_unent <- 0.0
          n_pre   <- fc - 1
          for (step in 1:n_pre) {
            t <- fc - step
            c_unent_prev <- c_unent
            for (r in 1:J) {
              c_buf[r] <- 0.0
            }
            for (j_next in 1:J) {
              cnt <- c_curr[j_next]
              if (cnt > 0.0) {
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
                  for (idx in 1:(J + 1)) {
                    pre_probs[idx] <- 0.0
                  }
                  pre_probs[1] <- 1.0
                }
                if (cnt == 1.0) {
                  st_pre <- rcat(1, pre_probs)
                  if (st_pre == 1) {
                    c_unent_prev <- c_unent_prev + 1.0
                  } else {
                    c_buf[st_pre - 1] <- c_buf[st_pre - 1] + 1.0
                  }
                } else {
                  draw_pre     <- rmulti(1, size = cnt, prob = pre_probs)
                  c_unent_prev <- c_unent_prev + draw_pre[1]
                  for (r in 1:J) {
                    c_buf[r] <- c_buf[r] + draw_pre[r + 1]
                  }
                }
              }
            }
            c_unent <- c_unent_prev
            N_obs_mat[1, t] <- N_obs_mat[1, t] + c_unent
            for (r in 1:J) {
              c_curr[r] <- c_buf[r]
              N_obs_mat[r + 1, t] <- N_obs_mat[r + 1, t] + c_buf[r]
            }
          }
        }

        # (f) Forward sampling after last capture (lc + 1):K
        if (lc < K) {
          for (j in 1:J) {
            c_curr[j] <- c_anchor[j]
          }
          c_dead <- 0.0
          for (t in lc:(K - 1)) {
            c_dead_next <- c_dead
            for (j in 1:J) {
              c_buf[j] <- 0.0
            }
            for (r_curr in 1:J) {
              cnt <- c_curr[r_curr]
              if (cnt > 0.0) {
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
                  for (idx in 1:(J + 1)) {
                    post_probs[idx] <- 0.0
                  }
                  post_probs[J + 1] <- 1.0
                }
                if (cnt == 1.0) {
                  st_post <- rcat(1, post_probs)
                  if (st_post == J + 1) {
                    c_dead_next <- c_dead_next + 1.0
                  } else {
                    c_buf[st_post] <- c_buf[st_post] + 1.0
                  }
                } else {
                  draw_post <- rmulti(1, size = cnt, prob = post_probs)
                  for (j in 1:J) {
                    c_buf[j] <- c_buf[j] + draw_post[j]
                  }
                  c_dead_next <- c_dead_next + draw_post[J + 1]
                }
              }
            }
            c_dead <- c_dead_next
            for (j in 1:J) {
              c_curr[j] <- c_buf[j]
              N_obs_mat[j + 1, t + 1] <- N_obs_mat[j + 1, t + 1] + c_buf[j]
            }
            N_obs_mat[n_states, t + 1] <- N_obs_mat[n_states, t + 1] + c_dead
          }
        }
      }
    }

    return(N_obs_mat)
  }
)

# -----------------------------------------------------------------------------
# Fast Active-State Multistate JS Individual Trajectory FFBS (n_obs x K)
# -----------------------------------------------------------------------------
#' @export
#' @import nimble
#' @rdname sample_det
sample_det_traj_ms_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # n_obs x K uncollapsed capture matrix
                 xi = double(1),         # length K
                 alpha = double(2),      # K x J
                 phi = double(2),        # (K - 1) x J
                 Psi = double(3),        # J x J x (K - 1)
                 probObs = double(3),    # J x O x K (or (J + 2) x O x K)
                 first_cap = double(1),  # length n_obs
                 last_cap = double(1)    # length n_obs
  ) {
    returnType(double(2))

    n_obs      <- dim(x)[1]
    K          <- dim(x)[2]
    J          <- dim(alpha)[2]
    n_int      <- max(K - 1, 1)
    b_cap      <- max(J, 2)
    dead_state <- J + 2

    obs_off <- 0
    if (dim(probObs)[1] == J + 2) {
      obs_off <- 1
    }

    Q      <- nimArray(0.0, dim = c(J, J, n_int))
    u_act  <- nimMatrix(0.0, nrow = K, ncol = J)
    s_act  <- nimMatrix(0.0, nrow = n_int, ncol = J)
    v_act  <- nimMatrix(1.0, nrow = K, ncol = J)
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

      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[t, r] <- probObs[r + obs_off, 1, t] * u_act[t, r]
        }
        for (j in 1:J) {
          acc_u <- 0.0
          for (r in 1:J) {
            acc_u <- acc_u + s_act[t, r] * Q[r, j, t]
          }
          u_act[t + 1, j] <- xi[t + 1] * alpha[t + 1, j] + acc_u
        }
      }

      for (step in 1:(K - 1)) {
        t <- K - step
        for (j in 1:J) {
          w_post[t, j] <- probObs[j + obs_off, 1, t + 1] * v_act[t + 1, j]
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

    z_mat      <- nimMatrix(0.0, nrow = n_obs, ncol = K)
    f_indiv    <- nimMatrix(0.0, nrow = K, ncol = J)
    supp_idx   <- nimMatrix(1.0, nrow = K, ncol = J)
    supp_len   <- nimNumeric(value = 1.0, length = K)
    b_act      <- nimNumeric(value = 0.0, length = b_cap)
    pre_probs  <- nimNumeric(value = 0.0, length = J + 1)
    post_probs <- nimNumeric(value = 0.0, length = J + 1)

    for (i in 1:n_obs) {
      fc   <- first_cap[i]
      lc   <- last_cap[i]
      o_fc <- x[i, fc]

      s_step <- 0.0
      n_nz   <- 0
      for (j in 1:J) {
        e_jo <- probObs[j + obs_off, o_fc, fc]
        if (e_jo > 0.0) {
          val <- u_act[fc, j] * e_jo
          if (val > 0.0) {
            f_indiv[fc, j] <- val
            s_step <- s_step + val
            n_nz   <- n_nz + 1
            supp_idx[fc, n_nz] <- j
          } else {
            f_indiv[fc, j] <- 0.0
          }
        } else {
          f_indiv[fc, j] <- 0.0
        }
      }
      if (s_step > 0.0) {
        for (idx in 1:n_nz) {
          j <- supp_idx[fc, idx]
          f_indiv[fc, j] <- f_indiv[fc, j] / s_step
        }
        supp_len[fc] <- n_nz
      } else {
        unif_j <- 1.0 / J
        for (j in 1:J) {
          f_indiv[fc, j]  <- unif_j
          supp_idx[fc, j] <- j
        }
        supp_len[fc] <- J
      }

      if (lc > fc) {
        for (t in (fc + 1):lc) {
          o_t    <- x[i, t]
          n_prev <- supp_len[t - 1]
          s_step <- 0.0
          n_nz   <- 0
          for (j in 1:J) {
            e_jo <- probObs[j + obs_off, o_t, t]
            if (e_jo > 0.0) {
              acc_f <- 0.0
              for (idx in 1:n_prev) {
                r <- supp_idx[t - 1, idx]
                acc_f <- acc_f + f_indiv[t - 1, r] * Q[r, j, t - 1]
              }
              val <- acc_f * e_jo
              if (val > 0.0) {
                f_indiv[t, j] <- val
                s_step <- s_step + val
                n_nz   <- n_nz + 1
                supp_idx[t, n_nz] <- j
              } else {
                f_indiv[t, j] <- 0.0
              }
            } else {
              f_indiv[t, j] <- 0.0
            }
          }
          if (s_step > 0.0) {
            for (idx in 1:n_nz) {
              j <- supp_idx[t, idx]
              f_indiv[t, j] <- f_indiv[t, j] / s_step
            }
            supp_len[t] <- n_nz
          } else {
            unif_j <- 1.0 / J
            for (j in 1:J) {
              f_indiv[t, j]  <- unif_j
              supp_idx[t, j] <- j
            }
            supp_len[t] <- J
          }
        }
      }

      len_b <- supp_len[lc]
      if (len_b <= 1) {
        z_mat[i, lc] <- supp_idx[lc, 1] + 1
      } else {
        sum_b <- 0.0
        for (idx in 1:len_b) {
          j <- supp_idx[lc, idx]
          val <- f_indiv[lc, j] * v_act[lc, j]
          b_act[idx] <- val
          sum_b <- sum_b + val
        }
        if (len_b < b_cap) {
          for (idx in (len_b + 1):b_cap) {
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
        z_mat[i, lc] <- supp_idx[lc, k_draw] + 1
      }

      if (lc > fc) {
        n_back_int <- lc - fc
        for (step in 1:n_back_int) {
          t      <- lc - step
          j_next <- z_mat[i, t + 1] - 1
          len_b  <- supp_len[t]
          if (len_b <= 1) {
            z_mat[i, t] <- supp_idx[t, 1] + 1
          } else {
            sum_b <- 0.0
            for (idx in 1:len_b) {
              r <- supp_idx[t, idx]
              val <- f_indiv[t, r] * Q[r, j_next, t]
              b_act[idx] <- val
              sum_b <- sum_b + val
            }
            if (len_b < b_cap) {
              for (idx in (len_b + 1):b_cap) {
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
            z_mat[i, t] <- supp_idx[t, k_draw] + 1
          }
        }
      }

      if (fc > 1) {
        n_pre <- fc - 1
        for (step in 1:n_pre) {
          t <- fc - step
          if (z_mat[i, t + 1] == 1.0) {
            z_mat[i, t] <- 1.0
          } else {
            j_next <- z_mat[i, t + 1] - 1
            val0   <- xi[t + 1] * alpha[t + 1, j_next]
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
              for (idx in 1:(J + 1)) {
                pre_probs[idx] <- 0.0
              }
              pre_probs[1] <- 1.0
            }
            z_mat[i, t] <- rcat(1, pre_probs)
          }
        }
      }

      if (lc < K) {
        for (t in lc:(K - 1)) {
          if (z_mat[i, t] == dead_state) {
            z_mat[i, t + 1] <- dead_state
          } else {
            r_curr   <- z_mat[i, t] - 1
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
              for (idx in 1:(J + 1)) {
                post_probs[idx] <- 0.0
              }
              post_probs[J + 1] <- 1.0
            }
            z_mat[i, t + 1] <- rcat(1, post_probs) + 1
          }
        }
      }
    }

    return(z_mat)
  }
)
