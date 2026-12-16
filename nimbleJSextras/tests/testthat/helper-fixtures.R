# Shared test fixtures and exact brute-force HMM path enumerator

make_test_js_params <- function(K = 4L, J = 2L, O = 3L, sum_xi = 1.0) {
  stopifnot(K >= 2L, J >= 1L, O >= 2L, sum_xi > 0.0, sum_xi <= 1.0)

  raw_xi <- seq(K, 1L)
  xi     <- sum_xi * raw_xi / sum(raw_xi)

  alpha <- matrix(0.0, nrow = K, ncol = J)
  for (t in seq_len(K)) {
    w <- seq_len(J) + 0.3 * t
    alpha[t, ] <- w / sum(w)
  }

  phi <- matrix(0.0, nrow = K - 1L, ncol = J)
  Psi <- array(0.0, dim = c(J, J, K - 1L))
  for (t in seq_len(K - 1L)) {
    phi[t, ] <- pmin(0.92, pmax(0.45, 0.82 - 0.06 * seq_len(J) - 0.02 * t))
    if (J == 1L) {
      Psi[1L, 1L, t] <- 1.0
    } else {
      m <- matrix(0.22 / (J - 1L), nrow = J, ncol = J)
      diag(m) <- 0.78
      Psi[, , t] <- m
    }
  }

  prob <- matrix(0.0, nrow = K, ncol = J)
  for (t in seq_len(K)) {
    prob[t, ] <- pmin(0.88, pmax(0.25, 0.65 - 0.10 * (seq_len(J) - 1L) - 0.02 * t))
  }

  size <- rep(3.0, K)
  if (K >= 2L) size[2L] <- 4.0
  rate <- 1.4 * prob

  # Active-state multistate observation array (J x O x K), category 1 = uncaptured
  probObs_act <- array(0.0, dim = c(J, O, K))
  for (t in seq_len(K)) {
    for (j in seq_len(J)) {
      probObs_act[j, 1L, t] <- 1.0 - prob[t, j]
      if (O == 2L) {
        probObs_act[j, 2L, t] <- prob[t, j]
      } else {
        cls <- rep(0.20 / (O - 2L), O - 1L)
        cls[min(j, O - 1L)] <- 0.80
        probObs_act[j, 2:O, t] <- prob[t, j] * (cls / sum(cls))
      }
    }
  }

  # Equivalent full (J + 2)-state HMM objects
  n_states     <- J + 2L
  probObs_full <- array(0.0, dim = c(n_states, O, K))
  probObs_bin  <- array(0.0, dim = c(n_states, 2L, K))
  for (t in seq_len(K)) {
    probObs_full[1L, 1L, t]       <- 1.0
    probObs_full[n_states, 1L, t] <- 1.0
    probObs_full[2:(J + 1L), , t] <- probObs_act[, , t]
    probObs_bin[, , t]            <- load_probObs_ms(prob[t, ])
  }

  init <- c(1.0 - xi[1L], xi[1L] * alpha[1L, ], 0.0)

  rem_unent <- max(0.0, 1.0 - sum(xi))
  probTrans <- array(0.0, dim = c(n_states, n_states, K - 1L))
  for (t in seq_len(K - 1L)) {
    S_t      <- rem_unent + sum(xi[(t + 1L):K])
    xi_tilde <- if (S_t > 0.0) min(1.0, xi[t + 1L] / S_t) else 0.0
    probTrans[, , t] <- load_Gamma_ms(
      xi_tilde = xi_tilde,
      alpha    = alpha[t + 1L, ],
      phi      = phi[t, ],
      Psi      = Psi[, , t]
    )
  }

  list(
    K            = K,
    J            = J,
    O            = O,
    n_states     = n_states,
    xi           = xi,
    alpha        = alpha,
    phi          = phi,
    Psi          = Psi,
    prob         = prob,
    size         = size,
    rate         = rate,
    probObs_act  = probObs_act,
    probObs_full = probObs_full,
    probObs_bin  = probObs_bin,
    init         = init,
    probTrans    = probTrans
  )
}

# Exact brute-force sum over all (J + 2)^K latent state sequences
# emit_mat: (J + 2) x K matrix with emit_mat[s, t] = P(obs_t | z_t = s)
bruteforce_hmm_paths <- function(init, probTrans, emit_mat) {
  n_states <- length(init)
  K        <- ncol(emit_mat)
  paths    <- as.matrix(expand.grid(rep(list(seq_len(n_states)), K)))

  w <- init[paths[, 1L]] * emit_mat[paths[, 1L], 1L]
  if (K >= 2L) {
    for (t in 2:K) {
      tr <- probTrans[cbind(paths[, t - 1L], paths[, t], t - 1L)]
      w  <- w * tr * emit_mat[paths[, t], t]
    }
  }

  lik  <- sum(w)
  marg <- matrix(0.0, nrow = n_states, ncol = K)
  if (lik > 0.0) {
    for (t in seq_len(K)) {
      for (s in seq_len(n_states)) {
        marg[s, t] <- sum(w[paths[, t] == s]) / lik
      }
    }
  }

  list(paths = paths, weights = w, lik = lik, marginals = marg)
}

# Validate single individual latent trajectory invariants in 1:(J + 2)
expect_valid_js_trajectory <- function(z, J, cap_occasions = integer(0)) {
  K          <- length(z)
  dead_state <- J + 2L

  expect_true(all(z %in% seq_len(dead_state)))

  # Pre-entry (1) can never reappear after leaving state 1
  if (K >= 2L) {
    for (t in 2:K) {
      if (z[t - 1L] > 1) expect_gt(z[t], 1)
      if (z[t - 1L] == dead_state) expect_equal(z[t], dead_state)
    }
  }

  # Must be active (2:(J + 1)) from first capture through last capture
  if (length(cap_occasions) > 0L) {
    span <- min(cap_occasions):max(cap_occasions)
    expect_true(all(z[span] >= 2 & z[span] <= (J + 1L)))
  }
}
