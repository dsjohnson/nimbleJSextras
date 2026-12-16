test_that("observed trajectory FFBS samplers preserve invariants and match analytical posteriors", {
  pars  <- make_test_js_params(K = 3L, J = 2L, O = 3L)
  B     <- 1500L
  set.seed(303)

  # 1. sample_det_ms against exact brute-force conditional marginals
  x_ms    <- c(1, 2, 1)
  emit_ms <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) emit_ms[, t] <- pars$probObs_full[, x_ms[t], t]
  bf_ms   <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_ms)

  counts_ms <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (b in seq_len(B)) {
    z <- rJSCond_ms(1L, x_ms, pars$init, pars$probObs_full, pars$probTrans)
    if (b <= 10L) expect_valid_js_trajectory(z, pars$J, cap_occasions = 2L)
    for (t in seq_len(pars$K)) counts_ms[z[t], t] <- counts_ms[z[t], t] + 1.0
  }
  expect_equal(counts_ms / B, bf_ms$marginals, tolerance = 0.045)

  # 2. sample_det_traj_ms_fast against exact brute-force conditional marginals
  x_ms_mat <- matrix(x_ms, nrow = B, ncol = pars$K, byrow = TRUE)
  z_traj   <- sample_det_traj_ms_fast(
    x_ms_mat, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act,
    first_cap = rep(2.0, B), last_cap = rep(2.0, B)
  )
  expect_identical(dim(z_traj), c(B, pars$K))
  expect_valid_js_trajectory(z_traj[1L, ], pars$J, cap_occasions = 2L)
  emp_traj <- sapply(seq_len(pars$K), function(t) tabulate(z_traj[, t], nbins = pars$n_states)) / B
  expect_equal(emp_traj, bf_ms$marginals, tolerance = 0.045)

  # 3. sample_det_binom & sample_det_pois against brute-force marginals
  x_bin    <- c(0, 2, 0)
  emit_bin <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) {
    emit_bin[c(1L, pars$n_states), t] <- dbinom(x_bin[t], pars$size[t], 0.0)
    emit_bin[2:(pars$J + 1L), t]      <- dbinom(x_bin[t], pars$size[t], pars$prob[t, ])
  }
  bf_bin <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_bin)
  counts_bin <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (b in seq_len(B)) {
    z <- rJSCond_binom(1L, x_bin, pars$init, pars$prob, pars$size, pars$probTrans)
    for (t in seq_len(pars$K)) counts_bin[z[t], t] <- counts_bin[z[t], t] + 1.0
  }
  expect_equal(counts_bin / B, bf_bin$marginals, tolerance = 0.045)

  x_pois    <- c(1, 0, 0)
  emit_pois <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) {
    emit_pois[c(1L, pars$n_states), t] <- dpois(x_pois[t], 0.0)
    emit_pois[2:(pars$J + 1L), t]      <- dpois(x_pois[t], pars$rate[t, ])
  }
  bf_pois <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_pois)
  counts_pois <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (b in seq_len(B)) {
    z <- rJSCond_pois(1L, x_pois, pars$init, pars$rate, pars$probTrans)
    for (t in seq_len(pars$K)) counts_pois[z[t], t] <- counts_pois[z[t], t] + 1.0
  }
  expect_equal(counts_pois / B, bf_pois$marginals, tolerance = 0.045)

  # 4. sample_det_mark_fast against brute-force Gaussian mark conditional posterior
  knots      <- c(-0.7, 0.7)
  sigma_knot <- 0.6
  x_mk1      <- c(0, 1, 0)
  m_mk1      <- c(NA, 0.25, NA)
  emit_mk <- matrix(1.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) {
    if (x_mk1[t] == 1) {
      emit_mk[c(1L, pars$n_states), t] <- 0.0
      emit_mk[2:(pars$J + 1L), t]      <- pars$prob[t, ] * dnorm(m_mk1[t], knots, sigma_knot)
    } else {
      emit_mk[2:(pars$J + 1L), t] <- 1.0 - pars$prob[t, ]
    }
  }
  bf_mk <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_mk)

  x_mk_rep <- matrix(x_mk1, nrow = B, ncol = pars$K, byrow = TRUE)
  m_mk_rep <- matrix(m_mk1, nrow = B, ncol = pars$K, byrow = TRUE)
  b_mk     <- prep_mark_bands(x_mk_rep, m_mk_rep, knots, sigma_knot, z_cut = Inf)
  z_mk     <- rJSCond_mark_fast(
    1L, x_mk_rep, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob,
    b_mk$emit_band, b_mk$j_lo, b_mk$j_hi, b_mk$first_cap, b_mk$last_cap
  )
  expect_valid_js_trajectory(z_mk[1L, ], pars$J, cap_occasions = 2L)
  emp_mk <- sapply(seq_len(pars$K), function(t) tabulate(z_mk[, t], nbins = pars$n_states)) / B
  expect_equal(emp_mk, bf_mk$marginals, tolerance = 0.045)
})

test_that("sample_det_ms_fast conserves weighted counts and matches exact posterior", {
  pars <- make_test_js_params(K = 4L, J = 3L, O = 4L)
  ch <- rbind(
    c(1, 2, 1, 3),
    c(2, 1, 1, 1),
    c(1, 1, 4, 1)
  )
  mp <- prep_ms_fast(ch, weight = c(15, 1, 0), collapse = FALSE)

  set.seed(404)
  N_obs_mat <- rJSCond_ms_fast(
    1L, mp$x, mp$weight, pars$xi, pars$alpha, pars$phi, pars$Psi,
    pars$probObs_act, mp$first_cap, mp$last_cap
  )

  expect_identical(dim(N_obs_mat), c(pars$n_states, pars$K))
  expect_true(all(N_obs_mat >= 0 & N_obs_mat == floor(N_obs_mat)))
  expect_equal(colSums(N_obs_mat), rep(16, pars$K))
  expect_true(all(diff(N_obs_mat[1L, ]) <= 0))
  expect_true(all(diff(N_obs_mat[pars$n_states, ]) >= 0))

  # Single weighted multinomial FFBS draw (weight = 4000) matches exact marginals
  pars3 <- make_test_js_params(K = 3L, J = 2L, O = 3L)
  x1    <- matrix(c(1, 2, 1), nrow = 1L)
  emit1 <- sapply(1:3, function(t) pars3$probObs_full[, x1[1, t], t])
  bf1   <- bruteforce_hmm_paths(pars3$init, pars3$probTrans, emit1)

  N_big <- sample_det_ms_fast(
    x1, weight = 4000.0, pars3$xi, pars3$alpha, pars3$phi, pars3$Psi,
    pars3$probObs_full, first_cap = 2.0, last_cap = 2.0
  )
  expect_equal(N_big / 4000.0, bf1$marginals, tolerance = 0.035)
})

test_that("unobserved abundance samplers conserve Nu and match exact analytical marginals", {
  for (s_xi in c(1.0, 0.80)) {
    pars <- make_test_js_params(K = 3L, J = 2L, O = 2L, sum_xi = s_xi)
    Nu   <- 5000L
    set.seed(505)

    # Exact conditional marginals given all-uncaptured history
    emit_zero <- sapply(seq_len(pars$K), function(t) pars$probObs_bin[, 1L, t])
    bf_zero   <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_zero)

    nu_ms  <- rJSUndet_ms(1L, Nu, pars$init, pars$probObs_bin, pars$probTrans)
    nu_bin <- rJSUndet_binom(1L, Nu, pars$init, pars$prob, rep(1.0, pars$K), pars$probTrans)
    nu_mkf <- rJSUndet_mark_fast(1L, Nu, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob)
    nu_msf <- rJSUndet_ms_fast(1L, Nu, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act)

    for (mat in list(nu_ms, nu_bin, nu_mkf, nu_msf)) {
      expect_identical(dim(mat), c(pars$n_states, pars$K))
      expect_equal(colSums(mat), rep(Nu, pars$K))
      expect_equal(mat[pars$n_states, 1L], 0)
      expect_true(all(diff(mat[1L, ]) <= 0))
      expect_true(all(diff(mat[pars$n_states, ]) >= 0))
      if (s_xi == 1.0) expect_equal(mat[1L, pars$K], 0)
      expect_equal(mat / Nu, bf_zero$marginals, tolerance = 0.035)
    }
  }

  # Poisson unobserved sampler against brute-force exp(-rate) zero-count history
  pars_p    <- make_test_js_params(K = 3L, J = 2L)
  emit_p0   <- matrix(1.0, nrow = pars_p$n_states, ncol = pars_p$K)
  emit_p0[2:(pars_p$J + 1L), ] <- t(exp(-pars_p$rate))
  bf_p0     <- bruteforce_hmm_paths(pars_p$init, pars_p$probTrans, emit_p0)
  set.seed(506)
  nu_pois   <- rJSUndet_pois(1L, 5000, pars_p$init, pars_p$rate, pars_p$probTrans)
  expect_equal(nu_pois / 5000, bf_p0$marginals, tolerance = 0.035)

  # Nu = 0 edge case returns zero matrices cleanly
  expect_equal(
    sample_undet_mark_fast(0.0, pars_p$xi, pars_p$alpha, pars_p$phi, pars_p$Psi, pars_p$prob),
    matrix(0.0, nrow = pars_p$n_states, ncol = pars_p$K)
  )
  expect_equal(
    sample_undet_ms_fast(0.0, pars_p$xi, pars_p$alpha, pars_p$phi, pars_p$Psi, pars_p$probObs_act),
    matrix(0.0, nrow = pars_p$n_states, ncol = pars_p$K)
  )
})

test_that("dJSCond_* and dJSUndet_* dummy densities return 0 on log scale and 1 otherwise", {
  pars  <- make_test_js_params(K = 3L, J = 2L, O = 3L)
  z1    <- c(1, 2, 4)
  z_mat <- matrix(c(1, 2, 4, 2, 3, 3), nrow = 2L, byrow = TRUE)
  nu_m  <- matrix(0.0, nrow = 4L, ncol = 3L)
  b_mk  <- prep_mark_bands(matrix(c(0, 1, 0, 1, 0, 1), 2L, 3L, byrow = TRUE),
                           matrix(0.1, 2L, 3L), c(-1, 1), 0.5)

  expect_equal(dJSCond_ms(z1, c(1, 2, 1), pars$init, pars$probObs_full, pars$probTrans, 1L), 0.0)
  expect_equal(dJSCond_ms(z1, c(1, 2, 1), pars$init, pars$probObs_full, pars$probTrans, 0L), 1.0)
  expect_equal(dJSCond_binom(z1, c(0, 1, 0), pars$init, pars$prob, pars$size, pars$probTrans, 1L), 0.0)
  expect_equal(dJSCond_pois(z1, c(0, 1, 0), pars$init, pars$rate, pars$probTrans, 1L), 0.0)
  expect_equal(dJSCond_mark_fast(z_mat, matrix(1, 2, 3), pars$xi, pars$alpha, pars$phi, pars$Psi,
                                 pars$prob, b_mk$emit_band, b_mk$j_lo, b_mk$j_hi,
                                 b_mk$first_cap, b_mk$last_cap, 1L), 0.0)
  expect_equal(dJSCond_ms_fast(nu_m, matrix(2, 1, 3), 1.0, pars$xi, pars$alpha, pars$phi, pars$Psi,
                               pars$probObs_act, 1.0, 3.0, 1L), 0.0)

  expect_equal(dJSUndet_ms(nu_m, 5, pars$init, pars$probObs_full, pars$probTrans, 1L), 0.0)
  expect_equal(dJSUndet_binom(nu_m, 5, pars$init, pars$prob, pars$size, pars$probTrans, 1L), 0.0)
  expect_equal(dJSUndet_pois(nu_m, 5, pars$init, pars$rate, pars$probTrans, 1L), 0.0)
  expect_equal(dJSUndet_mark_fast(nu_m, 5, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, 1L), 0.0)
  expect_equal(dJSUndet_ms_fast(nu_m, 5, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act, 1L), 0.0)
  expect_equal(dJSUndet_ms_fast(nu_m, 5, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act, 0L), 1.0)
})
