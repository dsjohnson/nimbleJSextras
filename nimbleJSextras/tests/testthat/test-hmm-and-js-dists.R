test_that("dhmm_binom and dhmm_pois match brute-force path sums and normalize", {
  pars <- make_test_js_params(K = 3L, J = 2L, O = 3L)

  # 1. Binomial HMM exactness against brute-force enumeration
  x_b <- c(1, 3, 0)
  emit_b <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) {
    emit_b[1L, t]              <- dbinom(x_b[t], pars$size[t], 0.0)
    emit_b[pars$n_states, t]   <- dbinom(x_b[t], pars$size[t], 0.0)
    emit_b[2:(pars$J + 1L), t] <- dbinom(x_b[t], pars$size[t], pars$prob[t, ])
  }
  bf_b <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_b)

  expect_equal(
    dhmm_binom(x_b, pars$init, pars$prob, pars$size, pars$probTrans, pars$K, log = 0L),
    bf_b$lik,
    tolerance = 1e-13
  )
  expect_equal(
    dhmm_binom(x_b, pars$init, pars$prob, pars$size, pars$probTrans, pars$K, log = 1L),
    log(bf_b$lik),
    tolerance = 1e-13
  )

  # Sum over all (3+1)*(4+1)*(3+1) = 80 possible count sequences equals 1
  grid_b <- as.matrix(expand.grid(0:pars$size[1], 0:pars$size[2], 0:pars$size[3]))
  tot_b  <- sum(apply(grid_b, 1L, function(row) {
    dhmm_binom(row, pars$init, pars$prob, pars$size, pars$probTrans, pars$K, log = 0L)
  }))
  expect_equal(tot_b, 1.0, tolerance = 1e-12)

  # Impossible count (x > size) returns 0 / -Inf
  expect_equal(dhmm_binom(c(5, 0, 0), pars$init, pars$prob, pars$size, pars$probTrans, pars$K, 0L), 0.0)
  expect_equal(dhmm_binom(c(5, 0, 0), pars$init, pars$prob, pars$size, pars$probTrans, pars$K, 1L), -Inf)

  # 2. Poisson HMM exactness against brute-force enumeration
  x_p <- c(0, 2, 1)
  emit_p <- matrix(0.0, nrow = pars$n_states, ncol = pars$K)
  for (t in seq_len(pars$K)) {
    emit_p[1L, t]              <- dpois(x_p[t], 0.0)
    emit_p[pars$n_states, t]   <- dpois(x_p[t], 0.0)
    emit_p[2:(pars$J + 1L), t] <- dpois(x_p[t], pars$rate[t, ])
  }
  bf_p <- bruteforce_hmm_paths(pars$init, pars$probTrans, emit_p)

  expect_equal(
    dhmm_pois(x_p, pars$init, pars$rate, pars$probTrans, pars$K, log = 1L),
    log(bf_p$lik),
    tolerance = 1e-13
  )

  # Simulators return valid non-negative count vectors of length K
  set.seed(101)
  sim_b <- rhmm_binom(1L, pars$init, pars$prob, pars$size, pars$probTrans, pars$K)
  sim_p <- rhmm_pois(1L, pars$init, pars$rate, pars$probTrans, pars$K)
  expect_length(sim_b, pars$K)
  expect_length(sim_p, pars$K)
  expect_true(all(sim_b >= 0 & sim_b <= pars$size))
  expect_true(all(sim_p >= 0))
})

test_that("all pstar_* functions agree and handle sum(xi) < 1", {
  for (s_xi in c(1.0, 0.78)) {
    pars <- make_test_js_params(K = 4L, J = 3L, O = 2L, sum_xi = s_xi)
    sz1  <- rep(1.0, pars$K)

    ps_ms   <- pstar_ms(pars$init, pars$probObs_bin, pars$probTrans, pars$K)
    ps_bin  <- pstar_binom(pars$init, pars$prob, sz1, pars$probTrans, pars$K)
    ps_mkf  <- pstar_mark_fast(pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob)
    ps_msf1 <- pstar_ms_fast(pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act)
    ps_msf2 <- pstar_ms_fast(pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_bin)

    expect_equal(ps_bin, ps_ms, tolerance = 1e-13)
    expect_equal(ps_mkf, ps_ms, tolerance = 1e-13)
    expect_equal(ps_msf1, ps_ms, tolerance = 1e-13)
    expect_equal(ps_msf2, ps_ms, tolerance = 1e-13)
  }

  # Poisson pstar matches 1 - dhmm_pois(0)
  pars_p <- make_test_js_params(K = 3L, J = 2L)
  expect_equal(
    pstar_pois(pars_p$init, pars_p$rate, pars_p$probTrans, pars_p$K),
    1.0 - dhmm_pois(rep(0, 3L), pars_p$init, pars_p$rate, pars_p$probTrans, 3L, 0L),
    tolerance = 1e-14
  )
})

test_that("dJS_ms, dJS_binom, dJS_pois normalize over observed space and rJS_* zero-truncate", {
  pars <- make_test_js_params(K = 3L, J = 2L, O = 3L)

  # dJS_ms conditional PMF sums to 1 across all O^K - 1 captured histories
  ps_ms   <- pstar_ms(pars$init, pars$probObs_full, pars$probTrans, pars$K)
  grid_ms <- as.matrix(expand.grid(1:pars$O, 1:pars$O, 1:pars$O))
  grid_ms <- grid_ms[rowSums(grid_ms > 1L) > 0L, , drop = FALSE]
  sum_ms  <- sum(apply(grid_ms, 1L, function(x) {
    dJS_ms(x, pars$init, pars$probObs_full, pars$probTrans, ps_ms, weight = 1.0, len = pars$K, log = 0L)
  }))
  expect_equal(sum_ms, 1.0, tolerance = 1e-12)

  # Multiplicity weight scales log-density linearly
  x1  <- c(1, 2, 3)
  ll1 <- dJS_ms(x1, pars$init, pars$probObs_full, pars$probTrans, ps_ms, weight = 1.0, len = pars$K, log = 1L)
  ll4 <- dJS_ms(x1, pars$init, pars$probObs_full, pars$probTrans, ps_ms, weight = 4.0, len = pars$K, log = 1L)
  expect_equal(ll4, 4.0 * ll1, tolerance = 1e-13)

  # dJS_binom conditional PMF sums to 1 across all non-zero count histories
  sz_small <- c(2, 1, 2)
  ps_bin   <- pstar_binom(pars$init, pars$prob, sz_small, pars$probTrans, pars$K)
  grid_bin <- as.matrix(expand.grid(0:2, 0:1, 0:2))
  grid_bin <- grid_bin[rowSums(grid_bin) > 0L, , drop = FALSE]
  sum_bin  <- sum(apply(grid_bin, 1L, function(x) {
    dJS_binom(x, pars$init, pars$prob, sz_small, pars$probTrans, ps_bin, 1.0, pars$K, 0L)
  }))
  expect_equal(sum_bin, 1.0, tolerance = 1e-12)

  # rJS_ms, rJS_binom, rJS_pois strictly exclude uncaptured histories
  ps_pois <- pstar_pois(pars$init, pars$rate, pars$probTrans, pars$K)
  set.seed(202)
  for (r in seq_len(15L)) {
    expect_false(all(rJS_ms(1L, pars$init, pars$probObs_full, pars$probTrans, ps_ms, 1.0, pars$K) == 1))
    expect_gt(sum(rJS_binom(1L, pars$init, pars$prob, sz_small, pars$probTrans, ps_bin, 1.0, pars$K)), 0)
    expect_gt(sum(rJS_pois(1L, pars$init, pars$rate, pars$probTrans, ps_pois, 1.0, pars$K)), 0)
  }
})

test_that("dJS_mark_fast matches brute-force Gaussian mark likelihood and NA fallback", {
  pars       <- make_test_js_params(K = 3L, J = 2L, O = 2L)
  knots      <- c(-0.8, 0.8)
  sigma_knot <- 0.5

  x_obs <- rbind(
    c(1, 0, 1),
    c(0, 1, 0)
  )
  mark_obs <- rbind(
    c(-0.6, NA, 0.5),
    c(NA, 0.2, NA)
  )

  bands <- prep_mark_bands(x_obs, mark_obs, knots, sigma_knot, z_cut = Inf)
  ps_mk <- pstar_mark_fast(pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob)

  # Brute-force log-likelihood per observed individual
  ll_bf <- -nrow(x_obs) * log(ps_mk)
  for (i in seq_len(nrow(x_obs))) {
    emit_i <- matrix(1.0, nrow = pars$n_states, ncol = pars$K)
    for (t in seq_len(pars$K)) {
      if (x_obs[i, t] == 1) {
        emit_i[1L, t]              <- 0.0
        emit_i[pars$n_states, t]   <- 0.0
        emit_i[2:(pars$J + 1L), t] <- pars$prob[t, ] * dnorm(mark_obs[i, t], knots, sigma_knot)
      } else {
        emit_i[2:(pars$J + 1L), t] <- 1.0 - pars$prob[t, ]
      }
    }
    ll_bf <- ll_bf + log(bruteforce_hmm_paths(pars$init, pars$probTrans, emit_i)$lik)
  }

  ll_fast <- dJS_mark_fast(
    x_obs, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, ps_mk,
    bands$emit_band, bands$j_lo, bands$j_hi, bands$first_cap, bands$last_cap,
    log = 1L
  )
  expect_equal(ll_fast, ll_bf, tolerance = 1e-13)
  expect_equal(
    dJS_mark_fast(
      x_obs, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, ps_mk,
      bands$emit_band, bands$j_lo, bands$j_hi, bands$first_cap, bands$last_cap,
      log = 0L
    ),
    exp(ll_bf),
    tolerance = 1e-13
  )

  # All-NA marks marginalize directly to binary dJS_binom(size = 1)
  bands_na <- prep_mark_bands(x_obs, matrix(NA_real_, 2L, 3L), knots, sigma_knot)
  ll_na <- dJS_mark_fast(
    x_obs, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, ps_mk,
    bands_na$emit_band, bands_na$j_lo, bands_na$j_hi, bands_na$first_cap, bands_na$last_cap,
    log = 1L
  )
  ll_bin_sum <- sum(apply(x_obs, 1L, function(row) {
    dJS_binom(row, pars$init, pars$prob, rep(1.0, 3L), pars$probTrans, ps_mk, 1.0, 3L, 1L)
  }))
  expect_equal(ll_na, ll_bin_sum, tolerance = 1e-13)

  # pstar <= 0 guard and rJS_mark_fast placeholder shape
  expect_equal(
    dJS_mark_fast(x_obs, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, 0.0,
                  bands$emit_band, bands$j_lo, bands$j_hi, bands$first_cap, bands$last_cap, 1L),
    -Inf
  )
  expect_identical(
    dim(rJS_mark_fast(1L, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$prob, ps_mk,
                      bands$emit_band, bands$j_lo, bands$j_hi, bands$first_cap, bands$last_cap)),
    dim(x_obs)
  )
})

test_that("dJS_ms_fast matches weighted dJS_ms for J and J+2 probObs and sum(xi) <= 1", {
  for (s_xi in c(1.0, 0.84)) {
    pars <- make_test_js_params(K = 5L, J = 3L, O = 4L, sum_xi = s_xi)
    ch <- rbind(
      c(1, 2, 1, 3, 1),
      c(2, 1, 1, 1, 1),
      c(1, 2, 1, 3, 1),
      c(1, 1, 4, 2, 3),
      c(1, 1, 1, 1, 2),
      c(2, 1, 1, 1, 1)
    )
    ms_coll <- prep_ms_fast(ch, collapse = TRUE)
    ms_raw  <- prep_ms_fast(ch, collapse = FALSE)

    ps_ms   <- pstar_ms(pars$init, pars$probObs_full, pars$probTrans, pars$K)
    ps_fast <- pstar_ms_fast(pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act)

    ll_hmm <- sum(vapply(seq_len(ms_coll$n_hist), function(i) {
      dJS_ms(ms_coll$x[i, ], pars$init, pars$probObs_full, pars$probTrans,
             ps_ms, ms_coll$weight[i], pars$K, log = 1L)
    }, numeric(1)))

    ll_fast_act <- dJS_ms_fast(
      ms_coll$x, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act,
      ps_fast, ms_coll$weight, ms_coll$first_cap, ms_coll$last_cap, log = 1L
    )
    ll_fast_full <- dJS_ms_fast(
      ms_coll$x, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_full,
      ps_fast, ms_coll$weight, ms_coll$first_cap, ms_coll$last_cap, log = 1L
    )
    ll_fast_raw <- dJS_ms_fast(
      ms_raw$x, pars$xi, pars$alpha, pars$phi, pars$Psi, pars$probObs_act,
      ps_fast, ms_raw$weight, ms_raw$first_cap, ms_raw$last_cap, log = 1L
    )

    expect_equal(ll_fast_act, ll_hmm, tolerance = 1e-12)
    expect_equal(ll_fast_full, ll_hmm, tolerance = 1e-12)
    expect_equal(ll_fast_raw, ll_hmm, tolerance = 1e-12)
  }

  # Zero-emission observation (at first capture or interior capture) and pstar <= 0
  pars0 <- make_test_js_params(K = 3L, J = 2L, O = 3L)
  pars0$probObs_act[1L, , 2L] <- c(0.5, 0.5, 0.0)
  pars0$probObs_act[2L, , 2L] <- c(0.6, 0.4, 0.0)

  mp0     <- prep_ms_fast(matrix(c(1, 3, 1), nrow = 1L))
  mp0_int <- prep_ms_fast(matrix(c(2, 3, 2), nrow = 1L))
  ps0     <- pstar_ms_fast(pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act)

  expect_equal(
    dJS_ms_fast(mp0$x, pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act,
                ps0, mp0$weight, mp0$first_cap, mp0$last_cap, log = 1L),
    -Inf
  )
  expect_equal(
    dJS_ms_fast(mp0$x, pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act,
                ps0, mp0$weight, mp0$first_cap, mp0$last_cap, log = 0L),
    0.0
  )
  expect_equal(
    dJS_ms_fast(mp0_int$x, pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act,
                ps0, mp0_int$weight, mp0_int$first_cap, mp0_int$last_cap, log = 1L),
    -Inf
  )
  expect_equal(
    dJS_ms_fast(mp0$x, pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act,
                0.0, mp0$weight, mp0$first_cap, mp0$last_cap, log = 1L),
    -Inf
  )

  # rJS_ms_fast placeholder matrix shape
  expect_identical(
    dim(rJS_ms_fast(1L, pars0$xi, pars0$alpha, pars0$phi, pars0$Psi, pars0$probObs_act,
                    ps0, mp0$weight, mp0$first_cap, mp0$last_cap)),
    dim(mp0$x)
  )
})
