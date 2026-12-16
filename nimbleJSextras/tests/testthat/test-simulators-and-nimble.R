test_that("simulate_js and simulate_multistate_js produce valid JS state trajectories", {
  set.seed(601)
  # Unnormalized xi (4, 3, 2, 1) tests internal normalization
  sim1 <- simulate_js(N = 60L, xi = c(4, 3, 2, 1), phi = c(0.8, 0.75, 0.7), p = c(0.6, 0.5, 0.5, 0.7))

  expect_identical(dim(sim1$ch), c(60L, 4L))
  expect_identical(dim(sim1$true_states), c(60L, 4L))
  expect_length(sim1$observed, 60L)
  expect_equal(sim1$observed, as.integer(rowSums(sim1$ch) > 0))
  expect_true(all(sim1$ch[sim1$true_states != 2] == 0))
  for (i in seq_len(60L)) {
    expect_valid_js_trajectory(sim1$true_states[i, ], J = 1L, cap_occasions = which(sim1$ch[i, ] == 1))
  }

  # Multistate simulator (note: alpha is J x K and phi is J x (K - 1) in simulate_multistate_js)
  pars <- make_test_js_params(K = 4L, J = 2L, O = 3L)
  sim_ms <- simulate_multistate_js(
    N     = 40L,
    xi    = pars$xi,
    alpha = t(pars$alpha),
    phi   = t(pars$phi),
    psi   = pars$Psi,
    p     = pars$probObs_act
  )
  expect_identical(dim(sim_ms$ch), c(40L, 4L))
  expect_identical(dim(sim_ms$true_states), c(40L, 4L))
  expect_true(all(sim_ms$ch %in% 0:pars$O))
  for (i in seq_len(40L)) {
    expect_valid_js_trajectory(sim_ms$true_states[i, ], J = 2L)
  }
})

test_that("all 17 registered BUGS distributions build, calculate, and simulate in nimbleModel", {
  pars   <- make_test_js_params(K = 3L, J = 2L, O = 3L)
  x_mk   <- rbind(c(1, 0, 1), c(0, 1, 0))
  m_mk   <- rbind(c(-0.4, NA, 0.3), c(NA, 0.1, NA))
  b_mk   <- prep_mark_bands(x_mk, m_mk, knots = c(-0.8, 0.8), sigma_knot = 0.5)
  ms_prp <- prep_ms_fast(rbind(c(1, 2, 3), c(2, 1, 1), c(1, 2, 3)), collapse = TRUE)

  all_dists_code <- nimble::nimbleCode({
    ps_ms  <- pstar_ms(init[1:4], probObs_full[1:4, 1:O, 1:K], probTrans[1:4, 1:4, 1:(K - 1)], K)
    ps_b   <- pstar_binom(init[1:4], prob[1:K, 1:J], size[1:K], probTrans[1:4, 1:4, 1:(K - 1)], K)
    ps_p   <- pstar_pois(init[1:4], rate[1:K, 1:J], probTrans[1:4, 1:4, 1:(K - 1)], K)
    ps_mf  <- pstar_mark_fast(xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], prob[1:K, 1:J])
    ps_msf <- pstar_ms_fast(xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K])

    x_hb[1:K]  ~ dhmm_binom(init[1:4], prob[1:K, 1:J], size[1:K], probTrans[1:4, 1:4, 1:(K - 1)], K)
    x_hp[1:K]  ~ dhmm_pois(init[1:4], rate[1:K, 1:J], probTrans[1:4, 1:4, 1:(K - 1)], K)
    x_jms[1:K] ~ dJS_ms(init[1:4], probObs_full[1:4, 1:O, 1:K], probTrans[1:4, 1:4, 1:(K - 1)], ps_ms, 1.0, K)
    x_jb[1:K]  ~ dJS_binom(init[1:4], prob[1:K, 1:J], size[1:K], probTrans[1:4, 1:4, 1:(K - 1)], ps_b, 1.0, K)
    x_jp[1:K]  ~ dJS_pois(init[1:4], rate[1:K, 1:J], probTrans[1:4, 1:4, 1:(K - 1)], ps_p, 1.0, K)

    x_jmf[1:n_obs, 1:K] ~ dJS_mark_fast(
      xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      prob[1:K, 1:J], ps_mf, emit_band[1:n_obs, 1:K, 1:W],
      j_lo[1:n_obs, 1:K], j_hi[1:n_obs, 1:K], fc_mk[1:n_obs], lc_mk[1:n_obs]
    )
    x_jmsf[1:n_hist, 1:K] ~ dJS_ms_fast(
      xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      probObs_act[1:J, 1:O, 1:K], ps_msf, w_ms[1:n_hist], fc_ms[1:n_hist], lc_ms[1:n_hist]
    )

    z_cms[1:K] ~ dJSCond_ms(x_jms[1:K], init[1:4], probObs_full[1:4, 1:O, 1:K], probTrans[1:4, 1:4, 1:(K - 1)])
    z_cb[1:K]  ~ dJSCond_binom(x_jb[1:K], init[1:4], prob[1:K, 1:J], size[1:K], probTrans[1:4, 1:4, 1:(K - 1)])
    z_cp[1:K]  ~ dJSCond_pois(x_jp[1:K], init[1:4], rate[1:K, 1:J], probTrans[1:4, 1:4, 1:(K - 1)])
    z_cmf[1:n_obs, 1:K] ~ dJSCond_mark_fast(
      x_jmf[1:n_obs, 1:K], xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      prob[1:K, 1:J], emit_band[1:n_obs, 1:K, 1:W],
      j_lo[1:n_obs, 1:K], j_hi[1:n_obs, 1:K], fc_mk[1:n_obs], lc_mk[1:n_obs]
    )
    N_obs_msf[1:4, 1:K] ~ dJSCond_ms_fast(
      x_jmsf[1:n_hist, 1:K], w_ms[1:n_hist], xi[1:K], alpha[1:K, 1:J],
      phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K],
      fc_ms[1:n_hist], lc_ms[1:n_hist]
    )

    Nu_ums[1:4, 1:K]  ~ dJSUndet_ms(Nu, init[1:4], probObs_full[1:4, 1:O, 1:K], probTrans[1:4, 1:4, 1:(K - 1)])
    Nu_ub[1:4, 1:K]   ~ dJSUndet_binom(Nu, init[1:4], prob[1:K, 1:J], size[1:K], probTrans[1:4, 1:4, 1:(K - 1)])
    Nu_up[1:4, 1:K]   ~ dJSUndet_pois(Nu, init[1:4], rate[1:K, 1:J], probTrans[1:4, 1:4, 1:(K - 1)])
    Nu_umf[1:4, 1:K]  ~ dJSUndet_mark_fast(Nu, xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], prob[1:K, 1:J])
    Nu_umsf[1:4, 1:K] ~ dJSUndet_ms_fast(Nu, xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K])
  })

  consts <- list(
    K = pars$K, J = pars$J, O = pars$O,
    n_obs = nrow(x_mk), W = b_mk$W, n_hist = ms_prp$n_hist, Nu = 10,
    init = pars$init, probTrans = pars$probTrans,
    probObs_full = pars$probObs_full, probObs_act = pars$probObs_act,
    xi = pars$xi, alpha = pars$alpha, phi = pars$phi, Psi = pars$Psi,
    prob = pars$prob, size = pars$size, rate = pars$rate,
    emit_band = b_mk$emit_band, j_lo = b_mk$j_lo, j_hi = b_mk$j_hi,
    fc_mk = b_mk$first_cap, lc_mk = b_mk$last_cap,
    w_ms = ms_prp$weight, fc_ms = ms_prp$first_cap, lc_ms = ms_prp$last_cap
  )
  dat <- list(
    x_hb = c(0, 2, 1), x_hp = c(0, 1, 2), x_jms = c(1, 2, 3),
    x_jb = c(0, 2, 1), x_jp = c(0, 1, 2),
    x_jmf = x_mk, x_jmsf = ms_prp$x
  )

  model <- suppressMessages(nimble::nimbleModel(all_dists_code, constants = consts, data = dat, check = FALSE))
  pred_vars <- c("z_cms", "z_cb", "z_cp", "z_cmf", "N_obs_msf",
                 "Nu_ums", "Nu_ub", "Nu_up", "Nu_umf", "Nu_umsf")
  model$simulate(pred_vars)
  lp <- model$calculate()

  expect_true(is.finite(lp))
  expect_equal(colSums(model$N_obs_msf), rep(ms_prp$n_obs, pars$K))
  expect_equal(colSums(model$Nu_umsf), rep(10, pars$K))
})

test_that("fast distributions and FFBS samplers compile cleanly to C++ and match R mode", {
  skip_on_cran()

  pars   <- make_test_js_params(K = 4L, J = 2L, O = 3L)
  ms_prp <- prep_ms_fast(rbind(c(1, 2, 1, 3), c(2, 1, 1, 1), c(1, 2, 1, 3)), collapse = TRUE)
  x_mk   <- rbind(c(1, 0, 1, 0), c(0, 1, 0, 1))
  m_mk   <- rbind(c(-0.3, NA, 0.4, NA), c(NA, 0.1, NA, -0.5))
  b_mk   <- prep_mark_bands(x_mk, m_mk, knots = c(-0.8, 0.8), sigma_knot = 0.5)

  comp_code <- nimble::nimbleCode({
    ps_ms <- pstar_ms_fast(xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K])
    x_ms[1:n_hist, 1:K] ~ dJS_ms_fast(
      xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      probObs_act[1:J, 1:O, 1:K], ps_ms, w_ms[1:n_hist], fc_ms[1:n_hist], lc_ms[1:n_hist]
    )
    N_obs_mat[1:4, 1:K] ~ dJSCond_ms_fast(
      x_ms[1:n_hist, 1:K], w_ms[1:n_hist], xi[1:K], alpha[1:K, 1:J],
      phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K],
      fc_ms[1:n_hist], lc_ms[1:n_hist]
    )
    Nu_ms[1:4, 1:K] ~ dJSUndet_ms_fast(Nu, xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], probObs_act[1:J, 1:O, 1:K])

    ps_mk <- pstar_mark_fast(xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], prob[1:K, 1:J])
    x_m[1:n_obs, 1:K] ~ dJS_mark_fast(
      xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      prob[1:K, 1:J], ps_mk, emit_band[1:n_obs, 1:K, 1:W],
      j_lo[1:n_obs, 1:K], j_hi[1:n_obs, 1:K], fc_mk[1:n_obs], lc_mk[1:n_obs]
    )
    z_mk[1:n_obs, 1:K] ~ dJSCond_mark_fast(
      x_m[1:n_obs, 1:K], xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)],
      prob[1:K, 1:J], emit_band[1:n_obs, 1:K, 1:W],
      j_lo[1:n_obs, 1:K], j_hi[1:n_obs, 1:K], fc_mk[1:n_obs], lc_mk[1:n_obs]
    )
    n_act_mk[1:K] <- count_active_obs(z_mk[1:n_obs, 1:K], J)
    Nu_mk[1:4, 1:K] ~ dJSUndet_mark_fast(Nu, xi[1:K], alpha[1:K, 1:J], phi[1:(K - 1), 1:J], Psi[1:J, 1:J, 1:(K - 1)], prob[1:K, 1:J])
  })

  nim_dir <- file.path(tempdir(), sprintf("nim_test_js_%d", Sys.getpid()))
  dir.create(nim_dir, recursive = TRUE, showWarnings = FALSE)
  model <- NULL
  on.exit({
    if (!is.null(model)) try(nimble::clearCompiled(model), silent = TRUE)
    unlink(nim_dir, recursive = TRUE, force = TRUE)
  }, add = TRUE)

  model <- suppressMessages(nimble::nimbleModel(
    comp_code,
    constants = list(
      K = pars$K, J = pars$J, O = pars$O, Nu = 8,
      n_hist = ms_prp$n_hist, w_ms = ms_prp$weight,
      fc_ms = ms_prp$first_cap, lc_ms = ms_prp$last_cap,
      n_obs = nrow(x_mk), W = b_mk$W,
      emit_band = b_mk$emit_band, j_lo = b_mk$j_lo, j_hi = b_mk$j_hi,
      fc_mk = b_mk$first_cap, lc_mk = b_mk$last_cap,
      xi = pars$xi, alpha = pars$alpha, phi = pars$phi, Psi = pars$Psi,
      prob = pars$prob, probObs_act = pars$probObs_act
    ),
    data = list(x_ms = ms_prp$x, x_m = x_mk),
    inits = list(
      N_obs_mat = matrix(0, 4L, pars$K), Nu_ms = matrix(0, 4L, pars$K),
      z_mk = matrix(2, nrow(x_mk), pars$K), Nu_mk = matrix(0, 4L, pars$K)
    ),
    check = FALSE
  ))

  cModel <- suppressMessages(nimble::compileNimble(model, dirName = nim_dir))

  expect_equal(cModel$calculate(), model$calculate(), tolerance = 1e-12)
  cModel$simulate(c("N_obs_mat", "Nu_ms", "z_mk", "Nu_mk"))
  cModel$calculate("n_act_mk")

  expect_equal(colSums(cModel$N_obs_mat), rep(3, pars$K))
  expect_equal(colSums(cModel$Nu_ms), rep(8, pars$K))
  expect_equal(colSums(cModel$Nu_mk), rep(8, pars$K))
  expect_true(all(cModel$n_act_mk >= 0 & cModel$n_act_mk <= 2))
})
