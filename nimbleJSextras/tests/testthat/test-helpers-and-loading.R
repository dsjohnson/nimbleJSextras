test_that("load_Gamma and load_probObs build valid single-state JS matrices", {
  G <- load_Gamma(xi_tilde = 0.35, phi = 0.80)
  P <- load_probObs(p = 0.60)

  expect_identical(dim(G), c(3L, 3L))
  expect_identical(dim(P), c(3L, 2L))
  expect_equal(rowSums(G), c(1, 1, 1), tolerance = 1e-15)
  expect_equal(rowSums(P), c(1, 1, 1), tolerance = 1e-15)

  expect_equal(G[1, ], c(0.65, 0.35, 0.00), tolerance = 1e-15)
  expect_equal(G[2, ], c(0.00, 0.80, 0.20), tolerance = 1e-15)
  expect_equal(G[3, ], c(0.00, 0.00, 1.00), tolerance = 1e-15)
  expect_equal(P[1, ], c(1, 0))
  expect_equal(P[2, ], c(0.4, 0.6), tolerance = 1e-15)
  expect_equal(P[3, ], c(1, 0))

  # J = 1 multistate loaders must reduce identically to single-state loaders
  expect_equal(G, load_Gamma_ms(0.35, alpha = 1.0, phi = 0.80, Psi = matrix(1.0, 1, 1)))
  expect_equal(P, load_probObs_ms(0.60))
})

test_that("load_Gamma_ms and load_probObs_ms satisfy multistate invariants", {
  alpha <- c(0.5, 0.3, 0.2)
  phi   <- c(0.85, 0.75, 0.65)
  Psi   <- rbind(
    c(0.7, 0.2, 0.1),
    c(0.1, 0.8, 0.1),
    c(0.2, 0.2, 0.6)
  )
  p <- c(0.6, 0.4, 0.25)

  G <- load_Gamma_ms(xi_tilde = 0.4, alpha = alpha, phi = phi, Psi = Psi)
  P <- load_probObs_ms(p = p)

  expect_identical(dim(G), c(5L, 5L))
  expect_identical(dim(P), c(5L, 2L))
  expect_equal(rowSums(G), rep(1.0, 5L), tolerance = 1e-15)
  expect_equal(rowSums(P), rep(1.0, 5L), tolerance = 1e-15)
  expect_equal(G[1, ], c(0.6, 0.4 * alpha, 0.0), tolerance = 1e-15)
  expect_equal(G[2:4, 2:4], diag(phi) %*% Psi, tolerance = 1e-15)
  expect_equal(G[2:4, 5], 1.0 - phi, tolerance = 1e-15)
  expect_equal(G[5, ], c(0, 0, 0, 0, 1))
  expect_equal(P[2:4, 2], p, tolerance = 1e-15)
})

test_that("collapse_ch collapses duplicate rows and preserves total frequency", {
  ch <- rbind(
    c(1, 0, 1, 0),
    c(0, 1, 1, 0),
    c(1, 0, 1, 0),
    c(0, 0, 0, 1),
    c(1, 0, 1, 0)
  )

  res <- collapse_ch(ch)
  expect_identical(ncol(res$unique_ch), 4L)
  expect_identical(nrow(res$unique_ch), 3L)
  expect_equal(sum(res$w), nrow(ch))

  # Verify each collapsed pattern's exact multiplicity
  key_in  <- apply(ch, 1L, paste, collapse = ",")
  key_out <- apply(res$unique_ch, 1L, paste, collapse = ",")
  for (u in seq_along(key_out)) {
    expect_equal(res$w[u], sum(key_in == key_out[u]))
  }
})

test_that("count_active_obs counts only states 2..(J + 1) at each occasion", {
  z <- rbind(
    c(1, 2, 3, 5),  # J = 3 -> active states are 2, 3, 4; 5 is dead
    c(2, 4, 5, 5),
    c(1, 1, 2, 3),
    c(3, 3, 4, 4)
  )
  expect_equal(count_active_obs(z, J = 3), c(2, 3, 3, 2))
})

test_that("prep_ms_fast collapses histories, sums weights, and validates inputs", {
  ch <- rbind(
    c(1, 2, 1, 3),
    c(2, 1, 1, 1),
    c(1, 2, 1, 3),
    c(1, 1, 1, 2)
  )

  p_coll <- prep_ms_fast(ch, collapse = TRUE)
  expect_identical(dim(p_coll$x), c(3L, 4L))
  expect_equal(p_coll$weight, c(2, 1, 1))
  expect_equal(p_coll$first_cap, c(2, 1, 4))
  expect_equal(p_coll$last_cap, c(4, 1, 4))
  expect_equal(p_coll$n_obs, 4)
  expect_equal(p_coll$n_hist, 3L)

  # Custom row weights accumulate properly when collapsed
  p_weighted <- prep_ms_fast(ch, weight = c(3, 2, 5, 4), collapse = TRUE)
  expect_equal(p_weighted$weight, c(8, 2, 4))
  expect_equal(p_weighted$n_obs, 14)

  # collapse = FALSE retains original rows
  p_raw <- prep_ms_fast(ch, collapse = FALSE)
  expect_identical(dim(p_raw$x), c(4L, 4L))
  expect_equal(p_raw$weight, rep(1, 4))

  # Validation errors
  expect_error(prep_ms_fast(rbind(ch, c(1, 1, 1, 1))), "captured at least once")
  expect_error(prep_ms_fast(rbind(c(0, 2, 1, 1))), "values < 1")
  expect_error(prep_ms_fast(rbind(c(NA, 2, 1, 1))), "NAs")
  expect_error(prep_ms_fast(ch, weight = c(1, -1, 1, 1)), "non-negative")
  expect_error(prep_ms_fast(ch, weight = c(1, 2)), "nrow")
})

test_that("prep_mark_bands computes Gaussian bands, outlier fallbacks, and NA expansions", {
  knots      <- seq(-2.0, 2.0, length.out = 9L)  # spacing = 0.5
  sigma_knot <- 0.25
  x_obs <- rbind(
    c(1, 0, 1, 0),
    c(0, 1, 0, 1)
  )
  mark_obs <- rbind(
    c(0.05, NA, 0.45, NA),
    c(NA, -1.9, NA, 10.0)  # 10.0 is far outside grid -> nearest-knot fallback
  )

  b_cut <- prep_mark_bands(x_obs, mark_obs, knots, sigma_knot, z_cut = 2.0)
  expect_true(b_cut$W < length(knots))
  expect_equal(b_cut$first_cap, c(1, 2))
  expect_equal(b_cut$last_cap, c(3, 4))

  # Exact dnorm match inside band for individual 1, occasion 1
  lo1 <- b_cut$j_lo[1, 1]
  hi1 <- b_cut$j_hi[1, 1]
  expect_equal(
    b_cut$emit_band[1, 1, seq_len(hi1 - lo1 + 1)],
    dnorm(0.05, mean = knots[lo1:hi1], sd = sigma_knot),
    tolerance = 1e-15
  )

  # Outlier mark 10.0 falls back to single closest knot (J = 9)
  expect_equal(b_cut$j_lo[2, 4], 9)
  expect_equal(b_cut$j_hi[2, 4], 9)
  expect_equal(b_cut$emit_band[2, 4, 1], dnorm(10.0, mean = knots[9], sd = sigma_knot))

  # Missing mark (NA) on a capture occasion expands W to J with unit weights
  mark_na <- mark_obs
  mark_na[1, 3] <- NA_real_
  b_na <- prep_mark_bands(x_obs, mark_na, knots, sigma_knot, z_cut = 2.0)
  expect_identical(b_na$W, 9L)
  expect_equal(b_na$j_lo[1, 3], 1)
  expect_equal(b_na$j_hi[1, 3], 9)
  expect_equal(b_na$emit_band[1, 3, ], rep(1.0, 9L))

  # Input validation checks
  expect_error(prep_mark_bands(rbind(x_obs, c(0, 0, 0, 0)), rbind(mark_obs, NA), knots, sigma_knot))
  expect_error(prep_mark_bands(x_obs, mark_obs, rev(knots), sigma_knot))
  expect_error(prep_mark_bands(x_obs, mark_obs, knots[1], sigma_knot))
  expect_error(prep_mark_bands(x_obs, mark_obs, knots, -0.1))
})
