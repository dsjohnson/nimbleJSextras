# =============================================================================
# Simulation Benchmark: PX-DA vs. Standard Collapsed JS (dJS_ms)
# For ISEC 2027 Presentation (Standard non-"fast" nimbleJSextras workflow)
# =============================================================================

library(nimble)
library(nimbleEcology)
library(nimbleJSextras)
library(coda)
library(ggplot2)
library(here)

nimbleOptions(verbose = FALSE, MCMCprogressBar = FALSE)

# -----------------------------------------------------------------------------
# 0. Experiment Configuration (tune N_ITER / N_REPS to fit your time budget)
# -----------------------------------------------------------------------------
OUT_DIR   <- here("simulations", "isec", "sim_benchmark_out")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

K         <- 8L
PHI_TRUE  <- 0.75
XI_TRUE   <- c(0.30, 0.14, 0.12, 0.10, 0.10, 0.08, 0.08, 0.08) # sums to 1

SCENARIOS <- expand.grid(
  N_true = c(250L, 1000L),
  p_true = c(0.25, 0.55),
  KEEP.OUT.ATTRS = FALSE
)

N_REPS    <- 1L       # Set to 2L if you have ~60-75 min and want replicate averages
N_CHAINS  <- 3L
N_ITER    <- 15000L   # Total iterations per chain (saved from iter 1 for R-hat curves)
N_BURNIN  <- 5000L    # Post-burn-in window: 5,001..15,000 (10,000 draws/chain)
RHAT_GRID <- seq(1000L, N_ITER, by = 1000L)

# Beamer palette from presentation
NOAA_COLS <- c(
  "PX-DA (M = 2N)"     = "#00467F", # oceans1
  "PX-DA (M = 4N)"     = "#008998", # pms322
  "Collapsed (dJS_ms)" = "#D02C2F"  # coral2
)

# -----------------------------------------------------------------------------
# 1. Data Simulation & Unique-History Helper
# -----------------------------------------------------------------------------
sim_standard_js <- function(N, K, xi, phi, p, seed) {
  set.seed(seed)
  xi <- xi / sum(xi)
  entry_occ <- sample.int(K, size = N, replace = TRUE, prob = xi)
  
  z <- matrix(1L, nrow = N, ncol = K) # 1 = pre-entry, 2 = alive, 3 = dead
  x <- matrix(0L, nrow = N, ncol = K) # 0 = not seen, 1 = seen
  
  for (i in seq_len(N)) {
    b <- entry_occ[i]
    z[i, b] <- 2L
    if (b < K) {
      for (t in b:(K - 1L)) {
        if (z[i, t] == 2L) {
          z[i, t + 1L] <- if (runif(1L) < phi) 2L else 3L
        } else {
          z[i, t + 1L] <- 3L
        }
      }
    }
    alive_idx <- which(z[i, ] == 2L)
    if (length(alive_idx) > 0L) {
      x[i, alive_idx] <- rbinom(length(alive_idx), size = 1L, prob = p)
    }
  }
  
  ever_cap <- which(rowSums(x) > 0L)
  x_obs_01 <- x[ever_cap, , drop = FALSE]
  
  list(
    x_obs_01 = x_obs_01,             # 0/1 matrix for PX-DA
    x_obs_12 = x_obs_01 + 1.0,       # 1/2 matrix for dJS_ms (1 = unseen, 2 = seen)
    n_obs    = nrow(x_obs_01),
    N_true   = N,
    N_t_true = colSums(z == 2L),
    K        = K
  )
}

collapse_unique_ch <- function(x_12) {
  keys <- apply(x_12, 1L, paste, collapse = ",")
  tab  <- table(keys)
  idx  <- match(names(tab), keys)
  x_u  <- x_12[idx, , drop = FALSE]
  storage.mode(x_u) <- "double"
  list(
    x_u    = x_u,
    w_u    = as.numeric(tab),
    n_hist = nrow(x_u),
    n_obs  = nrow(x_12)
  )
}

# -----------------------------------------------------------------------------
# 2. NIMBLE Model Definitions (Exact Same Standard JS Model)
# -----------------------------------------------------------------------------

# --- Model A: Standard PX-DA ---
pxda_code <- nimbleCode({
  # Beta(1e-4, 1) induces Link's 1/N prior on N (matching Gamma(1e-4, 1e-4) on lambda)
  gamma   ~ dbeta(1e-4, 1.0)
  phi     ~ dbeta(1.0, 1.0)
  p       ~ dbeta(1.0, 1.0)
  xi[1:K] ~ ddirch(alpha_xi[1:K])
  
  for (t in 1:(K - 1)) {
    xi_tilde[t] <- xi[t] / sum(xi[t:K])
  }
  xi_tilde[K] <- 1.0
  
  init[1] <- 1.0 - xi_tilde[1]
  init[2] <- xi_tilde[1]
  init[3] <- 0.0
  
  for (t in 1:(K - 1)) {
    probTrans[1, 1, t] <- 1.0 - xi_tilde[t + 1]
    probTrans[1, 2, t] <- xi_tilde[t + 1]
    probTrans[1, 3, t] <- 0.0
    
    probTrans[2, 1, t] <- 0.0
    probTrans[2, 2, t] <- phi
    probTrans[2, 3, t] <- 1.0 - phi
    
    probTrans[3, 1, t] <- 0.0
    probTrans[3, 2, t] <- 0.0
    probTrans[3, 3, t] <- 1.0
  }
  
  for (i in 1:M) {
    q[i] ~ dbern(gamma)
    z[i, 1] ~ dcat(init[1:3])
    active[i, 1] <- equals(z[i, 1], 2) * q[i]
    x[i, 1] ~ dbern(active[i, 1] * p)
    
    for (t in 2:K) {
      z[i, t] ~ dcat(probTrans[z[i, t - 1], 1:3, t - 1])
      active[i, t] <- equals(z[i, t], 2) * q[i]
      x[i, t] ~ dbern(active[i, t] * p)
    }
  }
  
  N_super <- sum(q[1:M])
  for (t in 1:K) {
    N_t[t] <- sum(active[1:M, t])
  }
})

# --- Model B: Stage I Collapsed JS via dJS_ms (Unique Capture Histories) ---
djsms_code <- nimbleCode({
  lambda  ~ dgamma(1e-4, 1e-4)
  phi     ~ dbeta(1.0, 1.0)
  p       ~ dbeta(1.0, 1.0)
  xi[1:K] ~ ddirch(alpha_xi[1:K])
  
  for (t in 1:(K - 1)) {
    xi_tilde[t] <- xi[t] / sum(xi[t:K])
  }
  xi_tilde[K] <- 1.0
  
  init[1] <- 1.0 - xi_tilde[1]
  init[2] <- xi_tilde[1]
  init[3] <- 0.0
  
  for (t in 1:(K - 1)) {
    probTrans[1, 1, t] <- 1.0 - xi_tilde[t + 1]
    probTrans[1, 2, t] <- xi_tilde[t + 1]
    probTrans[1, 3, t] <- 0.0
    
    probTrans[2, 1, t] <- 0.0
    probTrans[2, 2, t] <- phi
    probTrans[2, 3, t] <- 1.0 - phi
    
    probTrans[3, 1, t] <- 0.0
    probTrans[3, 2, t] <- 0.0
    probTrans[3, 3, t] <- 1.0
  }
  
  for (t in 1:K) {
    probObs[1, 1, t] <- 1.0
    probObs[1, 2, t] <- 0.0
    probObs[2, 1, t] <- 1.0 - p
    probObs[2, 2, t] <- p
    probObs[3, 1, t] <- 1.0
    probObs[3, 2, t] <- 0.0
  }
  
  pstar <- pstar_ms(
    init[1:3],
    probObs[1:3, 1:2, 1:K],
    probTrans[1:3, 1:3, 1:(K - 1)],
    K
  )
  
  for (j in 1:n_hist) {
    x_u[j, 1:K] ~ dJS_ms(
      init      = init[1:3],
      probObs   = probObs[1:3, 1:2, 1:K],
      probTrans = probTrans[1:3, 1:3, 1:(K - 1)],
      pstar     = pstar,
      weight    = w_u[j],
      len       = K
    )
  }
  
  n_obs ~ dpois(lambda * pstar)
})

# --- Stage II Compiled FFBS Function (Standard rJSCond_ms + rJSUndet_ms) ---
run_stage2_ms <- nimbleFunction(
  run = function(x_obs      = double(2),
                 lambda_vec = double(1),
                 pstar_vec  = double(1),
                 phi_vec    = double(1),
                 p_vec      = double(1),
                 xi_mat     = double(2)) {
    returnType(double(2))
    n_obs   <- dim(x_obs)[1]
    K       <- dim(x_obs)[2]
    n_draws <- length(lambda_vec)
    
    out       <- nimMatrix(0.0, nrow = n_draws, ncol = K + 1)
    xi_tilde  <- nimNumeric(length = K, value = 0.0)
    init      <- nimNumeric(length = 3, value = 0.0)
    probTrans <- nimArray(0.0, dim = c(3, 3, K - 1))
    probObs   <- nimArray(0.0, dim = c(3, 2, K))
    n_det     <- nimNumeric(length = K, value = 0.0)
    
    for (m in 1:n_draws) {
      phi_m <- phi_vec[m]
      p_m   <- p_vec[m]
      
      for (t in 1:(K - 1)) {
        denom <- 0.0
        for (u in t:K) {
          denom <- denom + xi_mat[m, u]
        }
        xi_tilde[t] <- xi_mat[m, t] / denom
      }
      xi_tilde[K] <- 1.0
      
      init[1] <- 1.0 - xi_tilde[1]
      init[2] <- xi_tilde[1]
      init[3] <- 0.0
      
      for (t in 1:(K - 1)) {
        probTrans[1, 1, t] <- 1.0 - xi_tilde[t + 1]
        probTrans[1, 2, t] <- xi_tilde[t + 1]
        probTrans[1, 3, t] <- 0.0
        probTrans[2, 1, t] <- 0.0
        probTrans[2, 2, t] <- phi_m
        probTrans[2, 3, t] <- 1.0 - phi_m
        probTrans[3, 1, t] <- 0.0
        probTrans[3, 2, t] <- 0.0
        probTrans[3, 3, t] <- 1.0
      }
      
      for (t in 1:K) {
        probObs[1, 1, t] <- 1.0
        probObs[1, 2, t] <- 0.0
        probObs[2, 1, t] <- 1.0 - p_m
        probObs[2, 2, t] <- p_m
        probObs[3, 1, t] <- 1.0
        probObs[3, 2, t] <- 0.0
        n_det[t] <- 0.0
      }
      
      # Algorithm 1: FFBS for each observed individual
      for (i in 1:n_obs) {
        z_i <- rJSCond_ms(1, x_obs[i, 1:K], init, probObs, probTrans)
        for (t in 1:K) {
          if (z_i[t] == 2.0) {
            n_det[t] <- n_det[t] + 1.0
          }
        }
      }
      
      # Algorithm 2: Multinomial FFBS for all Nu unobserved individuals at once
      rate_u <- lambda_vec[m] * (1.0 - pstar_vec[m])
      Nu <- 0.0
      if (rate_u > 0.0) {
        Nu <- rpois(1, rate_u)
      }
      out[m, 1] <- n_obs + Nu
      
      if (Nu > 0.0) {
        Nu_mat <- rJSUndet_ms(1, Nu, init, probObs, probTrans)
        for (t in 1:K) {
          out[m, t + 1] <- n_det[t] + Nu_mat[2, t]
        }
      } else {
        for (t in 1:K) {
          out[m, t + 1] <- n_det[t]
        }
      }
    }
    
    return(out)
  }
)

cat("Compiling Stage II FFBS function once...\n")
c_run_stage2_ms <- compileNimble(run_stage2_ms)

# -----------------------------------------------------------------------------
# 3. Overdispersed Initial Value Builders (Guarantee Finite Log-Prob)
# -----------------------------------------------------------------------------
make_shared_chain_inits <- function(K) {
  list(
    list(phi = 0.55, p = 0.20, xi = c(0.40, rep(0.60 / (K - 1), K - 1)), mult = 1.3),
    list(phi = 0.75, p = 0.45, xi = rep(1 / K, K),                       mult = 2.0),
    list(phi = 0.90, p = 0.70, xi = c(0.10, rep(0.90 / (K - 1), K - 1)), mult = 2.8)
  )
}

build_pxda_inits <- function(x_obs_01, M) {
  n_obs <- nrow(x_obs_01)
  K     <- ncol(x_obs_01)
  base  <- make_shared_chain_inits(K)
  
  # Valid latent state initialization for observed individuals
  z_obs_init <- matrix(2L, nrow = n_obs, ncol = K)
  for (i in seq_len(n_obs)) {
    caps <- which(x_obs_01[i, ] == 1L)
    fc   <- min(caps)
    lc   <- max(caps)
    if (fc > 1L) z_obs_init[i, 1:(fc - 1L)] <- 1L
    if (lc < K)  z_obs_init[i, (lc + 1L):K] <- 3L
  }
  
  # Valid latent state initialization for augmented individuals:
  # Must enter by occasion K because xi_tilde[K] = 1 -> probTrans[1, 1, K-1] = 0
  z_aug_init <- matrix(1L, nrow = M - n_obs, ncol = K)
  z_aug_init[, K] <- 2L
  z_init <- rbind(z_obs_init, z_aug_init)
  
  lapply(seq_along(base), function(c_idx) {
    b <- base[[c_idx]]
    gamma_0 <- min(0.90, max(n_obs / M + 0.05, (n_obs * b$mult) / M))
    n_aug   <- M - n_obs
    q_aug   <- rbinom(n_aug, size = 1L, prob = min(0.5, max(0.05, gamma_0 - n_obs / M)))
    list(
      gamma = gamma_0,
      phi   = b$phi,
      p     = b$p,
      xi    = b$xi,
      q     = c(rep(NA_integer_, n_obs), q_aug),
      z     = z_init
    )
  })
}

build_djsms_inits <- function(n_obs, K) {
  base <- make_shared_chain_inits(K)
  lapply(base, function(b) {
    list(
      lambda = n_obs * b$mult,
      phi    = b$phi,
      p      = b$p,
      xi     = b$xi
    )
  })
}

# -----------------------------------------------------------------------------
# 4. Diagnostics Helper (R-hat Trajectories, ESS, Posterior Accuracy)
# -----------------------------------------------------------------------------
compute_diagnostics <- function(chain_list, K, nburnin, rhat_grid,
                                total_mcmc_sec, truth) {
  # Drop xi[K] from multivariate R-hat because sum(xi[1:K]) = 1 is singular
  rhat_pars <- c("phi", "p", paste0("xi[", 1:(K - 1L), "]"), "N_super")
  ess_pars  <- c("phi", "p", paste0("xi[", 1:K, "]"), "N_super")
  
  # Running multivariate R-hat trajectory
  rhat_df <- do.call(rbind, lapply(rhat_grid, function(iter_end) {
    ml <- mcmc.list(lapply(chain_list, function(mat) mcmc(mat[1:iter_end, rhat_pars])))
    gd <- tryCatch(
      gelman.diag(ml, autoburnin = TRUE, multivariate = TRUE),
      error = function(e) NULL
    )
    data.frame(
      iter     = iter_end,
      mpsrf    = if (is.null(gd)) NA_real_ else as.numeric(gd$mpsrf),
      max_psrf = if (is.null(gd)) NA_real_ else max(gd$psrf[, "Point est."], na.rm = TRUE)
    )
  }))
  
  # Post-burn-in pooled summaries & ESS
  post_ml <- mcmc.list(lapply(chain_list, function(mat) {
    mcmc(mat[(nburnin + 1L):nrow(mat), ess_pars])
  }))
  ess_vec <- effectiveSize(post_ml)
  post_gd <- tryCatch(
    gelman.diag(
      mcmc.list(lapply(chain_list, function(mat) {
        mcmc(mat[(nburnin + 1L):nrow(mat), rhat_pars])
      })),
      autoburnin = FALSE, multivariate = TRUE
    ),
    error = function(e) NULL
  )
  
  pooled <- do.call(rbind, lapply(chain_list, function(mat) mat[(nburnin + 1L):nrow(mat), ]))
  N_draws   <- pooled[, "N_super"]
  phi_draws <- pooled[, "phi"]
  p_draws   <- pooled[, "p"]
  
  rhat_2k <- rhat_df$mpsrf[rhat_df$iter == 2000L]
  rhat_5k <- rhat_df$mpsrf[rhat_df$iter == 5000L]
  
  summary_row <- data.frame(
    mpsrf_2k        = if (length(rhat_2k)) rhat_2k else NA_real_,
    mpsrf_5k        = if (length(rhat_5k)) rhat_5k else NA_real_,
    mpsrf_post      = if (is.null(post_gd)) NA_real_ else as.numeric(post_gd$mpsrf),
    min_ess         = min(ess_vec),
    median_ess      = median(ess_vec),
    ess_N_super     = as.numeric(ess_vec["N_super"]),
    ess_phi         = as.numeric(ess_vec["phi"]),
    ess_p           = as.numeric(ess_vec["p"]),
    min_ess_per_sec = min(ess_vec) / total_mcmc_sec,
    ess_N_per_sec   = as.numeric(ess_vec["N_super"]) / total_mcmc_sec,
    N_mean          = mean(N_draws),
    N_sd            = sd(N_draws),
    N_lo95          = as.numeric(quantile(N_draws, 0.025)),
    N_hi95          = as.numeric(quantile(N_draws, 0.975)),
    phi_mean        = mean(phi_draws),
    p_mean          = mean(p_draws),
    stringsAsFactors = FALSE
  )
  
  list(summary = summary_row, rhat_traj = rhat_df)
}

# -----------------------------------------------------------------------------
# 5. Method Runners
# -----------------------------------------------------------------------------
fit_pxda <- function(sim, M_mult, nchains, niter, nburnin, rhat_grid, seed_base) {
  M     <- as.integer(M_mult * sim$N_true)
  n_obs <- sim$n_obs
  K     <- sim$K
  
  x_aug  <- rbind(sim$x_obs_01, matrix(0L, nrow = M - n_obs, ncol = K))
  q_data <- c(rep(1L, n_obs), rep(NA_integer_, M - n_obs))
  
  consts <- list(K = K, M = M, alpha_xi = rep(1.0, K))
  dat    <- list(x = x_aug, q = q_data)
  inits  <- build_pxda_inits(sim$x_obs_01, M)
  
  t_comp <- system.time({
    mod  <- nimbleModel(pxda_code, constants = consts, data = dat, inits = inits[[1]])
    cMod <- compileNimble(mod)
    conf <- configureMCMC(mod, monitors = c("phi", "p", "xi", "gamma", "N_super", "N_t"))
    mcmc <- buildMCMC(conf)
    cMcmc <- compileNimble(mcmc, project = mod)
  })[["elapsed"]]
  
  t_mcmc <- system.time({
    samps <- runMCMC(
      cMcmc,
      niter       = niter,
      nburnin     = 0L,
      nchains     = nchains,
      inits       = inits,
      setSeed     = seed_base + seq_len(nchains),
      progressBar = FALSE
    )
  })[["elapsed"]]
  
  diag <- compute_diagnostics(
    chain_list     = samps,
    K              = K,
    nburnin        = nburnin,
    rhat_grid      = rhat_grid,
    total_mcmc_sec = t_mcmc,
    truth          = sim
  )
  
  list(
    method         = sprintf("PX-DA (M = %dN)", M_mult),
    M              = M,
    compile_sec    = t_comp,
    stage1_sec     = t_mcmc,
    stage2_sec     = 0.0,
    total_mcmc_sec = t_mcmc,
    diag           = diag
  )
}

fit_djsms <- function(sim, nchains, niter, nburnin, rhat_grid, seed_base) {
  coll  <- collapse_unique_ch(sim$x_obs_12)
  K     <- sim$K
  n_obs <- sim$n_obs
  
  consts <- list(
    K        = K,
    n_hist   = coll$n_hist,
    w_u      = coll$w_u,
    alpha_xi = rep(1.0, K)
  )
  dat   <- list(x_u = coll$x_u, n_obs = n_obs)
  inits <- build_djsms_inits(n_obs, K)
  
  t_comp <- system.time({
    mod  <- nimbleModel(djsms_code, constants = consts, data = dat, inits = inits[[1]])
    cMod <- compileNimble(mod)
    conf <- configureMCMC(mod, monitors = c("phi", "p", "xi", "lambda", "pstar"))
    mcmc <- buildMCMC(conf)
    cMcmc <- compileNimble(mcmc, project = mod)
  })[["elapsed"]]
  
  # Stage I: Marginal MCMC over unique capture histories
  t_s1 <- system.time({
    samps <- runMCMC(
      cMcmc,
      niter       = niter,
      nburnin     = 0L,
      nchains     = nchains,
      inits       = inits,
      setSeed     = seed_base + seq_len(nchains),
      progressBar = FALSE
    )
  })[["elapsed"]]
  
  # Stage II: Exact FFBS abundance sampling on post-burn-in draws (all chains)
  xi_cols <- paste0("xi[", 1:K, "]")
  set.seed(seed_base + 999L)
  t_s2 <- system.time({
    s2_list <- lapply(samps, function(mat) {
      post_idx <- (nburnin + 1L):nrow(mat)
      c_run_stage2_ms(
        x_obs      = sim$x_obs_12,
        lambda_vec = as.numeric(mat[post_idx, "lambda"]),
        pstar_vec  = as.numeric(mat[post_idx, "pstar"]),
        phi_vec    = as.numeric(mat[post_idx, "phi"]),
        p_vec      = as.numeric(mat[post_idx, "p"]),
        xi_mat     = unname(mat[post_idx, xi_cols, drop = FALSE])
      )
    })
  })[["elapsed"]]
  
  # Attach N_super to full chains so R-hat trajectories are directly comparable to PX-DA:
  # - Burn-in draws: exact conditional draw N_super = n_obs + Poisson(lambda * (1 - p*))
  # - Post-burn-in draws: Stage II FFBS N_super
  samps_full <- lapply(seq_along(samps), function(c_idx) {
    mat <- samps[[c_idx]]
    rate_burn <- pmax(0.0, mat[1:nburnin, "lambda"] * (1.0 - mat[1:nburnin, "pstar"]))
    N_burn    <- n_obs + rpois(nburnin, lambda = rate_burn)
    N_post    <- s2_list[[c_idx]][, 1L]
    cbind(mat, N_super = c(N_burn, N_post))
  })
  
  total_sec <- t_s1 + t_s2
  diag <- compute_diagnostics(
    chain_list     = samps_full,
    K              = K,
    nburnin        = nburnin,
    rhat_grid      = rhat_grid,
    total_mcmc_sec = total_sec,
    truth          = sim
  )
  
  list(
    method         = "Collapsed (dJS_ms)",
    M              = NA_integer_,
    compile_sec    = t_comp,
    stage1_sec     = t_s1,
    stage2_sec     = t_s2,
    total_mcmc_sec = total_sec,
    diag           = diag
  )
}

# -----------------------------------------------------------------------------
# 6. Execute Simulation Study
# -----------------------------------------------------------------------------
all_summaries <- list()
all_rhats     <- list()
t_global_start <- proc.time()[["elapsed"]]

run_idx <- 0L
for (s_i in seq_len(nrow(SCENARIOS))) {
  N_val <- SCENARIOS$N_true[s_i]
  p_val <- SCENARIOS$p_true[s_i]
  scen_label <- sprintf("N = %d, p = %.2f", N_val, p_val)
  
  for (rep_i in seq_len(N_REPS)) {
    sim_seed <- 202700L + s_i * 100L + rep_i
    sim      <- sim_standard_js(N_val, K, XI_TRUE, PHI_TRUE, p_val, seed = sim_seed)
    coll     <- collapse_unique_ch(sim$x_obs_12)
    
    cat(sprintf(
      "\n=== Scenario: %s (Rep %d/%d) | n_obs = %d | unique n* = %d (%.0f%% reduction) ===\n",
      scen_label, rep_i, N_REPS, sim$n_obs, coll$n_hist,
      100 * (1 - coll$n_hist / sim$n_obs)
    ))
    
    runners <- list(
      function() fit_djsms(sim, N_CHAINS, N_ITER, N_BURNIN, RHAT_GRID, sim_seed + 10L),
      function() fit_pxda(sim, 2L, N_CHAINS, N_ITER, N_BURNIN, RHAT_GRID, sim_seed + 20L),
      function() fit_pxda(sim, 4L, N_CHAINS, N_ITER, N_BURNIN, RHAT_GRID, sim_seed + 30L)
    )
    
    for (fn in runners) {
      res <- fn()
      run_idx <- run_idx + 1L
      
      cat(sprintf(
        "  %-19s | MCMC: %6.1fs (S1: %5.1fs, S2: %4.1fs) | Rhat(5k): %5.2f | MinESS/s: %6.2f | Nhat: %.1f [%.0f, %.0f]\n",
        res$method, res$total_mcmc_sec, res$stage1_sec, res$stage2_sec,
        res$diag$summary$mpsrf_5k, res$diag$summary$min_ess_per_sec,
        res$diag$summary$N_mean, res$diag$summary$N_lo95, res$diag$summary$N_hi95
      ))
      
      meta <- data.frame(
        scenario       = scen_label,
        N_true         = N_val,
        p_true         = p_val,
        rep            = rep_i,
        n_obs          = sim$n_obs,
        n_hist         = coll$n_hist,
        method         = res$method,
        M              = res$M,
        compile_sec    = res$compile_sec,
        stage1_sec     = res$stage1_sec,
        stage2_sec     = res$stage2_sec,
        total_mcmc_sec = res$total_mcmc_sec,
        stringsAsFactors = FALSE
      )
      
      all_summaries[[run_idx]] <- cbind(meta, res$diag$summary)
      
      rt <- res$diag$rhat_traj
      rt$scenario <- scen_label
      rt$N_true   <- N_val
      rt$p_true   <- p_val
      rt$rep      <- rep_i
      rt$method   <- res$method
      all_rhats[[run_idx]] <- rt
      
      # Checkpoint after every fit so partial runs are never lost
      saveRDS(
        list(
          summary = do.call(rbind, all_summaries),
          rhat    = do.call(rbind, all_rhats)
        ),
        file = file.path(OUT_DIR, "sim_results_checkpoint.rds")
      )
    }
  }
}

summary_df <- do.call(rbind, all_summaries)
rhat_df    <- do.call(rbind, all_rhats)

# Compute relative runtime and ESS/sec speedup vs. PX-DA (M = 2N) within each scenario/rep
summary_df$rel_time        <- NA_real_
summary_df$eff_gain_vs_2N  <- NA_real_
for (s_i in seq_len(nrow(SCENARIOS))) {
  for (rep_i in seq_len(N_REPS)) {
    idx <- which(summary_df$N_true == SCENARIOS$N_true[s_i] &
                   summary_df$p_true == SCENARIOS$p_true[s_i] &
                   summary_df$rep == rep_i)
    base_idx <- idx[summary_df$method[idx] == "PX-DA (M = 2N)"]
    summary_df$rel_time[idx]       <- summary_df$total_mcmc_sec[idx] / summary_df$total_mcmc_sec[base_idx]
    summary_df$eff_gain_vs_2N[idx] <- summary_df$min_ess_per_sec[idx] / summary_df$min_ess_per_sec[base_idx]
  }
}

write.csv(summary_df, file.path(OUT_DIR, "sim_summary.csv"), row.names = FALSE)
write.csv(rhat_df,    file.path(OUT_DIR, "sim_rhat_traj.csv"), row.names = FALSE)

cat(sprintf(
  "\nAll runs complete in %.1f minutes.\n",
  (proc.time()[["elapsed"]] - t_global_start) / 60
))

# -----------------------------------------------------------------------------
# 7. Presentation-Ready Figures (Matching NOAA Beamer Palette)
# -----------------------------------------------------------------------------
method_levels <- c("PX-DA (M = 2N)", "PX-DA (M = 4N)", "Collapsed (dJS_ms)")
summary_df$method <- factor(summary_df$method, levels = method_levels)
rhat_df$method    <- factor(rhat_df$method,    levels = method_levels)

# Aggregate across replicates if N_REPS > 1
agg_sum <- aggregate(
  cbind(total_mcmc_sec, stage1_sec, stage2_sec, min_ess_per_sec, ess_N_per_sec,
        mpsrf_5k, rel_time, eff_gain_vs_2N, N_mean) ~ scenario + N_true + p_true + method,
  data = summary_df, FUN = mean
)
agg_rhat <- aggregate(
  mpsrf ~ scenario + N_true + p_true + method + iter,
  data = rhat_df, FUN = function(x) mean(x, na.rm = TRUE)
)

# Figure 1: Runtime (log scale) & Min ESS/sec side-by-side
p_speed <- ggplot(agg_sum, aes(x = method, y = total_mcmc_sec, fill = method)) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = sprintf("%.1fs", total_mcmc_sec)),
    vjust = -0.35, size = 3.2, color = "#00467F", fontface = "bold"
  ) +
  facet_wrap(~ scenario, scales = "free_y") +
  scale_fill_manual(values = NOAA_COLS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "Total MCMC Runtime (3 Chains x 15,000 Iterations)",
    x = NULL, y = "Elapsed Time (seconds)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 18, hjust = 1),
    strip.text = element_text(face = "bold", color = "#00467F"),
    plot.title = element_text(face = "bold", color = "#008998")
  )

p_ess <- ggplot(agg_sum, aes(x = method, y = min_ess_per_sec, fill = method)) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = sprintf("%.1f", min_ess_per_sec)),
    vjust = -0.35, size = 3.2, color = "#00467F", fontface = "bold"
  ) +
  facet_wrap(~ scenario, scales = "free_y") +
  scale_fill_manual(values = NOAA_COLS) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "Sampling Efficiency: Minimum ESS per Second",
    x = NULL, y = "Min ESS / second (higher is better)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 18, hjust = 1),
    strip.text = element_text(face = "bold", color = "#00467F"),
    plot.title = element_text(face = "bold", color = "#008998")
  )

# Figure 2: Multivariate R-hat Convergence Trajectory
p_rhat <- ggplot(agg_rhat, aes(x = iter / 1000, y = mpsrf, color = method)) +
  geom_hline(yintercept = 1.05, linetype = "dashed", color = "#646464") +
  geom_line(linewidth = 1.05) +
  geom_point(size = 1.6) +
  facet_wrap(~ scenario, scales = "free_y") +
  scale_color_manual(values = NOAA_COLS) +
  labs(
    title = "Convergence Speed: Multivariate Gelman-Rubin Diagnostic",
    x = "MCMC Iterations (thousands)", y = expression("Multivariate " * hat(R)),
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", color = "#00467F"),
    plot.title = element_text(face = "bold", color = "#008998")
  )

ggsave(file.path(OUT_DIR, "fig_sim_runtime.pdf"), p_speed, width = 7.5, height = 4.6)
ggsave(file.path(OUT_DIR, "fig_sim_ess_sec.pdf"), p_ess,   width = 7.5, height = 4.6)
ggsave(file.path(OUT_DIR, "fig_sim_rhat.pdf"),    p_rhat,  width = 7.5, height = 4.6)

# -----------------------------------------------------------------------------
# 8. Export Beamer-Ready LaTeX Table Snippet
# -----------------------------------------------------------------------------
tex_lines <- c(
  "\\begin{tabular}{llcccc}",
  "\\toprule",
  "\\textbf{Scenario} & \\textbf{Method} & \\textbf{Time (s)} & \\textbf{Rel.\\ Time} & \\textbf{Multiv.\\ $\\hat{R}$ (5k)} & \\textbf{Min ESS/s} \\\\",
  "\\midrule"
)
for (i in seq_len(nrow(agg_sum))) {
  r <- agg_sum[i, ]
  is_coll <- r$method == "Collapsed (dJS_ms)"
  row_str <- sprintf(
    "%s & %s & %.1f & %.2f$\\times$ & %.2f & %.1f \\\\",
    r$scenario, r$method, r$total_mcmc_sec, r$rel_time, r$mpsrf_5k, r$min_ess_per_sec
  )
  if (is_coll) {
    row_str <- sprintf(
      "\\textcolor{coral2}{%s} & \\textcolor{coral2}{\\textbf{%s}} & \\textcolor{coral2}{\\textbf{%.1f}} & \\textcolor{coral2}{\\textbf{%.2f$\\times$}} & \\textcolor{coral2}{\\textbf{%.2f}} & \\textcolor{coral2}{\\textbf{%.1f}} \\\\",
      r$scenario, r$method, r$total_mcmc_sec, r$rel_time, r$mpsrf_5k, r$min_ess_per_sec
    )
  }
  tex_lines <- c(tex_lines, row_str)
}
tex_lines <- c(tex_lines, "\\bottomrule", "\\end{tabular}")
writeLines(tex_lines, file.path(OUT_DIR, "sim_summary_table.tex"))

print(agg_sum[, c("scenario", "method", "total_mcmc_sec", "rel_time", "mpsrf_5k", "min_ess_per_sec", "N_mean")])