<!-- README.md is generated from README.Rmd. Please edit that file -->

# nimbleJSextras: For Bayesian Inference of Jolly-Seber Models in NIMBLE

<p align="center">
  <img src="logo/nimbleJSextras_logo.png" height="250" align="middle"/> 
  &nbsp; &nbsp; &nbsp; &nbsp;
  <img src="logo/noaa_fisheries.png" height="175" align="middle"/>
</p>
<!-- badges: start -->

[![R-universe
status](https://dsjohnson.r-universe.dev/badges/nimbleJSextras)](https://dsjohnson.r-universe.dev/nimbleJSextras)
[![License:
CC0](https://img.shields.io/badge/License-CC0_1.0-lightgrey.svg)](https://creativecommons.org/publicdomain/zero/1.0/)
[![Depends:
NIMBLE](https://img.shields.io/badge/Depends-NIMBLE-blue.svg)](https://r-nimble.org)
<!-- badges: end -->

**Additional Functions and Distributions for Bayesian Inference of
Jolly-Seber Models in NIMBLE**

`nimbleJSextras` provides compiled Hidden Markov Model (HMM)
distributions, forward-filtering backward-sampling (FFBS) abundance
samplers, and helper utilities for fitting open-population **Jolly-Seber
(JS)** capture-recapture models in [NIMBLE](https://r-nimble.org) using
a **collapsed Gibbs sampling** framework—without Parameter-Expansion
Data Augmentation (PX-DA).

------------------------------------------------------------------------

## Key Features

- **No Data Augmentation Required**: Eliminates choosing an arbitrary
  augmented superpopulation size *M*, avoiding truncation bias from
  under-augmenting and wasted computation from over-augmenting.
- **Scales with Unique Capture Histories**: Vectorized distributions
  (`dJS_ms_fast`) aggregate over unique observed capture histories with
  multiplicity weights (*n*<sub>hist</sub> ≪ *n*<sub>obs</sub>) and
  exploit shared pre-first-capture and post-last-capture dynamic
  programming tables.
- **Two-Stage Abundance Sampling**: Separates inference into (1) Stage I
  MCMC over demographic and detection parameters using the marginalized
  JS likelihood, and (2) Stage II exact FFBS draws of occasion- and
  state-specific abundances for both detected (`sample_det_ms_fast` /
  `dJSCond_ms_fast`) and undetected (`sample_undet_ms_fast` /
  `dJSUndet_ms_fast`) individuals.
- **Flexible Observation & State Models**: Supports multistate
  capture-recapture (`*_ms_fast`, `*_ms`), robust-design binomial counts
  (`*_binom`), continuous-time Poisson counts (`*_pois`), and banded
  continuous-mark/covariate JS models (`*_mark_fast`).

------------------------------------------------------------------------

## Installation

Install pre-compiled binaries or source packages from
[R-universe](https://dsjohnson.r-universe.dev/nimbleJSextras):

``` r
install.packages("nimbleJSextras", repos = "https://dsjohnson.r-universe.dev")
```

Or install the development version directly from GitHub using `remotes`:

``` r
# install.packages("remotes")
remotes::install_github("dsjohnson/nimbleJSextras/nimbleJSextras")
```

------------------------------------------------------------------------

## Quick Multistate Example: Non-Breeder / Breeder Dynamics

Below is a complete, fast-running example of a **2-state Jolly-Seber
model** (**State 1: Non-Breeder**, **State 2: Breeder**) across *K* = 6
primary occasions. Non-breeders have lower detection probability
(*p*<sub>1</sub> = 0.45) than breeders (*p*<sub>2</sub> = 0.78), and
individuals transition between breeding states across occasions.

The workflow simulates a superpopulation of *N* = 300 individuals,
collapses observed histories via `prep_ms_fast()`, fits the marginalized
Stage I model in NIMBLE with `dJS_ms_fast()`, and reconstructs
state-specific abundance trajectories in Stage II using
`sample_det_ms_fast()` and `sample_undet_ms_fast()`.

``` r
library(nimble)
library(nimbleJSextras)

set.seed(2026)

# ---------------------------------------------------------------------------
# 1. Simulate a 2-State (Non-Breeder / Breeder) Superpopulation
# ---------------------------------------------------------------------------
N_true <- 300L
K      <- 6L
J      <- 2L   # Active states: 1 = Non-Breeder, 2 = Breeder
O      <- 3L   # Observation classes: 1 = Uncaptured, 2 = Seen State 1, 3 = Seen State 2

# Entry probabilities across occasions (length K) and entry state mix (K x J)
xi_true    <- c(0.35, 0.20, 0.15, 0.12, 0.10, 0.08)
alpha_true <- matrix(c(0.70, 0.30), nrow = K, ncol = J, byrow = TRUE)

# State-specific survival ((K - 1) x J) and transition matrices (J x J x (K - 1))
phi_s_true <- c(0.82, 0.78)
phi_true   <- matrix(phi_s_true, nrow = K - 1L, ncol = J, byrow = TRUE)

Psi_true <- array(0.0, dim = c(J, J, K - 1L))
for (t in 1:(K - 1L)) {
  Psi_true[, , t] <- matrix(
    c(0.65, 0.35,   # Non-Breeder -> (Non-Breeder, Breeder)
      0.40, 0.60),  # Breeder     -> (Non-Breeder, Breeder)
    nrow = J, ncol = J, byrow = TRUE
  )
}

# Active-state observation array (J x O x K): col 1 = uncaptured, cols 2:3 = seen in state 1:2
p_true       <- c(0.45, 0.78)
probObs_true <- array(0.0, dim = c(J, O, K))
for (t in 1:K) {
  probObs_true[1, , t] <- c(1.0 - p_true[1], p_true[1], 0.0)
  probObs_true[2, , t] <- c(1.0 - p_true[2], 0.0, p_true[2])
}

# Simulate latent trajectories (1 = pre-entry, 2..J+1 = active states 1..J, J+2 = exited)
z_true    <- matrix(1L, nrow = N_true, ncol = K)
ch_all    <- matrix(1L, nrow = N_true, ncol = K)
entry_occ <- sample.int(K, size = N_true, replace = TRUE, prob = xi_true)

for (i in seq_len(N_true)) {
  b_i <- entry_occ[i]
  z_true[i, b_i] <- 1L + sample.int(J, size = 1L, prob = alpha_true[b_i, ])
  if (b_i < K) {
    for (t in b_i:(K - 1L)) {
      curr <- z_true[i, t]
      if (curr == J + 2L) {
        z_true[i, t + 1L] <- J + 2L
      } else {
        s <- curr - 1L
        if (runif(1L) < phi_true[t, s]) {
          z_true[i, t + 1L] <- 1L + sample.int(J, size = 1L, prob = Psi_true[s, , t])
        } else {
          z_true[i, t + 1L] <- J + 2L
        }
      }
    }
  }
  for (t in b_i:K) {
    s <- z_true[i, t] - 1L
    if (s >= 1L && s <= J) {
      ch_all[i, t] <- sample.int(O, size = 1L, prob = probObs_true[s, , t])
    }
  }
}

# Retain individuals captured at least once and collapse to unique histories
ever_cap <- which(rowSums(ch_all > 1L) > 0L)
ms_data  <- prep_ms_fast(ch_all[ever_cap, , drop = FALSE], collapse = TRUE)

cat(sprintf(
  "Captured individuals: %d | Unique capture histories: %d\n",
  ms_data$n_obs, ms_data$n_hist
))
#> Captured individuals: 250 | Unique capture histories: 115

# ---------------------------------------------------------------------------
# 2. Stage I: Marginalized Multistate JS Model in NIMBLE
# ---------------------------------------------------------------------------
js_ms_code <- nimbleCode({
  # Superpopulation intensity and entry probabilities
  lambda ~ dgamma(0.001, 0.001)
  xi[1:K] ~ ddirch(alpha_xi[1:K])
  alpha_b ~ dbeta(2, 2) # Probability of entering as a Breeder (State 2)

  for (t in 1:K) {
    alpha[t, 1] <- 1.0 - alpha_b
    alpha[t, 2] <- alpha_b
  }

  # State-specific survival, breeding transition, and detection priors
  for (j in 1:J) {
    phi_s[j]   ~ dbeta(2, 2)
    psi_to2[j] ~ dbeta(2, 2)
    p_det[j]   ~ dbeta(2, 2)
  }

  for (t in 1:(K - 1)) {
    for (j in 1:J) {
      phi[t, j]    <- phi_s[j]
      Psi[j, 1, t] <- 1.0 - psi_to2[j]
      Psi[j, 2, t] <- psi_to2[j]
    }
  }

  for (t in 1:K) {
    probObs[1, 1, t] <- 1.0 - p_det[1]
    probObs[1, 2, t] <- p_det[1]
    probObs[1, 3, t] <- 0.0

    probObs[2, 1, t] <- 1.0 - p_det[2]
    probObs[2, 2, t] <- 0.0
    probObs[2, 3, t] <- p_det[2]
  }

  # Marginal probability of ever being detected across K occasions
  pstar <- pstar_ms_fast(
    xi[1:K],
    alpha[1:K, 1:J],
    phi[1:(K - 1), 1:J],
    Psi[1:J, 1:J, 1:(K - 1)],
    probObs[1:J, 1:O, 1:K]
  )

  # Weighted zero-truncated likelihood over unique capture histories
  x_obs[1:n_hist, 1:K] ~ dJS_ms_fast(
    xi        = xi[1:K],
    alpha     = alpha[1:K, 1:J],
    phi       = phi[1:(K - 1), 1:J],
    Psi       = Psi[1:J, 1:J, 1:(K - 1)],
    probObs   = probObs[1:J, 1:O, 1:K],
    pstar     = pstar,
    weight    = weight[1:n_hist],
    first_cap = first_cap[1:n_hist],
    last_cap  = last_cap[1:n_hist]
  )

  # Marginal count model for total observed individuals
  n_captured ~ dpois(lambda * pstar)
})

constants <- list(
  K         = K,
  J         = J,
  O         = O,
  n_hist    = ms_data$n_hist,
  alpha_xi  = rep(1.0, K),
  weight    = ms_data$weight,
  first_cap = ms_data$first_cap,
  last_cap  = ms_data$last_cap
)

data <- list(
  x_obs      = ms_data$x,
  n_captured = ms_data$n_obs
)

inits <- list(
  lambda  = ms_data$n_obs / 0.75,
  xi      = rep(1.0 / K, K),
  alpha_b = 0.35,
  phi_s   = c(0.80, 0.80),
  psi_to2 = c(0.35, 0.60),
  p_det   = c(0.50, 0.75)
)

model  <- nimbleModel(js_ms_code, constants = constants, data = data, inits = inits)
cModel <- compileNimble(model)

conf <- configureMCMC(
  model,
  monitors = c("lambda", "pstar", "alpha_b", "phi_s", "psi_to2", "p_det", "xi")
)
#> ===== Monitors =====
#> thin = 1: alpha_b, lambda, p_det, phi_s, psi_to2, pstar, xi
#> ===== Samplers =====
#> RW_dirichlet sampler (1)
#>   - xi[1:6] 
#> RW sampler (7)
#>   - alpha_b
#>   - phi_s[]  (2 elements)
#>   - psi_to2[]  (2 elements)
#>   - p_det[]  (2 elements)
#> conjugate sampler (1)
#>   - lambda
mcmc  <- buildMCMC(conf)
cMcmc <- compileNimble(mcmc, project = model)

samples <- runMCMC(cMcmc, niter = 2500, nburnin = 500, thin = 2, setSeed = 42)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|

# ---------------------------------------------------------------------------
# 3. Stage II: Reconstruct Superpopulation & State-Specific Abundances
# ---------------------------------------------------------------------------
c_sample_det   <- compileNimble(sample_det_ms_fast)
c_sample_undet <- compileNimble(sample_undet_ms_fast)

n_draws <- nrow(samples)
N_super <- numeric(n_draws)
N1_t    <- matrix(0.0, nrow = n_draws, ncol = K) # Active Non-Breeders
N2_t    <- matrix(0.0, nrow = n_draws, ncol = K) # Active Breeders

for (m in seq_len(n_draws)) {
  s_m   <- samples[m, ]
  xi_m  <- s_m[paste0("xi[", 1:K, "]")]
  ab_m  <- s_m["alpha_b"]
  alp_m <- matrix(c(1.0 - ab_m, ab_m), nrow = K, ncol = J, byrow = TRUE)
  phi_m <- matrix(s_m[c("phi_s[1]", "phi_s[2]")], nrow = K - 1L, ncol = J, byrow = TRUE)

  Psi_m <- array(0.0, dim = c(J, J, K - 1L))
  for (t in 1:(K - 1L)) {
    Psi_m[1, , t] <- c(1.0 - s_m["psi_to2[1]"], s_m["psi_to2[1]"])
    Psi_m[2, , t] <- c(1.0 - s_m["psi_to2[2]"], s_m["psi_to2[2]"])
  }

  po_m <- array(0.0, dim = c(J, O, K))
  for (t in 1:K) {
    po_m[1, , t] <- c(1.0 - s_m["p_det[1]"], s_m["p_det[1]"], 0.0)
    po_m[2, , t] <- c(1.0 - s_m["p_det[2]"], 0.0, s_m["p_det[2]"])
  }

  # FFBS state counts for observed individuals ((J + 2) x K)
  det_counts <- c_sample_det(
    x         = ms_data$x,
    weight    = ms_data$weight,
    xi        = xi_m,
    alpha     = alp_m,
    phi       = phi_m,
    Psi       = Psi_m,
    probObs   = po_m,
    first_cap = ms_data$first_cap,
    last_cap  = ms_data$last_cap
  )

  # Multinomial FFBS state counts for undetected individuals
  Nu_m <- rpois(1L, s_m["lambda"] * (1.0 - s_m["pstar"]))
  undet_counts <- if (Nu_m > 0L) {
    c_sample_undet(
      Nu      = as.numeric(Nu_m),
      xi      = xi_m,
      alpha   = alp_m,
      phi     = phi_m,
      Psi     = Psi_m,
      probObs = po_m
    )
  } else {
    matrix(0.0, nrow = J + 2L, ncol = K)
  }

  tot_counts   <- det_counts + undet_counts
  N_super[m]   <- ms_data$n_obs + Nu_m
  N1_t[m, ]    <- tot_counts[2, ] # Row 2 = Active State 1 (Non-Breeder)
  N2_t[m, ]    <- tot_counts[3, ] # Row 3 = Active State 2 (Breeder)
}

# Compare Posterior Summaries vs. Simulated Truth
cat(sprintf(
  "Superpopulation N  -- True: %d | Post. Mean: %.1f (95%% CI: %.0f - %.0f)\n",
  N_true, mean(N_super), quantile(N_super, 0.025), quantile(N_super, 0.975)
))
#> Superpopulation N  -- True: 300 | Post. Mean: 304.3 (95% CI: 281 - 335)

abund_summary <- data.frame(
  Occasion       = 1:K,
  True_NonBreed  = colSums(z_true == 2L),
  Est_NonBreed   = round(colMeans(N1_t), 1),
  True_Breed     = colSums(z_true == 3L),
  Est_Breed      = round(colMeans(N2_t), 1)
)
print(abund_summary, row.names = FALSE)
#>  Occasion True_NonBreed Est_NonBreed True_Breed Est_Breed
#>         1            81         72.9         31      28.9
#>         2            88         86.7         62      71.3
#>         3           100        100.0         77      80.6
#>         4            99        101.7         77      85.3
#>         5            89         87.1         78      85.2
#>         6            93         92.0         60      72.7
```

------------------------------------------------------------------------

## Case Studies & Extended Examples

Full real-world analyses using `nimbleJSextras` are available in the
[`examples/`](https://github.com/dsjohnson/nimbleJSextras/tree/master/examples)
directory:

- **European Dipper (*Cinclus cinclus*)**: Classic open-population
  dataset parameterized via Link-Barker *per capita* recruitment,
  illustrating substantial speedups over PX-DA.
- **Hawaiian Green Sea Turtles (*Honu*; *Chelonia mydas*)**: Large-scale
  44-year, 16-state breeding return-time JS model at Lalo (French
  Frigate Shoals) accounting for multi-year remigration intervals and
  effort-dependent detection.

------------------------------------------------------------------------

## Hex Logo Inspiration

The centerpiece is a stylized Hawaiian green sea turtle (*Chelonia
mydas*), known culturally as *Honu*—a revered symbol of navigation,
resilience, and longevity. Development of `nimbleJSextras` was driven
directly by statistical challenges in modeling the multi-decade nesting
dynamics of Honu at Lalo (French Frigate Shoals) in the
Papahānaumokuākea Marine National Monument, managed by the NOAA
Fisheries Pacific Islands Fisheries Science Center (PIFSC).

In the background, the sun rises over a volcanic island ridge, inspired
by Lēʻahi (Diamond Head on the island of Oʻahu) and the atoll of Lalo,
accompanied by a soaring ʻiwa (Great Frigatebird, *Fregata minor*),
traditional guardian and navigator of Pacific voyagers. The turtle’s
shell scutes form a multistate Hidden Markov Model (HMM) transition
network. The circular nodes represent discrete biological states (e.g.,
pre-entry, uncaptured/foraging, breeding, and exited/dead), with
directional arrows illustrating the Markov transitions. The colored dots
represent a binary capture-history Sequence (1 0 1 1 0 1), the
fundamental data unit of the model.

------------------------------------------------------------------------

## Disclaimer

<img src="logo/noaa_fisheries.png" alt="NOAA Fisheries" width="160" />

*This software package is developed and maintained by scientists at the
NOAA Fisheries Pacific Islands Fisheries Science Center and should be
considered a fundamental research communication. The recommendations and
conclusions presented here are those of the authors and this software
should not be construed as official communication by NMFS, NOAA, or the
U.S. Dept. of Commerce. In addition, reference to trade names does not
imply endorsement by the National Marine Fisheries Service, NOAA. While
the best efforts have been made to insure the highest quality, tools
such as this are under constant development and are subject to change.*
