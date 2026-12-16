#' Jolly-Seber Distributions for NIMBLE Models
#'
#' \code{dJS_ms} provides multistate Jolly-Seber (JS) distributions,
#' \code{dJS_binom} provides binomial JS distributions for standard JS and
#' robust design JS models, \code{dJS_pois} provides JS distributions for
#' Poisson robust design (e.g., continuous-time secondary occasions), and
#' \code{dJS_mark_fast} provides a vectorized banded-sparse conditional JS
#' likelihood for capture histories with continuous time-varying marks.
#' The \code{pstar_*} functions calculate the overall probability of detection
#' across the study period required by the conditional JS distributions.
#'
#' @name dJS
#' @aliases dJS_ms rJS_ms pstar_ms dJS_binom rJS_binom pstar_binom dJS_pois rJS_pois pstar_pois dJS_mark_fast rJS_mark_fast pstar_mark_fast
#'
#' @param x For \code{dJS_ms}, \code{dJS_binom}, and \code{dJS_pois}, a numeric
#'   vector of an individual capture history of length \code{K}. For
#'   \code{dJS_mark_fast}, an \code{n_obs x K} binary capture-history matrix
#'   (\code{1} = captured, \code{0} = not captured) for all observed individuals.
#' @param init Numeric vector of initial state probabilities at occasion
#'   \code{t = 1} of length \code{J + 2} (where \code{J} is the number of
#'   intermediate active states, plus 1 pre-entry state and 1 post-exit state).
#' @param probObs Time-dependent 3D array of observation probabilities of
#'   dimensions \code{(J + 2) x O x K}, where \code{probObs[s, o, t]} is the
#'   probability that an individual in latent state \code{s} is recorded in
#'   observation class \code{o} at occasion \code{t}.
#' @param probTrans Time-dependent 3D array of state transition probabilities of
#'   dimensions \code{(J + 2) x (J + 2) x (K - 1)} (or \code{K}), where
#'   \code{probTrans[r, s, t]} is the probability of transitioning from state
#'   \code{r} at occasion \code{t} to state \code{s} at occasion \code{t + 1}.
#' @param pstar Numeric scalar giving the overall probability of being detected
#'   at least once during the study, computed via the corresponding
#'   \code{pstar_*} function.
#' @param weight Numeric scalar giving the multiplicity (frequency) of a unique
#'   capture history in the full dataset. Default is \code{1}.
#' @param len Integer length of capture history \code{x} (\code{K}).
#' @param log Integer/logical; if \code{1} (\code{TRUE}), log-density is returned.
#' @param n Integer number of random draws for \code{rJS_*} functions (currently
#'   only \code{n = 1} is supported, included for NIMBLE distribution
#'   registration).
#' @param prob A \code{K x J} matrix of detection probabilities for each active
#'   state \code{1, ..., J} at occasion \code{t} (used in \code{dJS_binom},
#'   \code{rJS_binom}, \code{pstar_binom}, \code{dJS_mark_fast},
#'   \code{rJS_mark_fast}, and \code{pstar_mark_fast}).
#' @param size Numeric vector of length \code{K} giving the number of secondary
#'   occasions (binomial trials) for each primary occasion.
#' @param rate A \code{K x J} matrix of Poisson detection rates for each active
#'   state \code{1, ..., J} at occasion \code{t}.
#' @param xi Numeric vector of length \code{K} giving unconditional occasion
#'   entry probabilities (typically summing to 1 across occasions \code{1:K}).
#' @param alpha A \code{K x J} matrix of entry state distributions, where
#'   \code{alpha[t, j]} is the conditional probability of entering into active
#'   state \code{j} given entry at occasion \code{t}.
#' @param phi A \code{(K - 1) x J} matrix of survival/retention probabilities,
#'   where \code{phi[t, r]} is the probability of remaining active from occasion
#'   \code{t} to \code{t + 1} given state \code{r} at occasion \code{t}.
#' @param Psi A \code{J x J x (K - 1)} array of active-state transition
#'   probabilities conditional on survival, where \code{Psi[r, j, t]} is the
#'   probability of transitioning from active state \code{r} at occasion \code{t}
#'   to active state \code{j} at occasion \code{t + 1}.
#' @param emit_band An \code{n_obs x K x W} array of precomputed banded mark
#'   emission densities on capture occasions (from \code{prep_mark_bands}).
#' @param j_lo An \code{n_obs x K} matrix of lower active-state indices
#'   (\code{1..J}) for each individual's non-zero emission band at occasion
#'   \code{t}.
#' @param j_hi An \code{n_obs x K} matrix of upper active-state indices
#'   (\code{1..J}) for each individual's non-zero emission band at occasion
#'   \code{t}.
#' @param first_cap Numeric/integer vector of length \code{n_obs} giving each
#'   observed individual's first capture occasion (\code{1..K}).
#' @param last_cap Numeric/integer vector of length \code{n_obs} giving each
#'   observed individual's last capture occasion (\code{1..K}).
#'
#' @return
#' \itemize{
#'   \item \code{dJS_*}: Numeric scalar giving the conditional likelihood (or
#'     log-likelihood when \code{log = 1}).
#'   \item \code{rJS_ms}, \code{rJS_binom}, \code{rJS_pois}: Numeric vector of
#'     simulated capture history of length \code{len}. \code{rJS_mark_fast}
#'     returns an \code{n_obs x K} zero matrix placeholder for NIMBLE
#'     registration.
#'   \item \code{pstar_*}: Numeric scalar giving the overall probability of
#'     detection across occasions \code{1:K}.
#' }
#'
#' @import nimble nimbleEcology
#' @include hmm_dists.R
#' @export
dJS_ms <- nimble::nimbleFunction(
  run = function(x = double(1),    ## Observed capture (state) history
                 init = double(1),##
                 probObs = double(3),
                 probTrans = double(3),
                 pstar = double(),
                 weight = double(default=1),
                 len = integer(default=1),
                 log = integer(default = 0)) {
    K <- length(x)
    du <- dDHMMo(x, init, probObs, probTrans, K, 0, 1)
    logL <- weight*(du - log(pstar))
    returnType(double(0))
    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble nimbleEcology
#' @export
#' @rdname dJS
rJS_ms <- nimble::nimbleFunction(
  run = function(n = integer(),    ## Observed capture (state) history
                 init = double(1),##
                 probObs = double(3),
                 probTrans = double(3),
                 pstar = double(default=0),
                 weight = double(default=1),
                 len = integer()
  ) {
    ind <- 0
    b <- 0
    while(b==0){
      x <- rDHMMo(n=1, init, probObs, probTrans, len, 0)
      ind <- ind+1
      if(!all(x==1) | ind>10000) b=1
    }
    returnType(double(1))
    return(x)
  }
)

#' @import nimble nimbleEcology
#' @export
#' @rdname dJS
pstar_ms <- nimble::nimbleFunction(
  run = function(init = double(1),
                 probObs = double(3),
                 probTrans = double(3),
                 len = integer()
  ) {
    ones <- rep(1,len)
    pstar <- 1 - dDHMMo(ones, init, probObs, probTrans, len, 0)
    returnType(double(0))
    return(pstar)
  }
)

# #' @import nimble nimbleEcology
# dJS_ms_n2ll <- nimble::nimbleFunction(
#   run = function(x = double(1),    ## Observed capture (state) history
#                  init = double(1),##
#                  probObs = double(3),
#                  probTrans = double(3),
#                  pstar = double(),
#                  weight = double(default=1),
#                  len = integer(default=1),
#                  log = integer(default = 0)
#   ) {
#     K <- length(x)
#     du <- dDHMMo(x, init, probObs, probTrans, K, 0, 1)
#     logn <- dpois(n, lambda*(1-pstar), log=1)/n
#     n2ll <- -2*weight*(du - log(pstar) + logn)
#     returnType(double(0))
#     return(n2ll)
#   }
# )


# -----------------------------------------------------------------------------
# Binomial addition
# -----------------------------------------------------------------------------

#' @import nimble
#' @export
#' @rdname dJS
dJS_binom <- nimble::nimbleFunction(
  run = function(x = double(1),    ## Observed capture (state) history
                 init = double(1),##
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 pstar = double(),
                 weight = double(default=1),
                 len = integer(default=0),
                 log = integer(default = 0)) {
    K <- length(x)
    du <- dhmm_binom(x, init, prob, size, probTrans, K, 1)
    logL <- weight*(du - log(pstar))
    returnType(double(0))
    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble
#' @export
#' @rdname dJS
rJS_binom <- nimble::nimbleFunction(
  run = function(n = integer(),
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 pstar = double(default = 0),
                 weight = double(default = 1),
                 len = integer()) {
    ind <- 0
    b <- 0
    while (b == 0) {
      x <- rhmm_binom(n = 1, init, prob, size, probTrans, len)
      ind <- ind + 1
      if (sum(x) > 0 | ind > 10000) b <- 1
    }
    returnType(double(1))
    return(x)
  }
)

#' @import nimble
#' @export
#' @rdname dJS
pstar_binom <- nimble::nimbleFunction(
  run = function(init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 len = integer()) {
    zeros <- rep(0,len)
    pstar <- 1 - dhmm_binom(zeros, init, prob, size, probTrans, len, 0)
    returnType(double(0))
    return(pstar)
  }
)

# -----------------------------------------------------------------------------
# Poisson observations
# -----------------------------------------------------------------------------

#' @import nimble
#' @export
#' @rdname dJS
dJS_pois <- nimble::nimbleFunction(
  run = function(x = double(1),    ## Observed capture (state) history
                 init = double(1),##
                 rate = double(2),
                 probTrans = double(3),
                 pstar = double(),
                 weight = double(default=1),
                 len = integer(default=0),
                 log = integer(default = 0)) {
    K <- length(x)
    du <- dhmm_pois(x, init, rate, probTrans, K, 1)
    logL <- weight*(du - log(pstar))
    returnType(double(0))
    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble
#' @export
#' @rdname dJS
rJS_pois <- nimble::nimbleFunction(
  run = function(n = integer(),
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3),
                 pstar = double(default = 0),
                 weight = double(default = 1),
                 len = integer()) {
    ind <- 0
    b <- 0
    while (b == 0) {
      x <- rhmm_pois(n = 1, init, rate, probTrans, len)
      ind <- ind + 1
      if (sum(x) > 0 | ind > 10000) b <- 1
    }
    returnType(double(1))
    return(x)
  }
)

#' @import nimble
#' @export
#' @rdname dJS
pstar_pois <- nimble::nimbleFunction(
  run = function(init = double(1),
                 rate = double(2),
                 probTrans = double(3),
                 len = integer()) {
    zeros <- rep(0,len)
    pstar <- 1 - dhmm_pois(zeros, init, rate, probTrans, len, 0)
    returnType(double(0))
    return(pstar)
  }
)

# -----------------------------------------------------------------------------
# Bernoulli/Gaussian mark addition
# -----------------------------------------------------------------------------

#' @import nimble
#' @export
#' @rdname dJS
dJS_mark_fast <- nimble::nimbleFunction(
  run = function(x = double(2),          # n_obs x K
                 xi = double(1),         # length K
                 alpha = double(2),      # K x J
                 phi = double(2),        # (K - 1) x J
                 Psi = double(3),        # J x J x (K - 1)
                 prob = double(2),       # K x J
                 pstar = double(0),
                 emit_band = double(3),  # n_obs x K x W
                 j_lo = double(2),       # n_obs x K
                 j_hi = double(2),       # n_obs x K
                 first_cap = double(1),  # length n_obs
                 last_cap = double(1),   # length n_obs
                 log = integer(0, default = 0)) {
    returnType(double(0))
    n_obs <- dim(x)[1]
    K     <- dim(x)[2]
    J     <- dim(alpha)[2]
    n_int <- dim(Psi)[3]

    if (pstar <= 0.0) {
      if (log) return(-Inf)
      return(0.0)
    }

    # 1. Precompute Q[r, j, t] = phi[t, r] * Psi[r, j, t] once per evaluation
    Q <- nimArray(0.0, dim = c(J, J, n_int))
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          for (j in 1:J) {
            Q[r, j, t] <- phi[t, r] * Psi[r, j, t]
          }
        }
      }
    }

    # 2. Shared pre-first-capture forward table u_act[1:K, 1:J]
    u_act <- nimMatrix(0.0, nrow = K, ncol = J)
    s_act <- nimNumeric(length = J, value = 0.0)
    for (j in 1:J) {
      u_act[1, j] <- xi[1] * alpha[1, j]
    }
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[r] <- (1.0 - prob[t, r]) * u_act[t, r]
        }
        for (j in 1:J) {
          acc <- 0.0
          for (r in 1:J) {
            acc <- acc + s_act[r] * Q[r, j, t]
          }
          u_act[t + 1, j] <- xi[t + 1] * alpha[t + 1, j] + acc
        }
      }
    }

    # 3. Shared post-last-capture backward table v_act[1:K, 1:J]
    v_act <- nimMatrix(1.0, nrow = K, ncol = J)
    tmp   <- nimNumeric(length = J, value = 0.0)
    if (K >= 2) {
      for (step in 1:(K - 1)) {
        t <- K - step
        for (j in 1:J) {
          tmp[j] <- (1.0 - prob[t + 1, j]) * v_act[t + 1, j]
        }
        for (r in 1:J) {
          acc <- 0.0
          for (j in 1:J) {
            acc <- acc + Q[r, j, t] * tmp[j]
          }
          v_act[t, r] <- (1.0 - phi[t, r]) + acc
        }
      }
    }

    # 4. Banded sparse forward pass over first_cap[i] .. last_cap[i]
    f_curr <- nimNumeric(length = J, value = 0.0)
    f_next <- nimNumeric(length = J, value = 0.0)
    logL   <- -n_obs * log(pstar)

    for (i in 1:n_obs) {
      fc    <- first_cap[i]
      lc    <- last_cap[i]
      r_lo  <- j_lo[i, fc]
      r_hi  <- j_hi[i, fc]
      sc    <- 0.0
      b_idx <- 1

      for (j in r_lo:r_hi) {
        val <- u_act[fc, j] * prob[fc, j] * emit_band[i, fc, b_idx]
        f_curr[j] <- val
        sc <- sc + val
        b_idx <- b_idx + 1
      }
      if (sc <= 0.0) {
        if (log) return(-Inf)
        return(0.0)
      }
      logL <- logL + log(sc)
      for (j in r_lo:r_hi) {
        f_curr[j] <- f_curr[j] / sc
      }

      if (lc > fc) {
        for (t in (fc + 1):lc) {
          if (x[i, t] == 1.0) {
            c_lo  <- j_lo[i, t]
            c_hi  <- j_hi[i, t]
            sc    <- 0.0
            b_idx <- 1
            for (j in c_lo:c_hi) {
              acc <- 0.0
              for (r in r_lo:r_hi) {
                acc <- acc + f_curr[r] * Q[r, j, t - 1]
              }
              val <- acc * prob[t, j] * emit_band[i, t, b_idx]
              f_next[j] <- val
              sc <- sc + val
              b_idx <- b_idx + 1
            }
            if (sc <= 0.0) {
              if (log) return(-Inf)
              return(0.0)
            }
            logL <- logL + log(sc)
            for (j in c_lo:c_hi) {
              f_curr[j] <- f_next[j] / sc
            }
            r_lo <- c_lo
            r_hi <- c_hi
          } else {
            sc <- 0.0
            for (j in 1:J) {
              acc <- 0.0
              for (r in r_lo:r_hi) {
                acc <- acc + f_curr[r] * Q[r, j, t - 1]
              }
              val <- acc * (1.0 - prob[t, j])
              f_next[j] <- val
              sc <- sc + val
            }
            if (sc <= 0.0) {
              if (log) return(-Inf)
              return(0.0)
            }
            logL <- logL + log(sc)
            for (j in 1:J) {
              f_curr[j] <- f_next[j] / sc
            }
            r_lo <- 1
            r_hi <- J
          }
        }
      }

      tail_prob <- 0.0
      for (j in r_lo:r_hi) {
        tail_prob <- tail_prob + f_curr[j] * v_act[lc, j]
      }
      if (tail_prob <= 0.0) {
        if (log) return(-Inf)
        return(0.0)
      }
      logL <- logL + log(tail_prob)
    }

    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble
#' @export
#' @rdname dJS
rJS_mark_fast <- nimble::nimbleFunction(
  run = function(n = integer(0),
                 xi = double(1),
                 alpha = double(2),
                 phi = double(2),
                 Psi = double(3),
                 prob = double(2),
                 pstar = double(0),
                 emit_band = double(3),
                 j_lo = double(2),
                 j_hi = double(2),
                 first_cap = double(1),
                 last_cap = double(1)) {
    returnType(double(2))
    out <- nimMatrix(0.0, nrow = length(first_cap), ncol = length(xi))
    return(out)
  }
)

#' @import nimble
#' @export
#' @rdname dJS
pstar_mark_fast <- nimble::nimbleFunction(
  run = function(xi = double(1),      # length K
                 alpha = double(2),   # K x J
                 phi = double(2),     # (K - 1) x J
                 Psi = double(3),     # J x J x (K - 1)
                 prob = double(2)) {  # K x J
    returnType(double(0))
    K <- length(xi)
    J <- dim(alpha)[2]

    u_act  <- nimNumeric(length = J, value = 0.0)
    s_act  <- nimNumeric(length = J, value = 0.0)
    u_next <- nimNumeric(length = J, value = 0.0)

    for (j in 1:J) {
      u_act[j] <- xi[1] * alpha[1, j]
    }

    u_dead <- 0.0
    if (K >= 2) {
      for (t in 1:(K - 1)) {
        for (r in 1:J) {
          s_act[r] <- (1.0 - prob[t, r]) * u_act[r]
          u_dead   <- u_dead + s_act[r] * (1.0 - phi[t, r])
        }
        for (j in 1:J) {
          acc <- 0.0
          for (r in 1:J) {
            acc <- acc + s_act[r] * phi[t, r] * Psi[r, j, t]
          }
          u_next[j] <- xi[t + 1] * alpha[t + 1, j] + acc
        }
        for (j in 1:J) {
          u_act[j] <- u_next[j]
        }
      }
    }

    sum_xi <- sum(xi)
    p_zero <- (1.0 - sum_xi) + u_dead
    for (j in 1:J) {
      p_zero <- p_zero + (1.0 - prob[K, j]) * u_act[j]
    }
    return(1.0 - p_zero)
  }
)

