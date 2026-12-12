#' Hidden Markov Model Distributions for Binomial and Poisson Capture Histories
#'
#' Density and random generation functions for Hidden Markov Model (HMM)
#' distributions with binomial or Poisson observation distributions.
#'
#' @name dhmm_js
#' @aliases dhmm_binom rhmm_binom dhmm_pois rhmm_pois
#'
#' @param x Numeric vector of observed counts or capture status for an
#'   individual across time (length \code{K}).
#' @param n Integer number of random draws, each returning a vector of length
#'   \code{len}. Currently only \code{n = 1} is supported.
#' @param init Numeric vector of initial state probabilities at occasion
#'   \code{t = 1} of length \code{J + 2} (where \code{J} is the number of
#'   intermediate active states, plus 1 pre-entry state and 1 post-exit state).
#' @param prob A \code{K x J} matrix of detection probabilities for each active
#'   state \code{1, ..., J} at occasion \code{t}.
#' @param rate A \code{K x J} matrix of Poisson detection rates for each active
#'   state \code{1, ..., J} at occasion \code{t}.
#' @param size Numeric vector of length \code{K} giving the number of trials
#'   (secondary occasions) for the binomial observation at each occasion.
#' @param probTrans Time-dependent 3D array of state transition probabilities of
#'   dimensions \code{(J + 2) x (J + 2) x (K - 1)} (or \code{K}), where
#'   \code{probTrans[r, s, t]} is the probability of transitioning from state
#'   \code{r} at occasion \code{t} to state \code{s} at occasion \code{t + 1}.
#' @param len Integer length of sequence \code{x} (\code{K}).
#' @param log Integer/logical; if \code{1} (\code{TRUE}), log-density is returned.
#'
#' @return
#' For \code{dhmm_*}, a numeric scalar giving the likelihood (or log-likelihood
#' when \code{log = 1}). For \code{rhmm_*}, a numeric vector of simulated
#' observations of length \code{len}.
#'
#' @import nimble
#' @importFrom stats dbinom
#' @export
#' @rdname dhmm_js
dhmm_binom <- nimbleFunction(
  run = function(x = double(1),          ## Observed capture (state) history
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 len = integer(0, default = 0),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    logL <- 0.0
    K <- length(x)
    n_states <- length(init)

    alpha <- nimNumeric(value = 0.0, length = n_states)
    for (k in 1:n_states) {
      alpha[k] <- init[k]
    }
    Pdiag <- nimNumeric(value = 0.0, length = n_states)

    for (t in 1:K) {
      xt <- x[t]
      Rt <- size[t]
      for (k in 1:n_states) {
        if (k == 1 | k == n_states) {
          Pdiag[k] <- dbinom(xt, Rt, 0.0, log = FALSE)
        } else {
          Pdiag[k] <- dbinom(xt, Rt, prob[t, k - 1], log = FALSE)
        }
      }

      alphaP <- alpha * Pdiag
      sum_alphaP <- sum(alphaP)

      if (sum_alphaP <= 0.0) {
        if (log) return(-Inf)
        return(0.0)
      }

      logL <- logL + log(sum_alphaP)
      if (t < K) {
        alpha <- ((alphaP %*% probTrans[, , t]) / sum_alphaP)[1, ]
      }
    }

    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble
#' @export
#' @rdname dhmm_js
rhmm_binom <- nimbleFunction(
  run = function(n = integer(),
                 init = double(1),
                 prob = double(2),
                 size = double(1),
                 probTrans = double(3),
                 len = integer(0, default=0)
  ) {
    returnType(double(1))
    x <- numeric(len)
    n_states <- length(init)
    state <- rcat(1,init)
    for(t in 1:len){
      if(state==1 | state==n_states){
        p <- 0
      } else{
        p <- prob[t,state-1]
      }
      x[t] <- rbinom(1,size[t],p)
      if(t<len) state <- rcat(1,probTrans[state,,t])
    }
    return(x)
  }
)

# -----------------------------------------------------------------------------
# Poisson emission HMM distribution
# -----------------------------------------------------------------------------

#' @import nimble
#' @importFrom stats dpois
#' @export
#' @rdname dhmm_js
dhmm_pois <- nimbleFunction(
  run = function(x = double(1),          ## Observed capture (state) history
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3),
                 len = integer(0, default = 0),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    logL <- 0.0
    K <- length(x)
    J <- dim(rate)[2]
    n_states <- J + 2

    alpha <- nimNumeric(value = 0.0, length = n_states)
    for (k in 1:n_states) {
      alpha[k] <- init[k]
    }
    lambda <- nimNumeric(value = 0.0, length = n_states)

    for (t in 1:K) {
      lambda[2:(J + 1)] <- rate[t, ]
      Pdiag <- dpois(x[t], lambda, log = FALSE)
      Zpi <- Pdiag * alpha
      sumZpi <- sum(Zpi)

      if (sumZpi <= 0.0) {
        if (log) return(-Inf)
        return(0.0)
      }

      logL <- logL + log(sumZpi)
      if (t < K) {
        alpha <- ((Zpi %*% probTrans[, , t]) / sumZpi)[1, ]
      }
    }

    if (log) return(logL)
    return(exp(logL))
  }
)

#' @import nimble
#' @export
#' @rdname dhmm_js
rhmm_pois <- nimbleFunction(
  run = function(n = integer(),
                 init = double(1),
                 rate = double(2),
                 probTrans = double(3),
                 len = integer(0, default=0)
  ) {
    returnType(double(1))
    x <- numeric(len)
    n_states <- length(init)
    state <- rcat(1,init)
    for(t in 1:len){
      if(state==1 | state==n_states){
        lambda <- 0
      } else{
        lambda <- rate[t,state-1]
      }
      x[t] <- rpois(1,lambda)
      if(t<len) state <- rcat(1,probTrans[state,,t])
    }
    return(x)
  }
)
