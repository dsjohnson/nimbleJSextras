#' @title Simulate Multistate Jolly-Seber Capture-Recapture Data
#' @param N Superpopulation size
#' @param xi Vector of entry probabilities, not necessarily normalized (length = K).
#' @param alpha A matrix of initial state assignment probabilities upon entry (dim = J x K),
#'   where J is the number of active states.
#' @param phi A J x (K - 1) matrix of survival probabilities for each of the J alive states.
#' @param psi A J x J x (K - 1) array where psi[, , t] is the transition probability matrix
#'   between the J alive states from occasion t to t + 1.
#' @param p A J x O x K array where p[i, j, t] is the probability of recording observation j
#'   (1..O) when an individual in active state i is captured on occasion t.
#' @import nimble
#' @include zzz.R
#' @export
simulate_multistate_js <- nimbleFunction(
  run = function(N = integer(0),
                 xi = double(1),     # K vector
                 alpha = double(2),  # J x K
                 phi = double(2),    # J x (K - 1)
                 psi = double(3),    # J x J x (K - 1)
                 p = double(3)) {    # J x O x K
    returnType(sim_js_list())
    n_active <- dim(p)[1]
    n_states <- n_active + 2
    O <- dim(p)[2]
    K <- dim(p)[3]

    z <- matrix(1, N, K)
    x <- matrix(0, N, K)
    observed <- integer(N)

    # Conditional entry probabilities
    xi_tilde <- numeric(K)
    for (t in 1:(K - 1)) {
      denom <- sum(xi[t:K])
      if (denom > 0) {
        xi_tilde[t] <- xi[t] / denom
      } else {
        xi_tilde[t] <- 0
      }
    }
    if (xi[K] > 0) {
      xi_tilde[K] <- 1
    } else {
      xi_tilde[K] <- 0
    }

    # Initial state probabilities: state 1 = pre-entry, 2:(n_states-1) = active, n_states = dead/exited
    pi <- numeric(n_states)
    pi[1] <- 1 - xi_tilde[1]
    pi[2:(n_states - 1)] <- xi_tilde[1] * alpha[1:n_active, 1]
    pi[n_states] <- 0

    # Transition probability array G: (n_states) x (n_states) x (K - 1)
    G <- array(0.0, dim = c(n_states, n_states, K - 1))
    for (t in 1:(K - 1)) {
      G[1, 1, t] <- 1 - xi_tilde[t + 1]
      for (l in 2:(n_states - 1)) {
        G[1, l, t] <- xi_tilde[t + 1] * alpha[l - 1, t + 1]
        G[l, 2:(n_states - 1), t] <- phi[l - 1, t] * psi[l - 1, 1:n_active, t]
        G[l, n_states, t] <- 1 - phi[l - 1, t]
      }
      G[n_states, n_states, t] <- 1
    }

    # Simulate states and capture histories
    for (i in 1:N) {
      z[i, 1] <- rcat(1, pi)
      if ((z[i, 1] > 1) & (z[i, 1] < n_states)) {
        x[i, 1] <- rcat(1, p[z[i, 1] - 1, 1:O, 1])
      } else {
        x[i, 1] <- 0
      }
      if (x[i, 1] > 0) observed[i] <- 1

      for (t in 2:K) {
        z[i, t] <- rcat(1, G[z[i, t - 1], 1:n_states, t - 1])
        if ((z[i, t] > 1) & (z[i, t] < n_states)) {
          x[i, t] <- rcat(1, p[z[i, t] - 1, 1:O, t])
        } else {
          x[i, t] <- 0
        }
        if ((observed[i] == 1) | (x[i, t] > 0)) observed[i] <- 1
      }
    }

    out <- sim_js_list$new()
    out$ch <- x
    out$true_states <- z
    out$observed <- observed

    return(out)
  }
)
