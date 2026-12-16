# #' @importFrom utils browseURL
# #' @export
# find_examples <- function(x="dipper", open=TRUE){
#   if(x=="dipper"){
#     ddd <- system.file("examples","dipper_js", package="nimbleJSextras")
#   } else if(x=="honu"){
#     ddd <- system.file("examples","honu_js", package="nimbleJSextras")
#   }
#   if(open){
#     utils::browseURL(ddd)
#   } else{
#       return(ddd)
#     }
# }

###
### R/nimble_types.R
###
#' @title Simulation output object
#' @field ch A matrix of observed states for the simulated data (included all zero capture histories as well)
#' @field true_states A matrix of true states for the simulated data
#' @field observed An indicator vector that shows which individuals were actually captured.
#' @import nimble
#' @export
sim_js_list <- nimbleList(
  ch = double(2),
  true_states = double(2),
  observed = integer(1)
)

###
### General packages to import
###
#' @import methods
#' @importFrom stats dbinom dpois rbinom rpois
NULL

###
### This registers all distributions when the package is loaded.
###
.onAttach <- function(libname, pkgname) {

  requireNamespace("nimble")

  packageStartupMessage("Loading nimbleJSextras...\nRegistering multiple Jolly-Seber related distributions.\n")

  # Register the distributions explicitly for two reasons:
  # 1. Avoid message to user about automatic registrations upon first use in a nimbleModel
  # 2. Establish default len = 0 via reparameterization mechanism.

  suppressMessages({

    # -------------------------------------------------------------------------
    # Standard HMM Distributions
    # -------------------------------------------------------------------------
    nimble::registerDistributions(list(
      dhmm_binom = list(
        BUGSdist = "dhmm_binom(init, prob, size, probTrans, len)",
        Rdist    = "dhmm_binom(init, prob, size, probTrans, len)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "init = double(1)",
          "prob = double(2)",
          "size = double(1)",
          "probTrans = double(3)",
          "len = integer(0)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dhmm_pois = list(
        BUGSdist = "dhmm_pois(init, rate, probTrans, len)",
        Rdist    = "dhmm_pois(init, rate, probTrans, len)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "init = double(1)",
          "rate = double(2)",
          "probTrans = double(3)",
          "len = integer(0)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    # -------------------------------------------------------------------------
    # Jolly-Seber Marginal Likelihood Distributions
    # -------------------------------------------------------------------------
    nimble::registerDistributions(list(
      dJS_ms = list(
        BUGSdist = "dJS_ms(init, probObs, probTrans, pstar, weight, len)",
        Rdist    = "dJS_ms(init, probObs, probTrans, pstar, weight, len)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "init = double(1)",
          "probObs = double(3)",
          "probTrans = double(3)",
          "pstar = double(0)",
          "weight = double(0)",
          "len = integer(0)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJS_binom = list(
        BUGSdist = "dJS_binom(init, prob, size, probTrans, pstar, weight, len)",
        Rdist    = "dJS_binom(init, prob, size, probTrans, pstar, weight, len)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "init = double(1)",
          "prob = double(2)",
          "size = double(1)",
          "probTrans = double(3)",
          "pstar = double(0)",
          "weight = double(0)",
          "len = integer(0)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJS_pois = list(
        BUGSdist = "dJS_pois(init, rate, probTrans, pstar, weight, len)",
        Rdist    = "dJS_pois(init, rate, probTrans, pstar, weight, len)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "init = double(1)",
          "rate = double(2)",
          "probTrans = double(3)",
          "pstar = double(0)",
          "weight = double(0)",
          "len = integer(0)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJS_mark_fast = list(
        BUGSdist = "dJS_mark_fast(xi, alpha, phi, Psi, prob, pstar, emit_band, j_lo, j_hi, first_cap, last_cap)",
        Rdist    = "dJS_mark_fast(xi, alpha, phi, Psi, prob, pstar, emit_band, j_lo, j_hi, first_cap, last_cap)",
        types    = c(
          "value = double(2)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "prob = double(2)",
          "pstar = double(0)",
          "emit_band = double(3)",
          "j_lo = double(2)",
          "j_hi = double(2)",
          "first_cap = double(1)",
          "last_cap = double(1)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    # -------------------------------------------------------------------------
    # Observed Conditional State Distributions (dJSCond_*)
    # -------------------------------------------------------------------------
    nimble::registerDistributions(list(
      dJSCond_ms = list(
        BUGSdist = "dJSCond_ms(obs, init, probObs, probTrans)",
        Rdist    = "dJSCond_ms(obs, init, probObs, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "obs = double(1)",
          "init = double(1)",
          "probObs = double(3)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSCond_binom = list(
        BUGSdist = "dJSCond_binom(obs, init, prob, size, probTrans)",
        Rdist    = "dJSCond_binom(obs, init, prob, size, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "obs = double(1)",
          "init = double(1)",
          "prob = double(2)",
          "size = double(1)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSCond_pois = list(
        BUGSdist = "dJSCond_pois(obs, init, rate, probTrans)",
        Rdist    = "dJSCond_pois(obs, init, rate, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(1)",
          "obs = double(1)",
          "init = double(1)",
          "rate = double(2)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSCond_mark_fast = list(
        BUGSdist = "dJSCond_mark_fast(obs, xi, alpha, phi, Psi, prob, emit_band, j_lo, j_hi, first_cap, last_cap)",
        Rdist    = "dJSCond_mark_fast(obs, xi, alpha, phi, Psi, prob, emit_band, j_lo, j_hi, first_cap, last_cap)",
        types    = c(
          "value = double(2)",
          "obs = double(2)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "prob = double(2)",
          "emit_band = double(3)",
          "j_lo = double(2)",
          "j_hi = double(2)",
          "first_cap = double(1)",
          "last_cap = double(1)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    # -------------------------------------------------------------------------
    # Unobserved Abundance State Distributions (dJSUndet_*)
    # -------------------------------------------------------------------------
    nimble::registerDistributions(list(
      dJSUndet_ms = list(
        BUGSdist = "dJSUndet_ms(Nu, init, probObs, probTrans)",
        Rdist    = "dJSUndet_ms(Nu, init, probObs, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(2)",
          "Nu = double(0)",
          "init = double(1)",
          "probObs = double(3)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSUndet_binom = list(
        BUGSdist = "dJSUndet_binom(Nu, init, prob, size, probTrans)",
        Rdist    = "dJSUndet_binom(Nu, init, prob, size, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(2)",
          "Nu = double(0)",
          "init = double(1)",
          "prob = double(2)",
          "size = double(1)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSUndet_pois = list(
        BUGSdist = "dJSUndet_pois(Nu, init, rate, probTrans)",
        Rdist    = "dJSUndet_pois(Nu, init, rate, probTrans)",
        discrete = TRUE,
        types    = c(
          "value = double(2)",
          "Nu = double(0)",
          "init = double(1)",
          "rate = double(2)",
          "probTrans = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSUndet_mark_fast = list(
        BUGSdist = "dJSUndet_mark_fast(Nu, xi, alpha, phi, Psi, prob)",
        Rdist    = "dJSUndet_mark_fast(Nu, xi, alpha, phi, Psi, prob)",
        types    = c(
          "value = double(2)",
          "Nu = double(0)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "prob = double(2)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJS_ms_fast = list(
        BUGSdist = "dJS_ms_fast(xi, alpha, phi, Psi, probObs, pstar, weight, first_cap, last_cap)",
        Rdist    = "dJS_ms_fast(xi, alpha, phi, Psi, probObs, pstar, weight, first_cap, last_cap)",
        types    = c(
          "value = double(2)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "probObs = double(3)",
          "pstar = double(0)",
          "weight = double(1)",
          "first_cap = double(1)",
          "last_cap = double(1)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSCond_ms_fast = list(
        BUGSdist = "dJSCond_ms_fast(obs, weight, xi, alpha, phi, Psi, probObs, first_cap, last_cap)",
        Rdist    = "dJSCond_ms_fast(obs, weight, xi, alpha, phi, Psi, probObs, first_cap, last_cap)",
        types    = c(
          "value = double(2)",
          "obs = double(2)",
          "weight = double(1)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "probObs = double(3)",
          "first_cap = double(1)",
          "last_cap = double(1)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

    nimble::registerDistributions(list(
      dJSUndet_ms_fast = list(
        BUGSdist = "dJSUndet_ms_fast(Nu, xi, alpha, phi, Psi, probObs)",
        Rdist    = "dJSUndet_ms_fast(Nu, xi, alpha, phi, Psi, probObs)",
        types    = c(
          "value = double(2)",
          "Nu = double(0)",
          "xi = double(1)",
          "alpha = double(2)",
          "phi = double(2)",
          "Psi = double(3)",
          "probObs = double(3)"
        ),
        mixedSizes = TRUE,
        pqAvail    = FALSE
      )
    ), verbose = FALSE)

  })

}
