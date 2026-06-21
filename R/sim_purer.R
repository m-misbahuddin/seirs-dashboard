# R/sim_purer.R
# ---------------------------------------------------------------------------
# Pure base-R reimplementation of the two-stratum SEIRS Euler step.
#
# WHY: the Shiny app must run on hosts without a C toolchain (shinyapps.io),
# but `pomp` compiles C snippets at runtime. This module reproduces the SAME
# stochastic process in base R (no pomp, no compiler) so the live "Explore"
# tab can simulate trajectories instantly. It is validated against pomp's C
# output (distributional agreement) in R/validate_purer.R.
#
# Mirrors R/model.R exactly: gamma white-noise force of infection, binomial
# S->E->I->R->S transitions with waning, Negative-Binomial reporting.
# ---------------------------------------------------------------------------

# Gamma white-noise increment over dt: mean dt, variance sigmaSE^2 * dt.
# (matches pomp's rgammawn; sigma -> 0 gives the deterministic increment dt.)
rgammawn_r <- function(sigma, dt) {
  if (sigma <= 0) return(dt)
  rgamma(1, shape = dt / sigma^2, scale = sigma^2)
}

# Initial compartments from fractional *_init parameters (same nested scaling
# as R/model.R's rinit).
seirs_init_r <- function(p) {
  # Direct fractions of N (matches R/model.R rinit).
  S_B  <- round(p[["S_B_init"]]  * p[["N_B"]])
  E_B  <- round(p[["E_B_init"]]  * p[["N_B"]])
  I_B  <- round(p[["I_B_init"]]  * p[["N_B"]])
  R_B  <- p[["N_B"]] - S_B - E_B - I_B
  S_NB <- round(p[["S_NB_init"]] * p[["N_NB"]])
  E_NB <- round(p[["E_NB_init"]] * p[["N_NB"]])
  I_NB <- round(p[["I_NB_init"]] * p[["N_NB"]])
  R_NB <- p[["N_NB"]] - S_NB - E_NB - I_NB
  c(S_B = S_B, E_B = E_B, I_B = I_B, R_B = R_B,
    S_NB = S_NB, E_NB = E_NB, I_NB = I_NB, R_NB = R_NB)
}

# Simulate one trajectory. `params` is a named vector like default_params.
# Returns a data.frame: time, the 8 compartments, and (if observe) cases_*.
seirs_simulate_r <- function(params, n_days = 200, dt = 0.1,
                             observe = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  p <- as.list(params)
  st <- seirs_init_r(p)
  Ntot <- p[["N_B"]] + p[["N_NB"]]
  nsub <- round(1 / dt)
  out <- matrix(NA_real_, n_days, 8, dimnames = list(NULL, names(st)))
  inc_B <- inc_NB <- numeric(n_days)            # new cases (E->I) per day

  tprob <- function(rate) 1 - exp(-rate * dt)   # per-substep transition prob

  for (day in seq_len(n_days)) {
    nc_B <- 0; nc_NB <- 0                        # daily incidence accumulators
    for (k in seq_len(nsub)) {
      dW_B  <- rgammawn_r(p[["sigmaSE_B"]],  dt)
      dW_NB <- rgammawn_r(p[["sigmaSE_NB"]], dt)
      Itot  <- st[["I_B"]] + st[["I_NB"]]
      foi_B  <- p[["Beta_B"]]  * Itot / Ntot * dW_B  / dt
      foi_NB <- p[["Beta_NB"]] * Itot / Ntot * dW_NB / dt

      dSE_B  <- rbinom(1, st[["S_B"]],  tprob(foi_B))
      dSE_NB <- rbinom(1, st[["S_NB"]], tprob(foi_NB))
      dEI_B  <- rbinom(1, st[["E_B"]],  tprob(p[["sigma"]]))
      dEI_NB <- rbinom(1, st[["E_NB"]], tprob(p[["sigma"]]))
      dIR_B  <- rbinom(1, st[["I_B"]],  tprob(p[["gamma"]]))
      dIR_NB <- rbinom(1, st[["I_NB"]], tprob(p[["gamma"]]))
      dRS_B  <- rbinom(1, st[["R_B"]],  tprob(p[["xi"]]))
      dRS_NB <- rbinom(1, st[["R_NB"]], tprob(p[["xi"]]))

      st[["S_B"]]  <- st[["S_B"]]  + dRS_B  - dSE_B
      st[["E_B"]]  <- st[["E_B"]]  + dSE_B  - dEI_B
      st[["I_B"]]  <- st[["I_B"]]  + dEI_B  - dIR_B
      st[["R_B"]]  <- st[["R_B"]]  + dIR_B  - dRS_B
      st[["S_NB"]] <- st[["S_NB"]] + dRS_NB - dSE_NB
      st[["E_NB"]] <- st[["E_NB"]] + dSE_NB - dEI_NB
      st[["I_NB"]] <- st[["I_NB"]] + dEI_NB - dIR_NB
      st[["R_NB"]] <- st[["R_NB"]] + dIR_NB - dRS_NB
      nc_B <- nc_B + dEI_B; nc_NB <- nc_NB + dEI_NB
    }
    out[day, ] <- st
    inc_B[day] <- nc_B; inc_NB[day] <- nc_NB
  }

  df <- data.frame(time = seq_len(n_days), out, check.names = FALSE)
  if (observe) {
    # reported cases ~ NegBin on reported incidence (rho * new cases)
    df$cases_B  <- rnbinom(n_days, size = p[["theta"]], mu = p[["rho"]] * inc_B)
    df$cases_NB <- rnbinom(n_days, size = p[["theta"]], mu = p[["rho"]] * inc_NB)
  }
  df
}

# Convenience: many trajectories -> long data.frame with a .rep id (for the
# app's envelope/ribbon plots).
seirs_replicate_r <- function(params, n_days = 200, nsim = 50, dt = 0.1,
                              observe = TRUE) {
  do.call(rbind, lapply(seq_len(nsim), function(i) {
    d <- seirs_simulate_r(params, n_days, dt, observe)
    d$.rep <- i
    d
  }))
}
