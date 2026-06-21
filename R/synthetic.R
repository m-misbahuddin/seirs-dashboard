# R/synthetic.R
# ---------------------------------------------------------------------------
# Synthetic-data generation for the method-validation track.
#
# We pick KNOWN "true" parameters, simulate two-stratum incidence from the
# SEIRS model, then (elsewhere) refit and check the pipeline recovers them.
# This validates the *estimator* (simulation study), and is fully shareable
# because no real data is involved.
#
# Two regimes are produced from the SAME truth:
#   - ideal      : complete, densely observed series  -> tight recovery
#   - realistic  : missing-value fraction injected (mirrors the >50%-missing,
#                  low-minority-count hospital data)  -> wider CIs
# pomp's dmeasure treats NA observations as no-likelihood, so missing points
# need no imputation.
# ---------------------------------------------------------------------------

library(pomp)
library(dplyr)

source("R/model.R")

# True parameters for the synthetic world. Beta differs across strata so the
# recovery has something non-trivial (and stratum-specific) to find.
true_params <- c(
  Beta_B = 0.45, Beta_NB = 0.35,
  sigma = 0.5, gamma = 0.2, xi = 0.02,
  rho = 0.5, theta = 10,
  sigmaSE_B = 0.05, sigmaSE_NB = 0.05,
  N_B = 90360, N_NB = 801605,
  # direct fractions of N (S + E + I < 1; R is the remainder)
  S_B_init = 0.98, E_B_init = 0.001, I_B_init = 0.001,
  S_NB_init = 0.98, E_NB_init = 0.001, I_NB_init = 0.001
)

# A modelling skeleton: times with placeholder (NA) observations, so a pomp
# object can be built and then simulated from.
make_skeleton <- function(n_days) {
  data.frame(time = seq_len(n_days),
             cases_B = NA_real_, cases_NB = NA_real_)
}

# Generate one synthetic observed dataset from `params`.
# Returns a data.frame: time, cases_B, cases_NB.
generate_synthetic <- function(params = true_params, n_days = 200, seed = 1) {
  set.seed(seed)
  model <- build_seirs_pomp(make_skeleton(n_days), params = params)
  sim <- simulate(model, nsim = 1, format = "data.frame",
                  include.data = FALSE)
  sim[, c("time", "cases_B", "cases_NB")]
}

# Degrade a complete dataset into a realistic-sparse one by setting a fraction
# of observations to NA, independently per stratum (partial reporting).
degrade <- function(data, missing_frac = 0.45, seed = 2) {
  set.seed(seed)
  out <- data
  n <- nrow(out)
  out$cases_B[sample(n, floor(missing_frac * n))]  <- NA
  out$cases_NB[sample(n, floor(missing_frac * n))] <- NA
  out
}
