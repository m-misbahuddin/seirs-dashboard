# R/model.R
# ---------------------------------------------------------------------------
# Two-subpopulation stochastic SEIRS model, assembled with `pomp`.
#
# Strata: _B  (Black, non-Hispanic)   and   _NB (other races).
# Transmission is coupled across strata via a shared force of infection
#   (I_B + I_NB) / (N_B + N_NB).
#
# This file provides reusable building blocks (no top-level side effects):
#   - C snippets for the process / init / measurement / transformation models
#   - default_params : a named parameter vector
#   - param_ranges   : LHS search ranges, defined BY NAME (order can't drift)
#   - build_seirs_pomp(data, params) : returns a `pomp` object for any dataset
#
# Source this file, then call build_seirs_pomp() on synthetic, public (CRDT),
# or (privately) real incidence data with columns: time, cases_B, cases_NB.
# ---------------------------------------------------------------------------

library(pomp)
library(tibble)

# Where pomp writes the compiled C snippets (created relative to the wd).
options(pomp_cdir = "./tmp")

# --- Process model: Euler-binomial SEIRS step, per stratum ------------------
# Gamma white noise (sigmaSE_*) injects extra-demographic stochasticity into
# the force of infection; xi returns R -> S (waning immunity).
seir_step <- Csnippet("
  double dW_B  = rgammawn(sigmaSE_B,  dt);
  double dW_NB = rgammawn(sigmaSE_NB, dt);

  // S -> E (shared force of infection across strata)
  double foi_B  = Beta_B  * (I_B + I_NB) / (N_B + N_NB) * dW_B  / dt;
  double foi_NB = Beta_NB * (I_B + I_NB) / (N_B + N_NB) * dW_NB / dt;
  double dN_SE_B  = rbinom(S_B,  1 - exp(-foi_B  * dt));
  double dN_SE_NB = rbinom(S_NB, 1 - exp(-foi_NB * dt));

  // E -> I
  double dN_EI_B  = rbinom(E_B,  1 - exp(-sigma * dt));
  double dN_EI_NB = rbinom(E_NB, 1 - exp(-sigma * dt));

  // I -> R
  double dN_IR_B  = rbinom(I_B,  1 - exp(-gamma * dt));
  double dN_IR_NB = rbinom(I_NB, 1 - exp(-gamma * dt));

  // R -> S (waning immunity)
  double dN_RS_B  = rbinom(R_B,  1 - exp(-xi * dt));
  double dN_RS_NB = rbinom(R_NB, 1 - exp(-xi * dt));

  S_B  += dN_RS_B  - dN_SE_B;
  E_B  += dN_SE_B  - dN_EI_B;
  I_B  += dN_EI_B  - dN_IR_B;
  R_B  += dN_IR_B  - dN_RS_B;
  S_NB += dN_RS_NB - dN_SE_NB;
  E_NB += dN_SE_NB - dN_EI_NB;
  I_NB += dN_EI_NB - dN_IR_NB;
  R_NB += dN_IR_NB - dN_RS_NB;

  // Accumulate new cases (E->I incidence) since the last observation. These
  // accumulators are zeroed at each observation (accumvars), so they hold the
  // incidence over the observation interval -- whether daily (synthetic) or
  // weekly (CRDT). This is the reported-incidence observation model.
  ncase_B  += dN_EI_B;
  ncase_NB += dN_EI_NB;
")

# --- Initial state: fractional *_init parameters scaled by stratum pop ------
seir_rinit <- Csnippet("
  // Direct fractions of N (not nested), so the initial infectious prevalence
  // I_*_init can be set to a realistic level independently of S; R is the
  // remainder. The old nested form capped I(0) at a tiny value, which forced
  // MIF2 to absurd Beta on large populations.
  S_B  = (int) round(S_B_init  * N_B);
  E_B  = (int) round(E_B_init  * N_B);
  I_B  = (int) round(I_B_init  * N_B);
  R_B  = N_B - S_B - E_B - I_B;
  S_NB = (int) round(S_NB_init * N_NB);
  E_NB = (int) round(E_NB_init * N_NB);
  I_NB = (int) round(I_NB_init * N_NB);
  R_NB = N_NB - S_NB - E_NB - I_NB;
  ncase_B = 0; ncase_NB = 0;
")

# --- Observation model: Negative Binomial (overdispersed counts) ------------
seir_rmeasure <- Csnippet("
  cases_B  = rnbinom_mu(theta, rho * ncase_B);
  cases_NB = rnbinom_mu(theta, rho * ncase_NB);
")

seir_dmeasure <- Csnippet("
  // Accumulate on the log scale, skipping missing (NA) observations so they
  // contribute no likelihood -- this is the correct native handling of gaps
  // (the realistic synthetic regime and the real CRDT data both have NAs).
  lik = 0;
  if (!ISNA(cases_B))  lik += dnbinom_mu(cases_B,  theta, rho * ncase_B  + 1e-6, 1);
  if (!ISNA(cases_NB)) lik += dnbinom_mu(cases_NB, theta, rho * ncase_NB + 1e-6, 1);
  if (!isfinite(lik)) lik = -1e3;          // rare numerical safety net
  if (!give_log) lik = exp(lik);
")

# --- Parameter transformations (estimate on an unconstrained scale) ---------
# log on rates/dispersion, logit on probabilities/fractions.
seir_untrans <- Csnippet("
  T_Beta_B    = log(Beta_B);    T_Beta_NB   = log(Beta_NB);
  T_sigma     = log(sigma);     T_gamma     = log(gamma);     T_xi = log(xi);
  T_sigmaSE_B = log(sigmaSE_B); T_sigmaSE_NB= log(sigmaSE_NB);
  T_rho       = logit(rho);     T_theta     = log(theta);
  T_S_B_init  = logit(S_B_init);  T_E_B_init  = logit(E_B_init);  T_I_B_init  = logit(I_B_init);
  T_S_NB_init = logit(S_NB_init); T_E_NB_init = logit(E_NB_init); T_I_NB_init = logit(I_NB_init);
")

seir_trans <- Csnippet("
  Beta_B    = exp(T_Beta_B);    Beta_NB    = exp(T_Beta_NB);
  sigma     = exp(T_sigma);     gamma      = exp(T_gamma);     xi = exp(T_xi);
  sigmaSE_B = exp(T_sigmaSE_B); sigmaSE_NB = exp(T_sigmaSE_NB);
  rho       = expit(T_rho);     theta      = exp(T_theta);
  S_B_init  = expit(T_S_B_init);  E_B_init  = expit(T_E_B_init);  I_B_init  = expit(T_I_B_init);
  S_NB_init = expit(T_S_NB_init); E_NB_init = expit(T_E_NB_init); I_NB_init = expit(T_I_NB_init);
")

# --- Names, defaults, and LHS ranges ----------------------------------------
# Population denominators (fixed, not estimated). Override per dataset.
N_B_default  <- 90360     # Black, non-Hispanic
N_NB_default <- 801605    # other races  (total population 891,695)

seir_statenames <- c("S_B", "E_B", "I_B", "R_B", "S_NB", "E_NB", "I_NB", "R_NB",
                     "ncase_B", "ncase_NB")
seir_paramnames <- c("Beta_B", "Beta_NB", "sigma", "sigmaSE_B", "sigmaSE_NB",
                     "gamma", "xi", "rho", "theta", "N_B", "N_NB",
                     "S_B_init", "E_B_init", "I_B_init",
                     "S_NB_init", "E_NB_init", "I_NB_init")

default_params <- c(
  Beta_B = 0.213, Beta_NB = 0.213,
  sigma = 0.5, gamma = 0.2, xi = 0.01,
  rho = 1e-4, theta = 0.5,
  sigmaSE_B = 0.02, sigmaSE_NB = 0.02,
  N_B = N_B_default, N_NB = N_NB_default,
  S_B_init = 0.997, E_B_init = 0.001, I_B_init = 0.001,
  S_NB_init = 0.997, E_NB_init = 0.001, I_NB_init = 0.001
)

# LHS search ranges, defined BY NAME so the sampler can never index the wrong
# column (the old positional 15x2 matrix was a silent-bug hazard).
param_ranges <- tibble::tribble(
  ~param,        ~min,     ~max,
  "Beta_B",      0.1,      3,
  "Beta_NB",     0.001,    3,
  "sigma",       0.01,     5,
  "sigmaSE_B",   0.01,     2,
  "sigmaSE_NB",  1e-6,     2,
  "gamma",       0.05,     0.4,
  "xi",          0.05,     0.1,
  "rho",         0.7,      1.0,
  "theta",       5,        20,
  "S_B_init",    0.1,      0.999,
  "E_B_init",    1e-4,     0.1,
  "I_B_init",    1e-4,     0.1,
  "S_NB_init",   0.1,      0.999,
  "E_NB_init",   1e-4,     0.1,
  "I_NB_init",   1e-4,     0.1
)

# --- Model builder ----------------------------------------------------------
# `data` must be a data.frame with columns: time, cases_B, cases_NB.
# `params` defaults to default_params; pass a modified vector to set the
# population sizes (N_B/N_NB) or true values for synthetic data.
build_seirs_pomp <- function(data, params = default_params, t0 = 0) {
  stopifnot(all(c("time", "cases_B", "cases_NB") %in% names(data)))
  pomp(
    data      = data[, c("time", "cases_B", "cases_NB")],
    times     = "time",
    t0        = t0,
    rprocess  = euler(seir_step, delta.t = 1 / 10),
    rinit     = seir_rinit,
    rmeasure  = seir_rmeasure,
    dmeasure  = seir_dmeasure,
    partrans  = parameter_trans(toEst = seir_untrans, fromEst = seir_trans),
    accumvars = c("ncase_B", "ncase_NB"),   # zeroed each observation -> incidence
    statenames = seir_statenames,
    paramnames = seir_paramnames,
    params     = params
  )
}
