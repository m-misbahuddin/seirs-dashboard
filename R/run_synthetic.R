# R/run_synthetic.R
# ---------------------------------------------------------------------------
# Method-validation driver: generate synthetic two-stratum data from known
# "true" parameters, then refit and check recovery in two regimes:
#   - ideal      : complete multi-wave series        -> tight recovery
#   - realistic  : same truth, ~45% missing values   -> wider CIs
# Saves artifacts under data/artifacts/synthetic/<regime>/ for the dashboard.
#
# Recovery recipe (see docs DECISIONS D13/D14):
#   * Long, multi-wave horizon so waning dynamics are observed.
#   * Fix sigma, gamma, xi at KNOWN values (here, the synthetic truth; in a
#     real fit these come from the literature) -- they are not identifiable
#     from incidence alone. Estimate Beta_B, Beta_NB, rho, theta, sigmaSE, inits.
#   * Multi-round MIF2 + replicated-pfilter likelihood for selection.
#
# Run:  Rscript R/run_synthetic.R          (production settings)
#       Rscript R/run_synthetic.R quick    (fast smoke settings)
# ---------------------------------------------------------------------------

source("R/fit.R")
source("R/synthetic.R")

args  <- commandArgs(trailingOnly = TRUE)
quick <- "quick" %in% args

cfg <- if (quick) {
  list(n_days = 200, n_starts = 4, Np = 500,  Nmif = 15, n_rounds = 1,
       eval_reps = 3, n_cores = 4)
} else {
  list(n_days = 365, n_starts = 8, Np = 1500, Nmif = 50, n_rounds = 2,
       eval_reps = 5, n_cores = max(1, parallel::detectCores() - 1))
}

# Estimate only the epidemiologically meaningful, identifiable parameters:
#   Beta_B, Beta_NB (stratum-specific transmission -- the disparity headline),
#   rho (reporting), theta (overdispersion).
# Fix everything else as known/nuisance (see docs DECISIONS D13/D14/D15):
#   sigma, gamma, xi  -> biological/immunity rates from literature
#   sigmaSE_*         -> process-noise scale (held at a small fixed value)
#   *_init            -> initial conditions seeded from early data
ESTIMATE <- c("Beta_B", "Beta_NB", "rho", "theta")
FIXED <- setdiff(names(true_params), c(ESTIMATE, "N_B", "N_NB"))
recovery_rw_sd <- make_rw_sd(fix = FIXED)

# LHS starts, with the fixed parameters pinned to their known (true) values.
recovery_starts <- function(n, seed = 1) {
  lapply(lhs_starts(n, seed = seed), function(s) {
    s[FIXED] <- true_params[FIXED]; s
  })
}

run_regime <- function(name, data) {
  message("\n=== regime: ", name, " (", nrow(data), " days) ===")
  model  <- build_seirs_pomp(data, params = true_params)
  starts <- recovery_starts(cfg$n_starts)

  t0 <- Sys.time()
  results <- run_mif2_multistart(
    model, starts,
    Np = cfg$Np, Nmif = cfg$Nmif, rw.sd = recovery_rw_sd,
    n_rounds = cfg$n_rounds, eval_reps = cfg$eval_reps, n_cores = cfg$n_cores)
  message("fit time: ", format(Sys.time() - t0))

  best <- select_best(results)
  recovery <- data.frame(
    param     = ESTIMATE,
    truth     = true_params[ESTIMATE],
    recovered = best$params[ESTIMATE],
    pct_err   = round(100 * (best$params[ESTIMATE] - true_params[ESTIMATE]) /
                        true_params[ESTIMATE], 1),
    row.names = NULL)
  message("best logLik: ", round(best$logLik, 2),
          "  (start #", best$index, " of ", length(results), ")")
  print(recovery, row.names = FALSE)

  outdir <- file.path("data/artifacts/synthetic", name)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(data,        file.path(outdir, "data.rds"))
  saveRDS(results,     file.path(outdir, "mif_results.rds"))
  saveRDS(best,        file.path(outdir, "best.rds"))
  saveRDS(recovery,    file.path(outdir, "recovery_table.rds"))
  # observed-vs-simulated envelope from the recovered params, for the app
  sims <- simulate(model, params = best$params, nsim = 200,
                   format = "data.frame", include.data = TRUE)
  saveRDS(sims,        file.path(outdir, "sims.rds"))
  invisible(best)
}

# --- generate truth once, derive both regimes -------------------------------
dir.create("data/artifacts/synthetic", recursive = TRUE, showWarnings = FALSE)
saveRDS(true_params, "data/artifacts/synthetic_true_params.rds")
ideal     <- generate_synthetic(true_params, n_days = cfg$n_days, seed = 1)
realistic <- degrade(ideal, missing_frac = 0.45, seed = 2)
run_regime("ideal", ideal)
run_regime("realistic", realistic)
message("\nDONE: artifacts in data/artifacts/synthetic/")
