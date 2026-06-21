# R/run_profile.R
# ---------------------------------------------------------------------------
# Profile likelihood of Beta_B in each synthetic regime (ideal vs realistic),
# to contrast confidence-interval WIDTH -- the proper way to show that sparse/
# missing data inflates uncertainty even when point estimates look fine.
# Reads the Phase-2 fits; writes profile_Beta_B.rds per regime.
# ---------------------------------------------------------------------------

source("R/profile.R")
source("R/synthetic.R")   # true_params (for the parameter name set)

ESTIMATE <- c("Beta_B", "Beta_NB", "rho", "theta")
FIXED <- setdiff(names(true_params), c(ESTIMATE, "N_B", "N_NB"))

# 95% CI bounds from the -1.92 relative-logLik crossing (linear interpolation).
ci_from_profile <- function(rec) {
  rec <- rec[order(rec$value), ]
  rel <- rec$loglik - max(rec$loglik, na.rm = TRUE)
  hit <- rel >= -1.92
  rng <- range(rec$value[hit], na.rm = TRUE)
  c(lo = rng[1], hi = rng[2], width = diff(rng))
}

for (regime in c("ideal", "realistic")) {
  dir   <- file.path("data/artifacts/synthetic", regime)
  data  <- readRDS(file.path(dir, "data.rds"))
  best  <- readRDS(file.path(dir, "best.rds"))
  model <- build_seirs_pomp(data, params = best$params)

  message("\n=== profiling Beta_B: ", regime, " ===")
  # Fine grid centred on this regime's fitted Beta_B (the CI is much narrower
  # than a wide +-40% grid; resolve it locally instead).
  bhat <- best$params[["Beta_B"]]
  grid <- seq(bhat - 0.05, bhat + 0.05, length.out = 16)
  t0 <- Sys.time()
  recs <- profile_likelihood(model, center = best$params, par = "Beta_B",
                             grid = grid, fix = FIXED,
                             Np = 1000, Nmif = 40, reps = 5)
  message("profile time: ", format(Sys.time() - t0))
  saveRDS(recs, file.path(dir, "profile_Beta_B.rds"))

  ci <- ci_from_profile(recs)
  message(sprintf("Beta_B 95%% CI ~ [%.3f, %.3f]  width %.3f (truth 0.45)",
                  ci["lo"], ci["hi"], ci["width"]))
}
message("\nDONE: profiles in data/artifacts/synthetic/*/profile_Beta_B.rds")
