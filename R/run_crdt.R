# R/run_crdt.R
# ---------------------------------------------------------------------------
# Real-world fit: the two-stratum SEIRS model fit to public CRDT incidence for
# one state (default Georgia). External-validity counterpart to the synthetic
# validation -- here there is no ground truth, so we judge by observed-vs-
# simulated fit. Same recipe as synthetic (DECISIONS D13/D15): estimate
# Beta_B, Beta_NB, rho, theta; fix biological/immunity rates (from literature)
# and initial conditions.
#
# Run:  Rscript R/run_crdt.R [STATE] [quick]
# ---------------------------------------------------------------------------

source("R/fit.R")
source("R/crdt.R")

args  <- commandArgs(trailingOnly = TRUE)
state <- toupper(args[args %in% c("GA","MD","MS","DC")][1]); if (is.na(state)) state <- "GA"
quick <- "quick" %in% args

cfg <- if (quick) {
  list(n_starts = 4, Np = 500,  Nmif = 15, n_rounds = 1, eval_reps = 3)
} else {
  list(n_starts = 8, Np = 1500, Nmif = 50, n_rounds = 2, eval_reps = 5)
}

ESTIMATE <- c("Beta_B", "Beta_NB", "rho", "theta")
FIXED    <- setdiff(names(default_params), c(ESTIMATE, "N_B", "N_NB"))

dat  <- load_crdt_state(state)
pops <- crdt_populations[[state]]

# Known/fixed parameter values for this state.
base <- default_params
base[c("N_B", "N_NB")]      <- pops[c("N_B", "N_NB")]
base[names(crdt_fixed_rates)] <- crdt_fixed_rates
# Direct fractions of N: seed a realistic early-2020 prevalence
# (I_B ~ 0.001*N_B ~ 3.4k infectious; I_NB ~ 7.4k), R ~ remainder (~0.1%).
base[c("S_B_init","E_B_init","I_B_init","S_NB_init","E_NB_init","I_NB_init")] <-
  c(0.997, 0.001, 0.001, 0.997, 0.001, 0.001)

model <- build_seirs_pomp(dat, params = base)
rwsd  <- make_rw_sd(fix = FIXED)
starts <- lapply(lhs_starts(cfg$n_starts, seed = 1), function(s) {
  s[FIXED] <- base[FIXED]; s[c("N_B","N_NB")] <- pops[c("N_B","N_NB")]; s
})

message("Fitting CRDT ", state, " (", nrow(dat), " obs over ", max(dat$time), " days)")
t0 <- Sys.time()
results <- run_mif2_multistart(model, starts, Np = cfg$Np, Nmif = cfg$Nmif,
                               rw.sd = rwsd, n_rounds = cfg$n_rounds,
                               eval_reps = cfg$eval_reps)
message("fit time: ", format(Sys.time() - t0))

best <- select_best(results)
message("best logLik: ", round(best$logLik, 1))
est <- data.frame(param = ESTIMATE, fitted = round(best$params[ESTIMATE], 4))
print(est, row.names = FALSE)
message("implied R0_B = ", round(best$params[["Beta_B"]]/base[["gamma"]], 2),
        "   R0_NB = ", round(best$params[["Beta_NB"]]/base[["gamma"]], 2))

outdir <- file.path("data/artifacts/crdt", state)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
saveRDS(dat,         file.path(outdir, "data.rds"))
saveRDS(best,        file.path(outdir, "best.rds"))
saveRDS(est,         file.path(outdir, "estimates.rds"))
sims <- simulate(model, params = best$params, nsim = 200,
                 format = "data.frame", include.data = TRUE)
saveRDS(sims,        file.path(outdir, "sims.rds"))
message("artifacts in ", outdir)
