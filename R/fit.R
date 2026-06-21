# R/fit.R
# ---------------------------------------------------------------------------
# Fitting the two-subpopulation SEIRS model by iterated filtering (MIF2),
# started from a Latin Hypercube sample of the parameter space.
#
# Reusable functions (no side effects on source):
#   lhs_starts()            - generate LHS starting parameter sets
#   default_rw_sd()         - the random-walk SDs for MIF2
#   run_mif2_multistart()   - run MIF2 from each start (parallel), robustly
#   select_best()           - pick the highest-logLik fit
#
# A runnable driver is at the bottom, guarded so it only executes when this
# file is run directly (Rscript R/fit.R), not when it is sourced.
# ---------------------------------------------------------------------------

library(pomp)
library(lhs)
library(dplyr)
library(foreach)
library(doParallel)

source("R/model.R")

# --- LHS starting points ----------------------------------------------------
# Returns a list of named parameter vectors. Sampled parameters come from
# `ranges` (a tibble: param/min/max); fixed parameters (e.g. N_B, N_NB) are
# taken from `fixed` and attached to every start.
lhs_starts <- function(n, ranges = param_ranges,
                       fixed = default_params[c("N_B", "N_NB")],
                       seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  u <- lhs::randomLHS(n, nrow(ranges))                       # n x p in [0,1]
  # rescale each column into [min, max]
  scaled <- t(ranges$min + t(u) * (ranges$max - ranges$min))
  colnames(scaled) <- ranges$param
  lapply(seq_len(n), function(i) c(scaled[i, ], fixed))
}

# --- Random-walk SDs for MIF2 -----------------------------------------------
# ivp() marks initial-value parameters (perturbed only at t0). `fix` names any
# parameters to hold constant (rw.sd = 0) -- e.g. biological/immunity rates
# taken from literature (sigma, gamma, xi), which are not identifiable from
# incidence alone. See docs DECISIONS D13/D14.
make_rw_sd <- function(fix = character(), sd = 0.02, ivp_sd = 0.1) {
  sds <- c(Beta_B = sd, Beta_NB = sd, sigma = sd, gamma = sd, xi = sd,
           sigmaSE_B = sd, sigmaSE_NB = sd, rho = sd, theta = sd)
  ivps <- c("S_B_init", "E_B_init", "I_B_init",
            "S_NB_init", "E_NB_init", "I_NB_init")
  sds[intersect(fix, names(sds))] <- 0
  # rw_sd() uses non-standard evaluation (ivp() must appear literally inside
  # the call), so assemble the call as text and evaluate it.
  terms <- c(
    sprintf("%s = %g", names(sds), sds),
    vapply(ivps, function(p)
      if (p %in% fix) sprintf("%s = 0", p)
      else sprintf("%s = ivp(%g)", p, ivp_sd), character(1)))
  eval(parse(text = sprintf("rw_sd(%s)", paste(terms, collapse = ", "))))
}

default_rw_sd <- function() make_rw_sd()

# Accurate log-likelihood for a fitted object: logmeanexp over replicated
# particle filters (MIF2's own logLik is a biased single-filter estimate and
# must not be used for model selection).
eval_loglik <- function(object, Np = 2000, reps = 5) {
  ll <- replicate(reps, logLik(pfilter(object, Np = Np)))
  logmeanexp(ll, se = TRUE)   # returns c(est, se)
}

# --- Parallel multi-start MIF2 ----------------------------------------------
# NOTE: starting parameters are passed via `params = start` (NOT `userdata`).
# The legacy script used `userdata = initial_params`, which does NOT set the
# starting point in pomp -- every fit silently started from the model default,
# defeating the LHS multi-start. This is the corrected behaviour.
run_mif2_multistart <- function(model, starts,
                                Np = 2000, Nmif = 50,
                                rw.sd = default_rw_sd(),
                                cooling.fraction.50 = 0.5,
                                n_rounds = 2,
                                eval_Np = 2000, eval_reps = 5,
                                n_cores = max(1, detectCores() - 1)) {
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  on.exit(stopCluster(cl), add = TRUE)

  foreach(start = starts, .packages = "pomp",
          .errorhandling = "pass") %dopar% {
    tryCatch({
      # Round 1: global search from the LHS start (params = start, NOT userdata)
      fit <- mif2(
        model,
        Np = Np, Nmif = Nmif,
        params = start,
        rw.sd = rw.sd,
        cooling.type = "geometric",
        cooling.fraction.50 = cooling.fraction.50
      )
      # Further rounds: local refinement (continue from the previous fit)
      for (r in seq_len(n_rounds - 1)) fit <- mif2(fit)

      # Accurate likelihood via replicated pfilter (not mif2's internal value).
      # Inlined (pomp-only calls) so foreach workers need no extra .export.
      ll <- logmeanexp(replicate(eval_reps, logLik(pfilter(fit, Np = eval_Np))),
                       se = TRUE)
      list(fit = fit, logLik = ll[1], logLik_se = ll[2], params = coef(fit))
    }, error = function(e) conditionMessage(e))   # failed fit -> message
  }
}

# --- Selection --------------------------------------------------------------
select_best <- function(results) {
  ll <- vapply(results, function(x)
    if (is.list(x) && !is.null(x$logLik)) x$logLik else NA_real_, numeric(1))
  best <- which.max(ll)
  list(index = best, logLik = ll[best],
       params = results[[best]]$params, fit = results[[best]]$fit,
       all_logLik = ll)
}

# --- Driver (runs only when executed directly) ------------------------------
if (sys.nframe() == 0) {
  # Data is supplied by the caller. For the public pipeline this is synthetic
  # (Phase 2) or CRDT (Phase 4) data -- NOT the private CSV. Expected columns:
  # time, cases_B, cases_NB.
  if (!exists("data")) {
    stop("No `data` object found. Provide a data.frame with columns ",
         "time, cases_B, cases_NB before running R/fit.R.")
  }

  model   <- build_seirs_pomp(data)
  starts  <- lhs_starts(n = 12, seed = 1)

  message("Fitting ", length(starts), " MIF2 starts ...")
  t0 <- Sys.time()
  results <- run_mif2_multistart(model, starts, Np = 2000, Nmif = 50)
  message("Done in ", format(Sys.time() - t0))

  best <- select_best(results)
  message("Best logLik = ", round(best$logLik, 2),
          " (start #", best$index, ")")

  dir.create("data/artifacts", recursive = TRUE, showWarnings = FALSE)
  saveRDS(results,      "data/artifacts/mif_results.rds")
  saveRDS(best$params,  "data/artifacts/mif_best_params.rds")
  saveRDS(best$all_logLik, "data/artifacts/mif_logliks.rds")
}
