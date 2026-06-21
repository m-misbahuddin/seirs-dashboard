# R/profile.R
# ---------------------------------------------------------------------------
# Profile likelihood over a single parameter: fix it on a grid (rw.sd = 0),
# re-optimise everything else, evaluate the likelihood, and read off a
# confidence interval via the -1.92 relative-logLik cutoff (1/2 * chi^2_1, 95%).
# ---------------------------------------------------------------------------

library(pomp)
library(foreach)
library(doParallel)
library(ggplot2)

source("R/fit.R")   # for make_rw_sd()

# Profile `par` over `grid`, starting each fit from `center` (e.g. best params).
# `fix` lists the nuisance parameters held constant during fitting (must match
# the recipe used to produce `center` -- see DECISIONS D15); the profiled `par`
# is pinned on top of those, and the remaining parameters are re-optimised.
profile_likelihood <- function(model, center, par = "Beta_B", grid = NULL,
                               fix = character(),
                               Np = 1000, Nmif = 50, Np_eval = 2000, reps = 5,
                               n_cores = max(1, detectCores() - 1)) {
  if (is.null(grid)) grid <- seq(center[par] * 0.6, center[par] * 1.4,
                                 length.out = 12)
  rwsd <- make_rw_sd(fix = union(fix, par))

  cl <- makeCluster(n_cores); registerDoParallel(cl)
  on.exit(stopCluster(cl), add = TRUE)

  foreach(value = grid, .packages = "pomp", .combine = rbind) %dopar% {
    sp <- center; sp[par] <- value
    fit <- mif2(model, params = sp, Np = Np, Nmif = Nmif, rw.sd = rwsd,
                cooling.type = "geometric", cooling.fraction.50 = 0.5)
    ll <- logmeanexp(replicate(reps, logLik(pfilter(fit, Np = Np_eval))))
    data.frame(value = value, loglik = ll)
  }
}

# Relative-logLik profile plot with the -1.92 cutoff line.
plot_profile <- function(records, par = "Beta_B") {
  records$rel_ll <- records$loglik - max(records$loglik, na.rm = TRUE)
  ggplot(records, aes(value, rel_ll)) +
    geom_line(color = "steelblue") +
    geom_point(size = 2) +
    geom_hline(yintercept = -1.92, linetype = "dashed", color = "red") +
    labs(title = paste("Profile likelihood for", par),
         x = par, y = "Relative log-likelihood") +
    theme_minimal()
}
