# R/validate_purer.R
# ---------------------------------------------------------------------------
# Validate the pure-R simulator (R/sim_purer.R) against pomp's C model
# (R/model.R). The RNG streams differ, so this checks DISTRIBUTIONAL
# agreement: mean compartment/case trajectories and epidemic peak timing
# should match within Monte Carlo tolerance across many simulations.
# ---------------------------------------------------------------------------

source("R/model.R")
source("R/sim_purer.R")
source("R/synthetic.R")     # true_params, make_skeleton

N <- 300; n_days <- 200
p <- true_params

# pomp (C) simulations
pm <- build_seirs_pomp(make_skeleton(n_days), params = p)
set.seed(10)
ps <- simulate(pm, nsim = N, format = "data.frame", include.data = FALSE)

# pure-R simulations
set.seed(10)
rs <- seirs_replicate_r(p, n_days = n_days, nsim = N)

mean_traj <- function(df, col, id) tapply(df[[col]], df$time, mean)
peak_day  <- function(df, col, idcol)
  mean(tapply(df[[col]], df[[idcol]], which.max))

cat(sprintf("%-10s %14s %14s %10s\n", "var", "pomp_total", "purer_total", "rel_diff"))
ok <- TRUE
for (v in c("I_B", "I_NB", "cases_B", "cases_NB")) {
  mp <- mean_traj(ps, v); mr <- mean_traj(rs, v)
  rel <- mean(abs(mp - mr) / pmax(mp, 1))           # mean relative traj diff
  cat(sprintf("%-10s %14.0f %14.0f %10.3f\n",
              v, sum(mp), sum(mr), rel))
  if (rel > 0.15) ok <- FALSE
}
cat(sprintf("\npeak day I_NB  -- pomp: %.1f   pure-R: %.1f\n",
            peak_day(ps, "I_NB", ".id"), peak_day(rs, "I_NB", ".rep")))
cat(sprintf("peak day I_B   -- pomp: %.1f   pure-R: %.1f\n",
            peak_day(ps, "I_B", ".id"), peak_day(rs, "I_B", ".rep")))
cat(if (ok) "\nVALIDATION PASSED (mean trajectories agree within 15%)\n"
    else    "\nVALIDATION FAILED -- investigate divergence\n")
