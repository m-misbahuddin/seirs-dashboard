# R/plots.R
# ---------------------------------------------------------------------------
# Plotting helpers for the two-subpopulation SEIRS model. These work on the
# actual state names (S_B, ..., R_NB) -- the legacy script plotted single-pop
# S/E/I/R names that the two-stratum model never emits.
# ---------------------------------------------------------------------------

library(pomp)
library(dplyr)
library(tidyr)
library(ggplot2)

# Compartment trajectories from a simulated pomp run, faceted by stratum.
# `sim` is the output of pomp::simulate(); pass a single simulation.
plot_compartments <- function(sim) {
  df <- as.data.frame(sim)
  long <- df |>
    select(time, S_B, E_B, I_B, R_B, S_NB, E_NB, I_NB, R_NB) |>
    pivot_longer(-time, names_to = "var", values_to = "n") |>
    separate(var, into = c("compartment", "stratum"), sep = "_",
             extra = "merge") |>
    mutate(compartment = factor(compartment, levels = c("S", "E", "I", "R")),
           stratum = recode(stratum, B = "Black, non-Hispanic", NB = "Other"))
  ggplot(long, aes(time, n, color = compartment)) +
    geom_line() +
    facet_wrap(~stratum, scales = "free_y") +
    labs(title = "SEIRS compartment trajectories",
         x = "Time (days)", y = "Population", color = "Compartment") +
    theme_minimal()
}

# Observed cases vs. a simulation envelope from a fitted parameter set.
# Overlays the data with the median and 5-95% ribbon across `nsim` sims.
plot_obs_vs_sim <- function(model, params, nsim = 200) {
  sims <- simulate(model, params = params, nsim = nsim,
                   format = "data.frame", include.data = TRUE)

  summ <- sims |>
    filter(.id != "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum",
                 values_to = "cases") |>
    group_by(time, stratum) |>
    summarise(lo  = quantile(cases, 0.05, na.rm = TRUE),
              med = median(cases, na.rm = TRUE),
              hi  = quantile(cases, 0.95, na.rm = TRUE), .groups = "drop")

  obs <- sims |>
    filter(.id == "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum",
                 values_to = "cases")

  ggplot() +
    geom_ribbon(data = summ, aes(time, ymin = lo, ymax = hi),
                fill = "steelblue", alpha = 0.25) +
    geom_line(data = summ, aes(time, med), color = "steelblue") +
    geom_point(data = obs, aes(time, cases), size = 0.7, color = "black") +
    facet_wrap(~stratum, scales = "free_y") +
    labs(title = "Observed vs. simulated cases",
         x = "Time (days)", y = "Cases") +
    theme_minimal()
}
