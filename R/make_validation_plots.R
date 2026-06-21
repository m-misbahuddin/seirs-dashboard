# R/make_validation_plots.R
# Render the method-validation figures from saved artifacts (PNG previews;
# the Shiny app will render the same data interactively).
library(ggplot2)
library(dplyr)
source("R/plots.R")

outdir <- "data/artifacts/figures"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Profile-likelihood contrast: ideal vs realistic ------------------------
prof <- bind_rows(lapply(c("ideal", "realistic"), function(r) {
  d <- readRDS(file.path("data/artifacts/synthetic", r, "profile_Beta_B.rds"))
  d$regime <- r
  d$rel <- d$loglik - max(d$loglik, na.rm = TRUE)
  d
}))
p1 <- ggplot(prof, aes(value, rel, color = regime)) +
  geom_hline(yintercept = -1.92, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0.45, linetype = "dotted") +
  geom_line() + geom_point(size = 1.6) +
  coord_cartesian(ylim = c(-8, 0.5)) +
  annotate("text", x = 0.45, y = 0.4, label = "truth", size = 3, hjust = -0.1) +
  labs(title = "Profile likelihood of Beta_B: ideal vs. realistic-sparse",
       subtitle = "Realistic regime: wider CI and biased away from the truth",
       x = "Beta_B", y = "Relative log-likelihood", color = "Regime") +
  theme_minimal()
ggsave(file.path(outdir, "profile_Beta_B.png"), p1, width = 8, height = 5, dpi = 110)

# --- Observed vs simulated (ideal regime) -----------------------------------
ideal_sims <- readRDS("data/artifacts/synthetic/ideal/sims.rds")
summ <- ideal_sims |>
  filter(.id != "data") |>
  tidyr::pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "cases") |>
  group_by(time, stratum) |>
  summarise(lo = quantile(cases, .05, na.rm = TRUE),
            med = median(cases, na.rm = TRUE),
            hi = quantile(cases, .95, na.rm = TRUE), .groups = "drop")
obs <- ideal_sims |> filter(.id == "data") |>
  tidyr::pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "cases")
p2 <- ggplot() +
  geom_ribbon(data = summ, aes(time, ymin = lo, ymax = hi), fill = "steelblue", alpha = .25) +
  geom_line(data = summ, aes(time, med), color = "steelblue") +
  geom_point(data = obs, aes(time, cases), size = .5) +
  facet_wrap(~stratum, scales = "free_y") +
  labs(title = "Observed vs. simulated cases (ideal regime, recovered params)",
       x = "Day", y = "Cases") + theme_minimal()
ggsave(file.path(outdir, "obs_vs_sim_ideal.png"), p2, width = 9, height = 4, dpi = 110)

cat("figures written to", outdir, "\n")
