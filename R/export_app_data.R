# R/export_app_data.R
# ---------------------------------------------------------------------------
# Export LEAN, pomp-free artifacts for the Shiny app. The raw artifacts contain
# pomp S4 objects (mif2 fits) that can't even be deserialized without pomp,
# which the deploy host won't have. Here we reduce everything to plain
# data.frames / numeric vectors the app can read with base R + dplyr only.
# ---------------------------------------------------------------------------

suppressMessages({library(dplyr); library(tidyr)})

appdata <- "app/data"
dir.create(appdata, recursive = TRUE, showWarnings = FALSE)

true_params <- readRDS("data/artifacts/synthetic_true_params.rds")
saveRDS(true_params, file.path(appdata, "true_params.rds"))

regimes  <- c("ideal", "realistic")
recovery <- list(); fitted <- list(); obs_sim <- list(); profiles <- list()

for (r in regimes) {
  d <- file.path("data/artifacts/synthetic", r)

  rec <- readRDS(file.path(d, "recovery_table.rds")); rec$regime <- r
  recovery[[r]] <- rec

  best <- readRDS(file.path(d, "best.rds"))
  fitted[[r]] <- best$params                       # plain named numeric

  sims <- readRDS(file.path(d, "sims.rds"))         # plain data.frame
  summ <- sims |> filter(.id != "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "cases") |>
    group_by(time, stratum) |>
    summarise(lo = quantile(cases, .05, na.rm = TRUE),
              med = median(cases, na.rm = TRUE),
              hi = quantile(cases, .95, na.rm = TRUE), .groups = "drop")
  obsd <- sims |> filter(.id == "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "obs") |>
    select(time, stratum, obs)
  obs_sim[[r]] <- list(summ = summ, obs = obsd)

  prof <- readRDS(file.path(d, "profile_Beta_B.rds")); prof$regime <- r
  prof$rel <- prof$loglik - max(prof$loglik, na.rm = TRUE)
  profiles[[r]] <- prof
}

saveRDS(bind_rows(recovery), file.path(appdata, "recovery.rds"))
saveRDS(fitted,              file.path(appdata, "fitted_params.rds"))
saveRDS(obs_sim,             file.path(appdata, "obs_sim.rds"))
saveRDS(bind_rows(profiles), file.path(appdata, "profiles.rds"))

# --- CRDT real-world fit (Georgia), if present ------------------------------
crdt_dir <- "data/artifacts/crdt/GA"
if (file.exists(file.path(crdt_dir, "sims.rds"))) {
  source("R/crdt.R")   # for crdt_fixed_rates / populations
  sims <- readRDS(file.path(crdt_dir, "sims.rds"))
  est  <- readRDS(file.path(crdt_dir, "estimates.rds"))
  best <- readRDS(file.path(crdt_dir, "best.rds"))
  dat  <- readRDS(file.path(crdt_dir, "data.rds"))
  # Reporting intervals are irregular (~weekly); cases are per-interval. Divide
  # by interval length to show a clean DAILY rate (removes the sawtooth that
  # interval-length variation would otherwise create).
  times <- sort(unique(dat$time))
  dtlen <- c(median(diff(times)), diff(times))
  dt_map <- data.frame(time = times, dtlen = dtlen)
  summ <- sims |> filter(.id != "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "cases") |>
    group_by(time, stratum) |>
    summarise(lo = quantile(cases, .05, na.rm = TRUE),
              med = median(cases, na.rm = TRUE),
              hi = quantile(cases, .95, na.rm = TRUE), .groups = "drop") |>
    left_join(dt_map, by = "time") |>
    mutate(across(c(lo, med, hi), ~ . / dtlen)) |> select(-dtlen)
  obsd <- sims |> filter(.id == "data") |>
    pivot_longer(c(cases_B, cases_NB), names_to = "stratum", values_to = "obs") |>
    select(time, stratum, obs) |>
    left_join(dt_map, by = "time") |> mutate(obs = obs / dtlen) |> select(-dtlen)
  gamma <- crdt_fixed_rates[["gamma"]]
  crdt <- list(
    state = "Georgia",
    obs_sim = list(summ = summ, obs = obsd),
    estimates = est,
    r0 = c(B = unname(best$params[["Beta_B"]] / gamma),
           NB = unname(best$params[["Beta_NB"]] / gamma)),
    n_obs = nrow(readRDS(file.path(crdt_dir, "data.rds"))))
  saveRDS(crdt, file.path(appdata, "crdt.rds"))
  cat("CRDT (GA) exported\n")
} else {
  cat("CRDT artifacts not present yet — skipping\n")
}

# self-contained copy of the pure-R simulator for the app bundle
dir.create("app/R", showWarnings = FALSE)
file.copy("R/sim_purer.R", "app/R/sim_purer.R", overwrite = TRUE)

cat("app data exported to", appdata, "\n")
