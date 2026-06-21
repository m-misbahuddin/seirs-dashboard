# app.R — SEIRS dashboard (Explore + Method Validation + About)
# Pure-R: NO pomp, NO compiler. Live simulation via R/sim_purer.R; the
# validation tab reads precomputed plain-data artifacts in data/.
# Run locally:  shiny::runApp("app")

library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(tidyr)

source("R/sim_purer.R")

true_params <- readRDS("data/true_params.rds")
recovery    <- readRDS("data/recovery.rds")
fitted      <- readRDS("data/fitted_params.rds")
obs_sim     <- readRDS("data/obs_sim.rds")
profiles    <- readRDS("data/profiles.rds")
crdt        <- if (file.exists("data/crdt.rds")) readRDS("data/crdt.rds") else NULL

strata_lab <- c(B = "Black, non-Hispanic", NB = "Other races")
comp_cols  <- c(S = "#4C72B0", E = "#DD8452", I = "#C44E52", R = "#55A868")

# ---- helpers ---------------------------------------------------------------
plot_compartments <- function(df) {
  long <- df |>
    select(time, S_B, E_B, I_B, R_B, S_NB, E_NB, I_NB, R_NB) |>
    pivot_longer(-time, names_to = "var", values_to = "n") |>
    separate(var, c("compartment", "stratum"), sep = "_", extra = "merge") |>
    mutate(compartment = factor(compartment, names(comp_cols)),
           stratum = strata_lab[stratum])
  ggplot(long, aes(time, n, color = compartment)) +
    geom_line(linewidth = 0.7) +
    facet_wrap(~stratum, scales = "free_y") +
    scale_color_manual(values = comp_cols) +
    labs(x = "Day", y = "People", color = NULL) +
    theme_minimal(base_size = 13)
}

plot_cases <- function(df) {
  long <- df |>
    select(time, cases_B, cases_NB) |>
    pivot_longer(-time, names_to = "stratum", values_to = "cases") |>
    mutate(stratum = strata_lab[sub("cases_", "", stratum)])
  ggplot(long, aes(time, cases)) +
    geom_col(fill = "#4C72B0", alpha = 0.8) +
    facet_wrap(~stratum, scales = "free_y") +
    labs(x = "Day", y = "Reported cases") +
    theme_minimal(base_size = 13)
}

plot_os <- function(os, subtitle) {
  summ <- os$summ |> mutate(stratum = strata_lab[sub("cases_", "", stratum)])
  obs  <- os$obs  |> mutate(stratum = strata_lab[sub("cases_", "", stratum)])
  ggplot() +
    geom_ribbon(data = summ, aes(time, ymin = lo, ymax = hi),
                fill = "#4C72B0", alpha = 0.25) +
    geom_line(data = summ, aes(time, med), color = "#4C72B0") +
    geom_point(data = obs, aes(time, obs), size = 0.6, color = "grey20") +
    facet_wrap(~stratum, scales = "free_y") +
    labs(x = "Day", y = "Cases", subtitle = subtitle) +
    theme_minimal(base_size = 13)
}
plot_obs_sim <- function(regime)
  plot_os(obs_sim[[regime]],
          "Points = observed · band = 5–95% of simulations at the fitted parameters")

plot_profile <- function() {
  # Profiles are locally quadratic; fit a smooth to denoise the per-point
  # Monte Carlo scatter and read the CI off the −1.92 line.
  ggplot(profiles, aes(value, rel, color = regime)) +
    geom_hline(yintercept = -1.92, linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = true_params[["Beta_B"]], linetype = "dotted") +
    geom_point(size = 1.3, alpha = 0.5) +
    geom_smooth(method = "lm", formula = y ~ poly(x, 2), se = FALSE,
                linewidth = 0.8) +
    coord_cartesian(ylim = c(-8, 0.5)) +
    annotate("text", x = true_params[["Beta_B"]], y = 0.4,
             label = "truth", hjust = -0.1, size = 3.5) +
    scale_color_manual(values = c(ideal = "#C44E52", realistic = "#4C72B0")) +
    labs(x = expression(beta[B]), y = "Relative log-likelihood", color = "Regime",
         subtitle = "The 95% CI is where a curve sits above the dashed −1.92 line") +
    theme_minimal(base_size = 13)
}

# ---- UI --------------------------------------------------------------------
explore_sidebar <- sidebar(
  width = 300,
  helpText("Adjust transmission and observation, then simulate the stochastic",
           "two-stratum SEIRS epidemic (computed live in base R)."),
  sliderInput("Beta_B", "β_B  (transmission, minority)", 0.05, 1, true_params[["Beta_B"]], 0.01),
  sliderInput("Beta_NB", "β_NB (transmission, other)",   0.05, 1, true_params[["Beta_NB"]], 0.01),
  sliderInput("gamma", "γ  (recovery rate)", 0.05, 0.5, true_params[["gamma"]], 0.01),
  sliderInput("xi", "ξ  (waning immunity)", 0, 0.1, true_params[["xi"]], 0.005),
  sliderInput("rho", "ρ  (reporting rate)", 0.01, 1, true_params[["rho"]], 0.01),
  sliderInput("theta", "θ  (overdispersion)", 1, 30, true_params[["theta"]], 1),
  sliderInput("sigmaSE", "σ_SE (process noise)", 0, 0.2, true_params[["sigmaSE_B"]], 0.01),
  sliderInput("n_days", "Days", 100, 600, 300, 10),
  actionButton("go", "Simulate", class = "btn-primary w-100")
)

explore_tab <- nav_panel(
  "Explore",
  layout_sidebar(
    sidebar = explore_sidebar,
    card(card_header("Basic reproduction number (≈ β / γ)"), textOutput("r0")),
    card(card_header("Compartments"), plotOutput("comp_plot", height = 320)),
    card(card_header("Reported cases"), plotOutput("case_plot", height = 280))
  )
)

validation_tab <- nav_panel(
  "Method validation",
  layout_sidebar(
    sidebar = sidebar(
      width = 300,
      markdown(paste(
        "**Can the fitting pipeline recover known truth?**\n",
        "We simulate data from *known* parameters, refit, and check recovery —",
        "in a clean **ideal** regime and a **realistic** regime with ~45% missing data.")),
      radioButtons("regime", "Regime", c("ideal", "realistic"))
    ),
    card(card_header("Parameter recovery (truth vs. fitted)"), tableOutput("recovery_tbl")),
    card(card_header("Profile likelihood of β_B — ideal vs. realistic"),
         plotOutput("profile_plot", height = 320)),
    card(card_header("Observed vs. simulated cases"), plotOutput("obs_sim_plot", height = 280))
  )
)

realworld_tab <- nav_panel(
  "Real-world (Georgia)",
  layout_sidebar(
    sidebar = sidebar(
      width = 320,
      markdown(paste(
        "**Does the model fit *real* data?** Synthetic recovery proves the",
        "*method* works; this tab fits the same model to **public Georgia**",
        "COVID incidence by race (COVID Racial Data Tracker, 2020–21) to check",
        "the *model* against reality.\n\n",
        "Biological rates are fixed from literature; transmission (β per",
        "stratum), reporting and dispersion are estimated. No private data is",
        "used.")),
      card(card_header("Fitted transmission & R₀"), tableOutput("crdt_est"),
           textOutput("crdt_r0"))
    ),
    card(card_header("Observed vs. simulated daily cases — Georgia"),
         plotOutput("crdt_obs_sim", height = 360)),
    card(card_body(markdown(paste(
      "**Reading this honestly.** The fitted β differ by stratum, but they",
      "describe *reported* incidence: Black cases were ~21% of reports vs ~33%",
      "of the population, so a lower fitted β_B largely reflects",
      "**under-ascertainment** (testing access), not lower true transmission.",
      "\n\n**Model limitation.** A constant-transmission SEIRS captures the",
      "overall level but not Georgia's distinct seasonal waves — reproducing",
      "those needs time-varying transmission (future work). Reporting",
      "batch-dumps were removed in cleaning; gaps are skipped by the",
      "likelihood."))))
  )
)

about_tab <- nav_panel(
  "About",
  card(class = "mx-auto", style = "max-width: 820px;", card_body(markdown(
"## Two-subpopulation stochastic SEIRS model

An interactive demonstration of fitting a **stratified SEIRS** epidemic model to
incidence data using sequential Monte Carlo (particle filtering) and iterated
filtering (**MIF2**), via the R `pomp` framework.

The model tracks Susceptible–Exposed–Infectious–Recovered compartments for two
population strata coupled through a shared force of infection, with waning
immunity, gamma white-noise process stochasticity, and a Negative-Binomial
reporting model.

### What you're looking at
- **Explore** — change parameters and watch the stochastic dynamics, simulated
  live in pure R (the per-stratum transmission rates β produce the disparity in
  epidemic size).
- **Method validation** — proof the inference works: starting from *known*
  parameters we recover them, and the profile likelihood shows how **sparse /
  missing data widens and biases** the estimates.

### Provenance & data
The methodology was developed for an analysis of a stratified hospital cohort
from a mid-sized U.S. city. **That dataset is private and is not used here** —
the **Method validation** tab runs entirely on **synthetic, model-generated
data**, and the **Real-world** tab fits the same model to *public* Georgia
race-stratified COVID data (CRDT) — never the private cohort.

Comorbidity covariates in the source data were >50% missing, which is why the
model is stratified by group rather than adjusted for individual risk factors —
a deliberate, documented scope choice.
"))))

ui <- page_navbar(
  title = "SEIRS epidemic modelling",
  theme = bs_theme(version = 5, bootswatch = "litera"),
  explore_tab, validation_tab, realworld_tab, about_tab
)

# ---- server ----------------------------------------------------------------
server <- function(input, output, session) {

  sim <- eventReactive(input$go, ignoreNULL = FALSE, {
    p <- true_params
    p[["Beta_B"]] <- input$Beta_B; p[["Beta_NB"]] <- input$Beta_NB
    p[["gamma"]] <- input$gamma;   p[["xi"]] <- input$xi
    p[["rho"]] <- input$rho;       p[["theta"]] <- input$theta
    p[["sigmaSE_B"]] <- input$sigmaSE; p[["sigmaSE_NB"]] <- input$sigmaSE
    seirs_simulate_r(p, n_days = input$n_days)
  })

  output$r0 <- renderText({
    sprintf("R₀(minority) ≈ %.2f      R₀(other) ≈ %.2f",
            input$Beta_B / input$gamma, input$Beta_NB / input$gamma)
  })
  output$comp_plot <- renderPlot(plot_compartments(sim()))
  output$case_plot <- renderPlot(plot_cases(sim()))

  output$recovery_tbl <- renderTable({
    recovery |> filter(regime == input$regime) |>
      transmute(Parameter = param, Truth = truth,
                Fitted = round(recovered, 4), `% error` = pct_err)
  }, digits = 4)
  output$profile_plot <- renderPlot(plot_profile())
  output$obs_sim_plot <- renderPlot(plot_obs_sim(input$regime))

  # Real-world (Georgia)
  output$crdt_est <- renderTable({
    req(crdt); crdt$estimates
  }, digits = 4)
  output$crdt_r0 <- renderText({
    req(crdt)
    sprintf("R₀(Black) ≈ %.2f      R₀(other) ≈ %.2f", crdt$r0[["B"]], crdt$r0[["NB"]])
  })
  output$crdt_obs_sim <- renderPlot({
    req(crdt)
    plot_os(crdt$obs_sim,
            sprintf("Georgia CRDT · %d observations · points = reported cases",
                    crdt$n_obs))
  })
}

shinyApp(ui, server)
