# R/crdt.R
# ---------------------------------------------------------------------------
# Clean the COVID Racial Data Tracker (CRDT) into two-stratum incidence for one
# state, ready for the SEIRS model.
#
# CRDT (data/external/crdt.csv) is CUMULATIVE cases by race, per state, ~weekly,
# 2020-04-12 .. 2021-03-07. We difference to incidence:
#   cases_B  = new Black cases               = diff(Cases_Black)
#   cases_NB = new non-Black cases           = diff(Cases_Total - Cases_Black)
# Reporting corrections (negative diffs) and obvious gaps -> NA (the model's
# dmeasure skips NA natively). Observation times are the actual (irregular)
# dates as days since the first; the model's accumulator sums incidence over
# each interval, so weekly spacing is handled correctly.
# ---------------------------------------------------------------------------

# Population denominators (U.S. Census 2020). _B = Black; _NB = all others.
# NOTE: CRDT "Black" may include Hispanic-Black, a minor mismatch vs the
# private cohort's "Black non-Hispanic" stratum -- acceptable for this demo.
crdt_populations <- list(
  GA = c(N_B = 3360000, N_NB = 7351908),   # Georgia: total 10,711,908
  MD = c(N_B = 1739000, N_NB = 4438000),
  MS = c(N_B =  1085000, N_NB = 1876000),
  DC = c(N_B =  311000, N_NB =  378000)
)

load_crdt_state <- function(state = "GA",
                            csv = "data/external/crdt.csv") {
  d <- read.csv(csv)
  d$Date <- as.Date(as.character(d$Date), format = "%Y%m%d")
  d <- d[d$State == state, ]
  d <- d[order(d$Date), ]

  cum_B  <- d$Cases_Black
  cum_NB <- d$Cases_Total - d$Cases_Black

  inc <- function(x, k = 3) {
    v <- c(NA, diff(x))               # first interval undefined
    v[v < 0] <- NA                    # cumulative shouldn't drop -> reporting fix
    # Batch-dump guard: a state clearing a backlog shows up as one isolated
    # spike orders of magnitude above the bulk. NA out anything > k x the 95th
    # percentile (robust to the spikes themselves). NA is skipped by dmeasure.
    thr <- k * quantile(v, 0.95, na.rm = TRUE)
    v[!is.na(v) & v > thr] <- NA
    v
  }
  data.frame(
    date    = d$Date,
    time    = as.numeric(d$Date - min(d$Date)),
    cases_B = inc(cum_B),
    cases_NB = inc(cum_NB)
  )[-1, ]                   # drop the first (NA-diff) row
}

# Literature-based fixed rates for the real-data fit (not estimated -- see
# DECISIONS D13). COVID-era values: ~3-day latent, ~5-day infectious, immunity
# waning on a ~10-month scale.
crdt_fixed_rates <- c(sigma = 0.33, gamma = 0.20, xi = 0.0033)
