## truth_v3.R -- V3 one-drug truths. Sources engine/drugs/truth_v2.R
## (unchanged) and adds:
##   C0n  near-miss null: logistic, p(0) = 0.30, p(1) = 0.46 (maximum 0.46, no level reaches 0.50); toxicity as
##        usual (reaches 0.30 at dose 0.95).
##   C0t  toxic null: logistic, p(0) = 0.30, p(1) = 0.58, so p(0.6) = 0.464, p(0.7) = 0.493, p(0.8) = 0.522,
##        p(0.9) = 0.551, p(1) = 0.58; toxicity reaches 0.30 at dose 0.70 (as S7), so every level with p >= 0.50
##        (0.8, 0.9, 1.0) is unsafe and every safe level is below 0.50: no safe goal. Unlike the held-out S7
##        (only 1.0 reaches 0.50) two of the five main levels reach the goal here.
##   The tuning null set is {C0 (maximum 0.42), C0n, C0t}.
##   Tuning random curves: curve k = random_truth(BASE_RC + k + 8e6), k = 1, 2...; the first 1000 curves that
##   have a goal (a safe level with p >= 0.50) at the cell's levels are used (tune_curves_v3). Reporting curves
##   stay the V2.3 ones: random_truth(BASE_RC + k + 9e6), k = 1..5000.
##   SETA3_LEVELS10: the ten-level cell, 0.1, 0.2..., 1.0 ( lists "nine dose levels 0.1-0.9
##   and 1.0", which are ten values; all ten are used, so the five main levels are a subset).
source("engine/drugs/truth_v2.R")
SETA2_SCEN$C0n <- list(desc = "tuning null: maximum 0.46 (near miss)", f = logis_through(0.30, 1.0, 0.46))
SETA2_SCEN$C0t <- list(desc = "tuning null: only the unsafe levels reach 0.50", f = logis_through(0.30, 1.0, 0.58),
                       tox = tox_logistic(0.70))
SETA3_NULLSET <- c("C0", "C0n", "C0t")
SETA3_LEVELS10 <- round(seq(0.1, 1.0, 0.1), 10)
BASE_RC3 <- 20261206 + 5e6

## first n curves with a goal at `levels`; returns the curve seeds k (random_truth(BASE_RC3 + k + 8e6))
tune_curves_v3 <- function(levels = SETA2_LEVELS, n = 1000L) {
  ks <- integer(0); k <- 0L
  while (length(ks) < n) {
    k <- k + 1L
    if (!is.na(truth_info(random_truth(BASE_RC3 + k + 8e6), levels)$goal_i)) ks <- c(ks, k)
  }
  ks
}
