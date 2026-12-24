## Origin: ported from https://github.com/ISIDLSHTM/CoBeDOA (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:1838. The full notice is in THIRD_PARTY_NOTICES.md.
# cobe_v2.R -- rule_A_cobe for the Set A V2 interface.
# Method: Correlated Beta dose optimization (CoBe), Benest et al. 2022, Vaccines 10:1838, record R0509.
# The V1 object (cobe.R, its acceptance test accept_cobe.R) is unchanged; this file reuses its helpers
# (cobe_kernel, cobe_post, cobe_randargmax), so cobe.R is sourced here.
#
# What CoBe does (as in cobe.R, from the authors' Python code):
#   * Beta(1, 1) prior at every level; each observed patient at dose d_t adds K(d_t, d_j) y_t to alpha_j and
#     K(d_t, d_j) (1 - y_t) to beta_j, K(d, d') = exp(-(d - d')^2 / l^2), paper l = 0.2 (dose units).
#   * Thompson sampling: each patient slot of the cohort takes one fresh Beta draw at every level from the
#     pre-cohort posterior and gets the argmax of the utility (random ties).
# V2 adaptation (stated changes; V1 changes C1-C5 are in cobe.R):
#   V2-1 Levels: the rule works on cfg$levels (default 0.2, 0.4, 0.6, 0.8, 1.0). The continuous-dose variant
#        is the same object with cfg$levels = seq(0.05, 1, 0.05). The kernel width l stays in dose units.
#   V2-2 Placebo: the trial engine gives every 5th patient dose 0. Placebo patients' observed outcomes enter the
#        kernel update at dose 0 (the paper's grid starts at dose 0); placebo is never chosen by the rule.
#        tune$use_placebo = FALSE drops them.
#   V2-3 Delay and dropout: only rows with observed = TRUE are used (y = NA otherwise).
#   V2-4 Safety: own_safety = FALSE. The argmax is taken over levels with cfg$open = TRUE (the shared rule).
#        If no level is open, the lowest level is returned (the trial engine stops accrual in that case).
#   V2-5 Goal: utility U(p, d) = min(p, p_goal) - lambda d (as V1 C1), p_goal = cfg$p_goal = 0.50.
#   V2-6 Recommendation: the lowest open level with at least tune$min_n observed non-placebo patients and
#        P(p_level >= p_goal | data) >= tune$rec_prob; NA (no-go) if none. rec_prob = 0.5 is the V1 rule
#        (Beta median >= p_goal). min_n guards against recommending a level supported only by borrowed
#        pseudo counts, which the go test (dose vs concurrent placebo) could not support anyway.
# Tuning constants (V2.3 tune_grid, 20 settings): setting 1 = cobe_v2_default (paper l = 0.2,
#   V1 choices lambda = 0.05, rec_prob = 0.5, placebo used). Settings 2-12: use_placebo = TRUE, l in {0.2, 0.3} x
#   lambda in {0, 0.05, 0.10} x rec_prob in {0.5, 0.7} (without the default). Settings 13-20: use_placebo = FALSE,
#   l in {0.2, 0.3} x lambda in {0, 0.05} x rec_prob in {0.5, 0.7}. The V2.2 settings with l = 0.1 (never chosen)
#   are dropped to keep 20 settings. Fixed: prior a = b = 1 (paper), min_n = 3.
#   DISCLOSURE: placebo borrowing as dose 0 of the kernel (V2-2) is OUR addition. In the paper, dose 0 is the
#   smallest clinical dose, not placebo; the recommendation gate (V2-6) is also ours.
# V2.3 eligibility: recommend also requires cfg$elig (>= 3 observed rule patients at the
#   level, given by the trial engine); with min_n = 3 this is the same condition.

source("designs/base/cobe.R")   # V2.3: always this file's helpers, never a caller's copy
# V3 copy (designs/v3/cobe_v3.R; designs/base/cobe_v2.R is unchanged): recommend also returns v3stat, the
#   posterior P(p >= p_goal) at the candidate levels (open, eligible, >= min_n observed), for re-scoring at any
#   rec_prob (lowest candidate with statistic >= rec_prob). Learning unchanged.

cobe_v2_default <- list(l = 0.2, lambda = 0.05, rec_prob = 0.5, min_n = 3, use_placebo = TRUE)

cobe_v2_tune <- function(cfg) {
  tn <- cobe_v2_default
  if (!is.null(cfg$tune)) for (k in names(cfg$tune)) tn[[k]] <- cfg$tune[[k]]
  tn
}

cobe_v2_levels <- function(cfg) if (is.null(cfg$levels)) c(0.2, 0.4, 0.6, 0.8, 1.0) else cfg$levels

cobe_v2_open <- function(cfg, m) {
  op <- cfg$open
  if (is.null(op) || length(op) != m) rep(TRUE, m) else as.logical(op)
}

# observed rows used by the kernel update
cobe_v2_data <- function(obs, tn) {
  if (is.null(obs) || nrow(obs) == 0) return(list(d = numeric(0), y = numeric(0)))
  keep <- !is.na(obs$y)
  if (!is.null(obs$observed)) keep <- keep & obs$observed %in% TRUE
  if (!isTRUE(tn$use_placebo) && !is.null(obs$placebo)) keep <- keep & !(obs$placebo %in% TRUE)
  list(d = obs$dose[keep], y = obs$y[keep])
}

cobe_v2_tune_grid <- local({
  g <- list(cobe_v2_default)
  for (l in c(0.2, 0.3)) for (lam in c(0, 0.05, 0.10)) for (rp in c(0.5, 0.7)) {
    s <- list(l = l, lambda = lam, rec_prob = rp, min_n = 3, use_placebo = TRUE)
    if (!(l == 0.2 && lam == 0.05 && rp == 0.5)) g[[length(g) + 1]] <- s
  }
  for (l in c(0.2, 0.3)) for (lam in c(0, 0.05)) for (rp in c(0.5, 0.7))
    g[[length(g) + 1]] <- list(l = l, lambda = lam, rec_prob = rp, min_n = 3, use_placebo = FALSE)
  stopifnot(length(g) == 20)
  g
})

rule_A_cobe <- list(
  name = "cobe",
  when = "cohort",
  own_safety = FALSE,
  tune_grid = cobe_v2_tune_grid,
  init = function(cfg) list(n_calls = 0),
  next_dose = function(obs, state, n_next, cfg) {
    tn <- cobe_v2_tune(cfg); lev <- cobe_v2_levels(cfg); m <- length(lev)
    state$n_calls <- state$n_calls + 1
    dat <- cobe_v2_data(obs, tn)
    pe <- cobe_post(lev, dat$d, dat$y, tn$l)
    ok <- which(cobe_v2_open(cfg, m))
    if (length(ok) == 0) return(list(dose = rep(lev[1], n_next), state = state))
    dose <- numeric(n_next)
    for (i in seq_len(n_next)) {
      u <- pmin(rbeta(m, pe$a, pe$b), cfg$p_goal) - tn$lambda * lev
      dose[i] <- lev[ok[cobe_randargmax(u[ok])]]
    }
    list(dose = dose, state = state)
  },
  recommend = function(obs, state, cfg) {
    tn <- cobe_v2_tune(cfg); lev <- cobe_v2_levels(cfg); m <- length(lev)
    dat <- cobe_v2_data(obs, tn)
    pe <- cobe_post(lev, dat$d, dat$y, tn$l)
    pg <- pbeta(cfg$p_goal, pe$a, pe$b, lower.tail = FALSE)
    nobs <- if (is.null(obs) || nrow(obs) == 0) rep(0L, m) else {
      k <- !is.na(obs$y) & !(obs$placebo %in% TRUE)
      if (!is.null(obs$observed)) k <- k & obs$observed %in% TRUE
      vapply(lev, function(v) sum(abs(obs$dose[k] - v) < 1e-9), 0L)
    }
    el <- cfg$elig; if (is.null(el) || length(el) != m) el <- rep(TRUE, m)
    hit <- which(cobe_v2_open(cfg, m) & as.logical(el) & nobs >= tn$min_n & pg >= tn$rec_prob)
    d <- if (length(hit)) lev[min(hit)] else NA_real_
    ## V3: v3stat = P(p >= p_goal | data) at the candidate levels (re-scoring at any rec_prob)
    cand <- cobe_v2_open(cfg, m) & as.logical(el) & nobs >= tn$min_n
    st <- matrix(ifelse(cand, pg, NA_real_), 1L)
    list(dose = d, state = state, p_goal_prob = pg, v3stat = st)
  }
)
