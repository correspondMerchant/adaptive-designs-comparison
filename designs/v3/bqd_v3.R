## Origin: follows the published method of Tian F, Lin R, Wang L, Yuan Y (2024), Stat Methods Med Res, doi 10.1177/09622802241239268,
## and the authors' code at https://github.com/FTBIOS666/Bayesian-quasi-likelihood-dose-ranging-design (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
# bqd_v2.R -- BQD (R0375, Tian, Lin, Wang and Yuan 2024) for the Set A V2 interface.
#
# The statistical engine is unchanged from bqd.R (sourced below): Beta(1,1) toxicity posteriors with weighted PAVA
# per draw, quasi-Bernoulli efficacy given toxicity mixed over the PAVA'd toxicity draws and PAVA'd again, safety
# drop Pr(pi_j - pi_placebo > pi_up) > cf_tox, futility drop Pr(mu_j <= mu_placebo) > cf_fu, admissible set
# recomputed at every interim, early stop when no active dose is admissible, the authors' adap_allo allocation
# (tau mix of "closest to the target" and "maximum utility", both modal arms raised to P_max), PAVA'd closed-form
# posterior means at the final analysis, PoC if Pr(mu_j > mu_placebo) > cf_dr for some active j.
#
# V2 changes (all stated):
#   V2-1 Arms: placebo (dose 0, allocated by the trial engine, every 5th patient) plus cfg$levels (default 0.2..., 1.0).
#        The rule allocates only the active arms. The authors' control share (max active P, cap 0.25) is a
#        statement about placebo only; with the trial engine's fixed 20% placebo it is dropped, and the active
#        probabilities P[-1] are renormalised (their ratios are exactly those of the authors' allocation).
#   V2-2 Data: only rows with observed = TRUE enter the posterior; placebo rows (obs$placebo) form arm 1.
#   V2-3 Goal: the paper's MED target mu_placebo + Delta is re-expressed as the absolute goal cfg$p_goal (0.50)
#        in both the allocation (per-draw arm closest to p_goal) and the final selection. Tune option
#        goal = "relative" restores the paper's placebo-relative target mu_placebo + delta (delta = 0.2).
#   V2-4 Selection: rec = "med" (paper): the kept, open active level whose PAVA'd posterior mean is closest to the
#        target; rec = "lowest": the lowest kept, open active level with posterior mean >= target, else NA.
#        poc_gate (cf_dr) as in the paper; cf_dr = NA switches the gate off (the trial engine's go test remains).
#   V2-5 Safety: own_safety = FALSE. BQD's own placebo-relative toxicity drop is kept in addition to the shared
#        rule; levels with cfg$open = FALSE get allocation 0 and cannot be recommended.
#   V2-6 Early stop: when no active level is admissible (the authors' break), next_dose returns stop = TRUE
#        (the engine_v2 stop signal; accrual ends), sets state$stopped and recommend gives NA (the paper's
#        trial ends with no selection). Harnesses without a stop signal receive the lowest open level for the
#        remaining patients (the stop stays sticky). recommend returns info = (bqd_stop, bqd_poc, bqd_nkept).
#
# V2.3: recommendation over eligible levels only (cfg$elig); tune grid with C_dr in {0.991, 0.975, 0.995, 0.999,
#   off}, 20 settings.
# Constants (tune_grid). Paper defaults = the authors' binary run (QS L17-L24): cf_tox = cf_fu = 0.9,
# cf_dr = 0.991, w = 1, tau = 0.5, pi_up = 0.3, tox_cut = 0.25, delta = 0.2, n_post = 1000, rec = "med".
# Also included: the paper text's C_E = 0.7 and w = 2 (paper L61).
# V3 copy (designs/v3/bqd_v3.R; designs/base/bqd_v2.R is unchanged): recommend also returns v3stat (rows:
#   rec "med", "lowest"): the PoC statistic at the level that variant picks; the selection at PoC cut-off c holds
#   if statistic > c (c = 0: gate off). The returned dose is the V2.3 one; learning unchanged.

source("designs/base/bqd.R")

bqd2_defaults <- list(n_post = 1000, cf_tox = 0.9, cf_fu = 0.9, cf_dr = 0.991, pi_up = 0.3, tox_cut = 0.25,
                      add_w = 0, w = 1, tau = 0.5, delta = 0.2, rec = "med", goal = "absolute")

# option lookup: cfg$tune, then cfg$bqd, then the paper default
bqd2_opt <- function(cfg, name) {
  for (src in list(cfg$tune, cfg$bqd)) if (!is.null(src) && name %in% names(src)) return(src[[name]])
  bqd2_defaults[[name]]
}

bqd2_tune_grid <- local({
  g <- list()
  add <- function(...) g[[length(g) + 1L]] <<- modifyList(bqd2_defaults, list(...))
  add(label = "paper")                                                   # paper defaults (first entry)
  ## V2.3: PoC cut-offs 0.995 and 0.999 added (stricter than the paper's 0.991, which was
  ## calibrated for N = 160); to stay within 20 settings the V2.2 settings tau1, tau0, relative_lowest_droff and the
  ## cf_dr-off settings with cf_fu 0.8 (none met the false-selection limit) are dropped.
  for (rec in c("med", "lowest")) for (cf_dr in list(0.991, 0.975, 0.995, 0.999, NA)) for (cf_fu in c(0.9, 0.8)) {
    if (rec == "med" && identical(cf_dr, 0.991) && cf_fu == 0.9) next   # = paper defaults
    if (is.na(cf_dr) && cf_fu == 0.8) next
    add(rec = rec, cf_dr = cf_dr, cf_fu = cf_fu,
        label = sprintf("%s_dr%s_fu%s", rec, ifelse(is.na(cf_dr), "off", cf_dr), cf_fu))
  }
  add(cf_fu = 0.7, w = 2, label = "paper_text_CE0.7_w2")                 # constants of the paper text
  add(goal = "relative", label = "relative")                             # paper's placebo-relative target
  g
})
stopifnot(length(bqd2_tune_grid) <= 20)

bqd2_levels <- function(cfg) if (is.null(cfg$levels)) c(0.2, 0.4, 0.6, 0.8, 1.0) else sort(cfg$levels)
bqd2_open <- function(cfg, L) if (is.null(cfg$open)) rep(TRUE, L) else as.logical(cfg$open)

# Observed data -> posterior (arm 1 = placebo, arms 2..J = cfg$levels)
bqd2_analyse <- function(obs, cfg) {
  lev <- bqd2_levels(cfg); arms <- c(0, lev); J <- length(arms)
  if (!is.null(obs) && nrow(obs) > 0) {
    ok <- if (is.null(obs$observed)) rep(TRUE, nrow(obs)) else as.logical(obs$observed)
    ok <- ok & !is.na(obs$y) & !is.na(obs$tox)
    obs <- obs[ok, , drop = FALSE]
  }
  if (is.null(obs) || nrow(obs) == 0) {
    cn <- list(n = numeric(J), m = numeric(J), n0 = numeric(J), s0 = numeric(J), n1 = numeric(J), s1 = numeric(J))
    n_obs <- 0
  } else {
    pl <- if (is.null(obs$placebo)) obs$dose == 0 else as.logical(obs$placebo)
    arm <- vapply(obs$dose, function(d) which.min(abs(arms - d)), integer(1)); arm[pl] <- 1L
    cn <- bqd_counts(arm, obs$y, obs$tox, J); n_obs <- nrow(obs)
  }
  an <- bqd_analyse(cn, bqd2_opt(cfg, "n_post"), bqd2_opt(cfg, "pi_up"), bqd2_opt(cfg, "cf_tox"),
                    bqd2_opt(cfg, "cf_fu"))
  list(cn = cn, an = an, n_obs = n_obs, arms = arms, lev = lev)
}

rule_A_bqd <- list(
  name = "bqd",
  when = "stage",
  own_safety = FALSE,
  tune_grid = bqd2_tune_grid,
  init = function(cfg) list(stopped = FALSE, n_calls = 0L, history = list()),
  next_dose = function(obs, state, n_next, cfg) {
    lev <- bqd2_levels(cfg); L <- length(lev); open <- bqd2_open(cfg, L)
    state$n_calls <- state$n_calls + 1L
    lowest_open <- if (any(open)) lev[min(which(open))] else lev[1]
    if (state$stopped) {
      dose <- rep(lowest_open, n_next); P <- NA
    } else {
      a <- bqd2_analyse(obs, cfg)
      if (a$n_obs == 0 || sum(a$cn$n[-1]) == 0) {                 # stage 1: equal allocation over open levels
        cnt <- bqd_equal_counts(n_next, open); P <- cnt / n_next
      } else {
        an <- a$an
        adm <- as.numeric(an$keep_tox == 1 & an$keep_eff == 1 & c(TRUE, open))
        if (sum(adm[-1]) == 0) {
          state$stopped <- TRUE; cnt <- NULL; P <- NA
        } else {
          tgt <- if (bqd2_opt(cfg, "goal") == "relative") "delta" else cfg$p_goal
          Pall <- bqd_alloc(adm, an$PI, an$MU, bqd2_opt(cfg, "tox_cut"), bqd2_opt(cfg, "add_w"),
                            bqd2_opt(cfg, "w"), bqd2_opt(cfg, "tau"), 0.25, tgt, bqd2_opt(cfg, "delta"))
          P <- Pall[-1]; P[!open | adm[-1] == 0] <- 0
          if (sum(P) == 0) P <- as.numeric(open & adm[-1] == 1)
          P <- P / sum(P)
          cnt <- c(rmultinom(1, n_next, P))
        }
      }
      if (state$stopped) dose <- rep(lowest_open, n_next)
      else { dose <- rep(lev, cnt); dose <- dose[sample.int(length(dose))] }
    }
    state$history[[length(state$history) + 1L]] <- list(n_obs = if (is.null(obs)) 0 else nrow(obs), P = P,
                                                        stopped = state$stopped)
    list(dose = as.numeric(dose), stop = state$stopped, state = state)
  },
  recommend = function(obs, state, cfg) {
    lev0 <- bqd2_levels(cfg); st <- matrix(NA_real_, 2L, length(lev0))
    if (state$stopped) return(list(dose = NA_real_, state = state, v3stat = st,
                                   info = list(bqd_stop = TRUE, bqd_poc = NA, bqd_nkept = 0)))
    a <- bqd2_analyse(obs, cfg); lev <- a$lev; L <- length(lev); open <- bqd2_open(cfg, L)
    if (a$n_obs == 0) return(list(dose = NA_real_, state = state, v3stat = st,
                                  info = list(bqd_stop = FALSE, bqd_poc = NA, bqd_nkept = 0)))
    an <- a$an
    kept <- as.numeric(an$keep_tox == 1 & an$keep_eff == 1 & c(TRUE, open))
    sel <- bqd_select(an, kept, bqd2_opt(cfg, "delta"), bqd2_opt(cfg, "tox_cut"), bqd2_opt(cfg, "add_w"),
                      bqd2_opt(cfg, "w"))
    cf_dr <- bqd2_opt(cfg, "cf_dr")
    poc <- if (is.na(cf_dr)) NA else bqd_poc(an, cf_dr)
    ## V3: the PoC statistic (largest posterior P(mu_j > mu_placebo) over the active arms, as bqd_poc); PoC passes
    ## at cut-off c if it is > c (c = 0 or below: no gate)
    poc_stat <- max(colMeans(an$MU[, -1, drop = FALSE] > an$MU[, 1]))
    tgt <- if (bqd2_opt(cfg, "goal") == "relative") sel$mu[1] + bqd2_opt(cfg, "delta") else cfg$p_goal
    el <- cfg$elig; if (is.null(el) || length(el) != L) el <- rep(TRUE, L)
    ## kept, open, tried and (V2.3) eligible: >= 3 observed rule patients (cfg$elig)
    act <- which(kept[-1] == 1 & a$cn$n[-1] > 0 & as.logical(el))
    state$final <- list(kept = kept, mu = sel$mu, pi = sel$pi, poc = poc, target = tgt)
    inf <- list(bqd_stop = FALSE, bqd_poc = as.logical(poc), bqd_nkept = sum(kept[-1]))
    mu_act <- sel$mu[-1]
    pick <- function(rec) {
      if (length(act) == 0) return(NA_integer_)
      if (rec == "med") { dist <- abs(mu_act[act] - tgt); act[min(which(dist == min(dist)))] }
      else { ok <- act[mu_act[act] >= tgt]; if (length(ok)) min(ok) else NA_integer_ }
    }
    for (v in 1:2) { jv <- pick(c("med", "lowest")[v]); if (!is.na(jv)) st[v, jv] <- poc_stat }
    if ((!is.na(poc) && !poc) || length(act) == 0) return(list(dose = NA_real_, state = state, v3stat = st, info = inf))
    j <- pick(bqd2_opt(cfg, "rec"))
    list(dose = if (is.na(j)) NA_real_ else lev[j], state = state, v3stat = st, info = inf)
  }
)
