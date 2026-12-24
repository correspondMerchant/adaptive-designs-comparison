# rarlisted_v2.R -- response-adaptive randomization among 3 pre-listed doses / packages, V2 interface
#
# Paper: Heath A, Yaskina M, Pechlivanoglou P, Rios J, Offringa M, Klassen TP, Poonai N, Pullenayegum E.
#   "A Bayesian response-adaptive dose finding and comparative effectiveness trial." arXiv:2006.06739v2 (2020).
#   Record R0700. V1 implementation and its acceptance test: rarlisted.R, accept_rarlisted.R (unchanged; PASS).
#   This file follows and. It is self-contained (helpers are copied
#   with the prefix rar2_), so it does not need rarlisted.R. It defines rule_A_rarlisted and rule_B_rarlisted;
#   trial engines must source THIS file for V2 runs (rarlisted.R holds the V1 objects of the same name).
#
# The method (unchanged from V1): ratios start at 1/3 each; at each interim the
#   ratio of listed option i is P(p_i = max_k p_k | data); ratios <= gamma are set to 0 and the rest
#   renormalised, a pruned option can return later; gamma = 0.05. Posteriors: independent
#   Beta(1, 1) per listed option, P(best) by 1-D quadrature (V1 approximation of the saturated log-logistic model,
#   checked against Table 3 of the paper in accept_rarlisted.R).
#
# V2 CHANGES (stated):
#   V2-1 Set A listed levels: low, middle and high of the 5 manufactured levels, 0.2 / 0.6 / 1.0, as in the paper
#        (three listed combinations spanning the range). Option cfg$doses (must be values of cfg$levels).
#   V2-2 Control share: the paper's fixed control share R0 = 0.4 with an independent control/active draw
#         is REPLACED by the trial engine placebo share (every 5th enrolled patient = 20%, dose 0). The rule
#        only allocates the other 80%; its step (a) is dropped. Placebo data are not used by the rule (the paper's
#        allocation does not use the control arm either).
#   V2-3 Interims: the paper has 6 periods (interims after 150, 200, 250, 300, 350 of 410, then final).
#        V2.3: the rule declares these period sizes as stage_frac = c(150, 50, 50, 50, 50, 60) / 410 (Set A engine
#        reads it; with 80 rule patients: 29, 10, 10, 10, 10, 11). V2.2 used n_stages = 6 equal stages.
#   V2.3 eligibility: the recommendation is restricted to eligible listed levels (cfg$elig, >= 3 observed rule
#        patients at the level).
#   V2-4 Shared safety rule and cfg$open (own_safety = FALSE). cfg$open is a prefix of cfg$levels (a closed level
#        closes all higher ones; no skipping). From obs (all enrolled non-placebo rows, observed or not) the rule
#        tells apart the two reasons a listed level may be shut:
#          - toxicity: cap k_open <= index of the highest level tried -> listed levels above the cap get ratio 0
#            and cannot be recommended (as max_safe in V1);
#          - no-skipping: cap = highest tried + 1 -> the listed level stays in the allocation; a patient randomized
#            to it receives the highest open level below it ("bridging" level, e.g. 0.4 or 0.8).
#        Default bridge = "strict": doses are always in cfg$open at the decision time (interface contract), so a
#        listed level can be first reached one level per stage. Option bridge = "within" lets the bridging climb
#        within a stage, one level per patient in enrolment order (no skipping per patient); it is not the default
#        because it returns levels that are shut at the decision time.
#        Patients on bridging levels do not enter the listed-option posteriors (they are not one of the listed
#        options); only observed outcomes (observed = TRUE) are used.
#   V2-5 Common goal (as V1 C1): recommend returns the CHEAPEST listed level that is not closed for toxicity,
#        has observed patients and has posterior mean >= cfg$p_goal (0.50), or NA. rec_rule = "prob" uses
#        P(p >= p_goal | data) >= rec_prob instead. The trial engine then applies the go test vs concurrent placebo.
#   V2-6 Set B listed packages: low, middle, high of the bounds, lower + f (upper - lower) for f = 0, 0.5, 1
#        (component 2 rounded to whole visits): with the V1 bounds (1, 1)-(5, 40) these are 1/1, 3/20, 5/40.
#        This mirrors the Set A choice (V1 used f = 0.25, 0.5, 0.75; still available via cfg$pkg_frac).
#        Centers of a stage are split by the pruned ratios (largest remainder, random ties). Control centers are
#        the trial engine's. Centers are matched to the listed package by the ASSIGNED levels (columns rec1/rec2 when
#        present), else by nearest DELIVERED levels on the range-scaled scale (fidelity loss would otherwise move
#        centers between packages).
#
# tune_grid (20 settings, cfg$tune): gamma in {0.05 (paper), 0.10, 0.20, 0.30} x recommendation threshold in
#   {posterior mean >= p_goal (default), P(p >= p_goal) >= 0.6, 0.7, 0.8, 0.9}. Setting 1 = paper defaults.
#   Options are looked up in cfg$tune first, then cfg, then the default.
# V3 copy (designs/v3/rarlisted1d_v3.R; designs/base/rarlisted_v2.R is unchanged): rule_A_rarlisted's
#   recommend also returns v3stat (rows: P(p >= p_goal | data), posterior mean) at the candidate listed levels,
#   so the selection can be re-applied at any rec_prob (row 1 >= c) or margin (row 2 >= p_goal + c). Learning
#   unchanged.

`%||%` <- function(a, b) if (is.null(a)) b else a

rar2_opt <- function(cfg, name, default) {
  if (!is.null(cfg$tune) && !is.null(cfg$tune[[name]])) return(cfg$tune[[name]])
  if (!is.null(cfg[[name]])) return(cfg[[name]])
  default
}

rar2_beta_post <- function(s, n, prior = c(1, 1)) cbind(a = prior[1] + s, b = prior[2] + n - s)

# P(arm i has the largest success probability), independent Beta posteriors (quadrature; draws if n_draws > 0)
rar2_pbest <- function(ab, n_draws = 0L) {
  K <- nrow(ab)
  if (K == 1L) return(1)
  if (n_draws > 0L) {
    dr <- vapply(seq_len(K), function(i) rbeta(n_draws, ab[i, 1], ab[i, 2]), numeric(n_draws))
    return(tabulate(max.col(dr, ties.method = "random"), nbins = K) / n_draws)
  }
  pb <- vapply(seq_len(K), function(i) {
    f <- function(x) {
      v <- dbeta(x, ab[i, 1], ab[i, 2])
      for (k in setdiff(seq_len(K), i)) v <- v * pbeta(x, ab[k, 1], ab[k, 2])
      v
    }
    out <- tryCatch(integrate(f, 0, 1, rel.tol = 1e-8, subdivisions = 500L)$value, error = function(e) NA_real_)
    if (is.na(out)) out <- mean(f((seq_len(20000) - 0.5) / 20000))
    out
  }, numeric(1))
  pb / sum(pb)
}

# P(arm i is the cheapest arm with p >= p_goal); arms sorted cheapest first (non-default alloc = "goal")
rar2_pgoal_cheapest <- function(ab, p_goal) {
  q <- pbeta(p_goal, ab[, 1], ab[, 2], lower.tail = FALSE)
  K <- length(q); w <- numeric(K); nonreach <- 1
  for (i in seq_len(K)) { w[i] <- nonreach * q[i]; nonreach <- nonreach * (1 - q[i]) }
  if (sum(w) <= 0) return(rep(1 / K, K))
  w / sum(w)
}

# Allocation ratios over the `active` arms with pruning at gamma
rar2_weights <- function(s, n, active, cfg) {
  K <- length(s); r <- numeric(K)
  if (!any(active)) return(r)
  if (sum(n[active]) == 0) { r[active] <- 1 / sum(active); return(r) }
  ab <- rar2_beta_post(s[active], n[active], rar2_opt(cfg, "prior", c(1, 1)))
  w <- if (rar2_opt(cfg, "alloc", "best") == "goal") rar2_pgoal_cheapest(ab, cfg$p_goal)
       else rar2_pbest(ab, rar2_opt(cfg, "n_draws", 0L))
  w[w <= rar2_opt(cfg, "gamma", 0.05)] <- 0                 #
  if (sum(w) <= 0) w <- rep(1, length(w))
  r[active] <- w / sum(w)
  r
}

# Recommendation among listed arms (sorted cheapest first); `ok` = allowed arms
rar2_recommend_idx <- function(s, n, ok, cfg) {
  ab <- rar2_beta_post(s, n, rar2_opt(cfg, "prior", c(1, 1)))
  pm <- ab[, 1] / (ab[, 1] + ab[, 2])
  ok <- ok & n > 0
  rule <- rar2_opt(cfg, "rec_rule", "mean")
  if (rule == "best") { if (!any(ok)) return(NA_integer_); return(which(ok)[which.max(pm[ok])]) }
  hit <- if (rule == "prob") pbeta(cfg$p_goal, ab[, 1], ab[, 2], lower.tail = FALSE) >= rar2_opt(cfg, "rec_prob", 0.7)
         else pm >= cfg$p_goal
  idx <- which(ok & hit)
  if (length(idx)) idx[1] else NA_integer_
}

rar2_tune_grid <- local({
  g <- list()
  for (gm in c(0.05, 0.10, 0.20, 0.30)) {
    g[[length(g) + 1L]] <- list(gamma = gm, rec_rule = "mean", rec_prob = NA_real_)
    for (rp in c(0.6, 0.7, 0.8, 0.9)) g[[length(g) + 1L]] <- list(gamma = gm, rec_rule = "prob", rec_prob = rp)
  }
  g
})

# ------------------------------------------------------------------------------------------------
# Set A V2
# ------------------------------------------------------------------------------------------------
rar2_levels <- function(cfg) cfg$levels %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
rar2_lev_idx <- function(d, lev) vapply(d, function(x) which.min(abs(lev - x)), integer(1))

# Safety bookkeeping at a decision: k_open (highest open level index), h (highest level index tried),
# tox_cap (listed levels above this index are closed for toxicity; length(lev) if none)
rar2_caps <- function(obs, cfg) {
  lev <- rar2_levels(cfg); L <- length(lev)
  open <- cfg$open %||% rep(TRUE, L)
  k_open <- if (any(open)) max(which(open)) else 0L
  h <- 0L
  if (!is.null(cfg$start) && length(cfg$start) == 1L) h <- rar2_lev_idx(cfg$start, lev)   # start counts as given
  if (!is.null(obs) && nrow(obs) > 0) {
    pl <- if (is.null(obs$placebo)) obs$dose <= 1e-12 else as.logical(obs$placebo)
    d <- obs$dose[!pl & !is.na(obs$dose) & obs$dose > 1e-12]
    if (length(d)) h <- max(h, rar2_lev_idx(d, lev))
  }
  tox_cap <- if (k_open < L && k_open <= h) k_open else L
  list(lev = lev, L = L, k_open = k_open, h = h, tox_cap = tox_cap)
}

rar2_counts_A <- function(obs, doses) {
  K <- length(doses); s <- n <- numeric(K)
  if (is.null(obs) || !nrow(obs)) return(list(s = s, n = n))
  pl <- if (is.null(obs$placebo)) obs$dose <= 1e-12 else as.logical(obs$placebo)
  seen <- if (is.null(obs$observed)) !is.na(obs$y) else (as.logical(obs$observed) & !is.na(obs$y))
  o <- obs[!pl & seen, , drop = FALSE]
  for (k in seq_len(K)) {
    m <- abs(o$dose - doses[k]) < 1e-9
    s[k] <- sum(o$y[m]); n[k] <- sum(m)
  }
  list(s = s, n = n)
}

rule_A_rarlisted <- list(
  name = "rarlisted",
  when = "stage",
  n_stages = 6L,
  ## V2.3: the paper's period sizes, first update after 150 of 410
  ## patients (fraction 0.366), then every 50, final period 60; the engine reads stage_frac.
  stage_frac = c(150, 50, 50, 50, 50, 60) / 410,
  own_safety = FALSE,
  tune_grid = rar2_tune_grid,
  init = function(cfg) {
    lev <- rar2_levels(cfg)
    doses <- sort(lev[rar2_lev_idx(rar2_opt(cfg, "doses", c(0.2, 0.6, 1.0)), lev)])
    list(doses = doses, idx = rar2_lev_idx(doses, lev), r = rep(1 / length(doses), length(doses)),
         history = list())
  },
  next_dose = function(obs, state, n_next, cfg) {
    cp <- rar2_caps(obs, cfg); lev <- cp$lev
    if (n_next <= 0) return(list(dose = numeric(0), state = state))
    if (cp$k_open == 0L) return(list(dose = rep(lev[1], n_next), state = state))   # trial engine stops the trial
    cn <- rar2_counts_A(obs, state$doses)
    active <- state$idx <= cp$tox_cap
    if (!any(active)) active[1] <- TRUE
    r <- rar2_weights(cn$s, cn$n, active, cfg)
    arm <- sample.int(length(r), n_next, replace = TRUE, prob = r)
    within <- rar2_opt(cfg, "bridge", "strict") == "within"
    h <- cp$h; di <- integer(n_next)
    for (k in seq_len(n_next)) {
      cap <- if (within) min(cp$tox_cap, max(cp$k_open, h + 1L)) else cp$k_open
      di[k] <- min(state$idx[arm[k]], cap)
      h <- max(h, di[k])
    }
    state$r <- r
    state$history[[length(state$history) + 1L]] <- list(n_obs = sum(cn$n), r = r, k_open = cp$k_open,
                                                         n_bridge = sum(di != state$idx[arm]))
    list(dose = lev[di], state = state)
  },
  recommend = function(obs, state, cfg) {
    cp <- rar2_caps(obs, cfg)
    cn <- rar2_counts_A(obs, state$doses)
    el <- cfg$elig; if (is.null(el) || length(el) != cp$L) el <- rep(TRUE, cp$L)
    ## V2.3: listed levels that are also eligible (>= 3 observed rule patients, cfg$elig)
    okl <- state$idx <= cp$tox_cap & as.logical(el)[state$idx]
    i <- rar2_recommend_idx(cn$s, cn$n, okl, cfg)
    ## V3: v3stat rows P(p >= p_goal | data) and posterior mean, at the candidate listed levels (full level index)
    ab <- rar2_beta_post(cn$s, cn$n, rar2_opt(cfg, "prior", c(1, 1)))
    cand <- okl & cn$n > 0
    st <- matrix(NA_real_, 2L, cp$L)
    st[1, state$idx[cand]] <- pbeta(cfg$p_goal, ab[cand, 1], ab[cand, 2], lower.tail = FALSE)
    st[2, state$idx[cand]] <- ab[cand, 1] / (ab[cand, 1] + ab[cand, 2])
    list(dose = if (is.na(i)) NA_real_ else state$doses[i], state = state, v3stat = st)
  }
)

# ------------------------------------------------------------------------------------------------
# Set B V2
# ------------------------------------------------------------------------------------------------
rar2_packages <- function(cfg) {
  P <- rar2_opt(cfg, "packages", NULL)
  if (!is.null(P)) return(as.matrix(P))
  f <- rar2_opt(cfg, "pkg_frac", c(0, 0.5, 1))
  cbind(cfg$lower[1] + f * (cfg$upper[1] - cfg$lower[1]),
        round(cfg$lower[2] + f * (cfg$upper[2] - cfg$lower[2])))
}

rar2_split_centres <- function(r, n_centres, how = "round") {
  K <- length(r)
  if (how == "random") return(as.vector(rmultinom(1, n_centres, r)))
  e <- n_centres * r; m <- floor(e); rem <- n_centres - sum(m)
  if (rem > 0) { ord <- order(-(e - m), runif(K)); m[ord[seq_len(rem)]] <- m[ord[seq_len(rem)]] + 1 }
  m
}

rar2_counts_B <- function(obs, state, cfg) {
  K <- nrow(state$packages); s <- n <- numeric(K)
  if (is.null(obs) || !nrow(obs)) return(list(s = s, n = n))
  o <- obs[is.na(obs$arm) | obs$arm != "ctl", , drop = FALSE]
  if (!is.null(o$observed)) o <- o[as.logical(o$observed), , drop = FALSE]
  o <- o[!is.na(o$y) & !is.na(o$n), , drop = FALSE]
  if (!nrow(o)) return(list(s = s, n = n))
  X <- if (!is.null(o$rec1) && !is.null(o$rec2)) cbind(o$rec1, o$rec2) else cbind(o$x1, o$x2)
  sc <- cfg$upper - cfg$lower
  d <- vapply(seq_len(K), function(k) ((X[, 1] - state$packages[k, 1]) / sc[1])^2 +
                                      ((X[, 2] - state$packages[k, 2]) / sc[2])^2, numeric(nrow(o)))
  j <- max.col(-matrix(d, nrow = nrow(o)), ties.method = "first")
  s <- vapply(seq_len(K), function(k) sum(o$y[j == k]), numeric(1))
  n <- vapply(seq_len(K), function(k) sum(o$n[j == k]), numeric(1))
  list(s = s, n = n)
}

rule_B_rarlisted <- list(
  name = "rarlisted",
  n_stages_needed = 3L,
  # V2.3: the paper's first update comes after 150 of 410 patients; the rule declares the
  # stage-1 share of the intervention centers (the rest split equally), read by the Set B engine. Main design
  # 24 centers: 9, 8, 7 (V2.2: 8, 8, 8). A scenario that fixes its own stage-1 share (BS6) keeps it.
  stage1_frac = 150 / 410,
  tune_grid = rar2_tune_grid,
  init = function(cfg) {
    P <- rar2_packages(cfg); cost <- as.vector(P %*% cfg$cost)
    o <- order(cost)
    list(packages = P[o, , drop = FALSE], cost = cost[o], r = rep(1 / nrow(P), nrow(P)), history = list())
  },
  next_packages = function(obs, state, n_centres, cfg) {
    cn <- rar2_counts_B(obs, state, cfg)
    K <- nrow(state$packages)
    r <- rar2_weights(cn$s, cn$n, rep(TRUE, K), cfg)
    m <- rar2_split_centres(r, n_centres, rar2_opt(cfg, "alloc_centres", "round"))
    idx <- rep(seq_len(K), m); idx <- idx[sample.int(length(idx))]
    state$r <- r
    state$history[[length(state$history) + 1L]] <- list(n_obs = sum(cn$n), r = r, m = m)
    list(x = state$packages[idx, , drop = FALSE], state = state)
  },
  recommend = function(obs, state, cfg) {
    cn <- rar2_counts_B(obs, state, cfg)
    i <- rar2_recommend_idx(cn$s, cn$n, rep(TRUE, nrow(state$packages)), cfg)
    list(x = if (is.na(i)) NA else as.vector(state$packages[i, ]), state = state)
  }
)
