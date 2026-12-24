# cei_v2.R -- constrained-EI Bayesian optimization (R0031, Willard, Golchi, Moodie 2026) on the V2 interface.
# Two-drug table only: object rule_A2_cei. Builds on cei.R (its GP,
# importance-weighted theta posterior, integrated cEI and p(d_opt) code is reused unchanged; cei.R is not edited).
#
# V2 changes against the V1 Set A rule (rule_A_cei in cei.R):
#   V1. Doses are the trial engine's two-drug grid cfg$levels2 (5 x 5 main): next_dose returns an n x 2 matrix of rows
#       of cfg$levels2; recommend returns c(d1, d2) or NA. The candidate set is exactly those pairs (no 0.25 grid).
#   V2. Placebo patients (obs$placebo = TRUE, allocated by the trial engine) enter both GPs as data at (0, 0), so the
#       data-based linear prior mean (C2 of cei.R) and the GP borrow the concurrent placebo rate. (0, 0) is never a
#       candidate unless it is a row of cfg$levels2. cfg$cei_use_placebo = FALSE drops them.
#   V3. Only rows with observed = TRUE (and non-missing y and tox) are used (delay, dropout).
#   V4. own_safety = TRUE: the shared safety rule is not applied; the rule keeps its own (the paper's) safety:
#       (a) the cEI weights by P(g <= g_dagger) (eq. 7), g_dagger = cfg$tox_limit (0.30);
#       (b) the time-based box A_t = [0, max(rho (t + 1), start)]^2 (eq. 5), no level outside the box is given;
#       (c) the paper's toxicity stop with a level gamma that the paper does not give: a pair may be
#           given only if P(safe) >= 1 - cei_gamma (cei_gamma = 0.80, the same cut as the shared rule's
#           P(tox > limit) > 0.80); if no pair in the box qualifies, the lowest-cost pair is given only if it
#           qualifies, otherwise the rule stops (stop = TRUE, dose = lowest-cost pair, recommend gives NA);
#       (d) recommendation needs P(safe) >= cei_psafe (0.8, as V1 C3).
#       If the trial engine still passes cfg$open2 (logical over the rows of cfg$levels2) it is respected as well.
#   V5. Common goal of: absolute p_goal = cfg$p_goal (0.50). Recommend = cheapest pair (cost d1 + d2,
#       ties: smaller |d1 - d2|, then smaller d1) with posterior mean response >= p_goal and P(safe) >= cei_psafe.
#   V6. Importance draws: S0 = 2000 prior draws per trial (acceptance: 2000 gave |z| 1.4 against the paper's PCS,
#       500 gave 2.97), S = 200 resampled draws per decision (as the acceptance run).
#   V7. Start: cfg$start2 (or cfg$start, recycled to 2) snapped to the nearest candidate pair; if neither is given,
#       the lowest-cost pair. Until 2 non-placebo outcomes are observed the previous pair is repeated.
#   Unchanged: C1 (f = -y, g = tox as Gaussian outcomes), C2 (linear data-based prior mean), C7 (sd floor 0.25),
#       entropy stop off (delta = -1, as the paper's simulation study).
#
# tune_grid (<= 20 settings of the rule's own constants; setting 1 = paper's defaults with our V1 constants):
#   rho in {0.5 (paper), 0.25, 1} x cei_psafe in {0.8 (V1), 0.7, 0.9}, plus cei_mean = "constant" and
#   cei_gamma in {0.7, 0.9} at the defaults: 12 settings.
#   V2.2: settings 13-19 add cei_psafe 0.95 and the recommendation margin cei_margin in {0.05, 0.10} (x psafe
#   {0.8, 0.9, 0.95}) at rho 0.5, linear mean, gamma 0.8: 19 settings. Recommend-only constants (cei_psafe,
#   cei_margin) do not change the allocation; settings 1-12 behave exactly as in V2.
# V2.3, all settings:
#   (a) recommend only over ELIGIBLE pairs (engine mask cfg$eligible2: >= 3 rule patients with an observed outcome);
#   (b) toxicity stop only after 3 CONSECUTIVE failing looks (cei_stop_looks = 3, the paper's J + 1); a failing look
#       before that gives the lowest-cost open pair; a passing look resets the count;
#   (c) the box index counts only model-based decisions (k_box = fitted decisions so far + 1), not every call.
#   cei_legacy = TRUE restores (b) and (c) of V2.2 (used only to check that the old cells are reproduced).

`%||%` <- function(a, b) if (is.null(a)) b else a
if (!exists("cei_fit", mode = "function"))
  source("designs/base/cei.R")

cei2_tune_grid <- local({
  g <- list()
  for (rho in c(0.5, 0.25, 1)) for (ps in c(0.8, 0.7, 0.9))
    g[[length(g) + 1]] <- list(cei_rho = rho, cei_psafe = ps, cei_mean = "linear", cei_gamma = 0.8)
  g[[length(g) + 1]] <- list(cei_rho = 0.5, cei_psafe = 0.8, cei_mean = "constant", cei_gamma = 0.8)
  g[[length(g) + 1]] <- list(cei_rho = 0.5, cei_psafe = 0.8, cei_mean = "linear", cei_gamma = 0.7)
  g[[length(g) + 1]] <- list(cei_rho = 0.5, cei_psafe = 0.8, cei_mean = "linear", cei_gamma = 0.9)
  # V2.2: psafe 0.95 and a recommendation margin cei_margin (recommend needs posterior mean
  # response >= p_goal + cei_margin; absent = 0, the V2 rule). Settings 13-19, all at rho 0.5, linear, gamma 0.8.
  g[[length(g) + 1]] <- list(cei_rho = 0.5, cei_psafe = 0.95, cei_mean = "linear", cei_gamma = 0.8, cei_margin = 0)
  for (m in c(0.05, 0.10)) for (ps in c(0.8, 0.9, 0.95))
    g[[length(g) + 1]] <- list(cei_rho = 0.5, cei_psafe = ps, cei_mean = "linear", cei_gamma = 0.8, cei_margin = m)
  g
})

# constants: cfg$tune (chosen setting) first, then cfg itself, then defaults
cei2_par <- function(cfg, name, default) cfg$tune[[name]] %||% cfg[[name]] %||% default

# candidate pairs from cfg$levels2: a 2-column matrix / data.frame of pairs, a list of two level vectors, or
# one vector of per-drug levels.
cei2_levels <- function(cfg) {
  L <- cfg$levels2 %||% cfg$levels %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
  if (is.data.frame(L)) L <- as.matrix(L[, 1:2])
  if (is.matrix(L) && ncol(L) >= 2) G <- L[, 1:2, drop = FALSE]
  else if (is.list(L)) G <- as.matrix(expand.grid(d1 = L[[1]], d2 = L[[2]]))
  else G <- as.matrix(expand.grid(d1 = L, d2 = L))
  G <- matrix(as.numeric(G), ncol = 2, dimnames = list(NULL, c("d1", "d2")))
  G
}

# obs -> data.frame(d1, d2, y, tox, placebo) of the usable rows
cei2_obs <- function(obs, cfg) {
  if (is.null(obs) || !NROW(obs)) return(NULL)
  pl <- if (!is.null(obs$placebo)) as.logical(obs$placebo) else rep(FALSE, nrow(obs))
  pl[is.na(pl)] <- FALSE
  if (is.matrix(obs$dose) && ncol(obs$dose) >= 2) { d1 <- obs$dose[, 1]; d2 <- obs$dose[, 2] }
  else if (!is.null(obs$dose2)) { d1 <- obs$dose; d2 <- obs$dose2 }
  else if (!is.null(obs$d1)) { d1 <- obs$d1; d2 <- obs$d2 }
  else if (!is.null(obs$dose1)) { d1 <- obs$dose1; d2 <- obs$dose2 }
  else { d1 <- obs$dose; d2 <- obs$dose }
  d1 <- as.numeric(d1); d2 <- as.numeric(d2)
  d1[pl] <- 0; d2[pl] <- 0
  ob <- if (!is.null(obs$observed)) as.logical(obs$observed) else rep(TRUE, nrow(obs))
  ok <- !is.na(ob) & ob & !is.na(obs$y) & !is.na(obs$tox) & !is.na(d1) & !is.na(d2)
  if (!isTRUE(cei2_par(cfg, "cei_use_placebo", TRUE))) ok <- ok & !pl
  if (!any(ok)) return(NULL)
  data.frame(d1 = d1[ok], d2 = d2[ok], y = as.numeric(obs$y[ok]), tox = as.numeric(obs$tox[ok]), placebo = pl[ok])
}

cei2_order <- function(G, j) j[order(round(G[j, 1] + G[j, 2], 9), round(abs(G[j, 1] - G[j, 2]), 9), G[j, 1])]

# fit both GPs on the point set P and return cei_step on candidate indices A (indices in P)
cei2_fit_step <- function(o, state, cfg, A, seed_add = 0L) {
  P <- state$P
  idx <- vapply(seq_len(nrow(o)), function(i) which.min((P[, 1] - o$d1[i])^2 + (P[, 2] - o$d2[i])^2), 1L)
  fl <- cei2_par(cfg, "cei_sd_floor", 0.25)
  mt <- cei2_par(cfg, "cei_mean", "linear")
  ff <- cei_fit(idx, -o$y, cei_prior_mean(P, idx, -o$y, mt), state$draws$f, state$D, fl)
  fg <- cei_fit(idx, o$tox, cei_prior_mean(P, idx, o$tox, mt), state$draws$g, state$D, fl)
  cei_with_seed(state$seed + 1000L * state$k + seed_add,
                cei_step(ff, fg, A, cfg$tox_limit %||% 0.30, S = cei2_par(cfg, "cei_S", 200)))
}

cei2_open <- function(cfg, nc) {
  op <- cfg$open2
  if (is.null(op) || length(op) != nc) rep(TRUE, nc) else as.logical(op)
}

rule_A2_cei <- list(
  name = "cei", when = "cohort", own_safety = TRUE, two_drug = TRUE,
  tune_grid = cei2_tune_grid,
  init = function(cfg) {
    G <- cei2_levels(cfg)
    has0 <- any(abs(G[, 1]) < 1e-9 & abs(G[, 2]) < 1e-9)
    P <- if (has0) G else rbind(G, c(0, 0))          # point set of the GP: candidates + placebo point
    seed <- as.integer(cfg$tune$cei_seed %||% cfg$cei_seed %||% ((cfg$seed %||% 31L) %% 1e8))  # per-trial draws
    S0 <- cei2_par(cfg, "cei_S0", 2000)
    pri <- cei_priors[[cei2_par(cfg, "cei_prior", "sim")]]
    dr <- cei_with_seed(seed, list(f = cei_prior_draws(pri$f, 2, FALSE, S0), g = cei_prior_draws(pri$g, 2, FALSE, S0)))
    st <- cfg$start2 %||% cfg$start
    s0 <- if (is.null(st)) cei2_order(G, seq_len(nrow(G)))[1] else {
      st <- rep_len(as.numeric(st), 2); which.min((G[, 1] - st[1])^2 + (G[, 2] - st[2])^2) }
    list(k = 0L, G = G, P = P, nc = nrow(G), D = cei_dist(P), draws = dr, seed = seed, start = s0,
         last = s0, stopped = FALSE, n_fit = 0L, ess = NULL, H = numeric(0))
  },
  next_dose = function(obs, state, n_next, cfg) {
    G <- state$G; nc <- state$nc
    k <- state$k; state$k <- k + 1L
    o <- cei2_obs(obs, cfg)
    n_trt <- if (is.null(o)) 0L else sum(!o$placebo)
    legacy <- isTRUE(cei2_par(cfg, "cei_legacy", FALSE))  # TRUE = the V2.2 rule (reproduction checks only)
    if (!state$stopped && k > 0L && n_trt >= 2) {
      rho <- cei2_par(cfg, "cei_rho", 0.5)
      # V2.3: the box index counts only decisions that used data:
      # k_box = number of model-based decisions so far + 1 (V2.2: k = all next_dose calls, with or without data).
      kb <- if (legacy) k else state$n_fit + 1L
      up <- max(rho * kb, max(G[state$start, ]))
      box <- which(apply(G <= up + 1e-9, 1, all) & cei2_open(cfg, nc))   # admissible set A_t (eq. 5)
      low <- cei2_order(G, which(cei2_open(cfg, nc)))[1]
      if (!length(box)) box <- low
      sp <- cei2_fit_step(o, state, cfg, box)            # f* and cEI over the admissible set only
      state$n_fit <- state$n_fit + 1L; state$ess <- c(f = sp$ess_f, g = sp$ess_g); state$H <- c(state$H, sp$H)
      okp <- sp$psafe >= 1 - cei2_par(cfg, "cei_gamma", 0.8)
      if (any(okp)) {
        a <- which(okp); state$last <- box[a[which.max(sp$cei[a])]]; state$n_fail <- 0L
      } else {
        # V4(c) / V2.3: the paper stops when no dose qualifies at J + 1 = 3 CONSECUTIVE
        # looks; at a failing look before the third the lowest-cost open pair is given. V2.2 (legacy): stop at the
        # first failing look.
        state$n_fail <- (state$n_fail %||% 0L) + 1L
        state$last <- low
        if (legacy || state$n_fail >= cei2_par(cfg, "cei_stop_looks", 3L)) state$stopped <- TRUE
      }
    }
    d <- G[state$last, ]
    list(dose = matrix(rep(d, each = n_next), n_next, 2, dimnames = list(NULL, c("d1", "d2"))),
         state = state, stop = state$stopped)
  },
  recommend = function(obs, state, cfg) {
    G <- state$G; nc <- state$nc
    o <- cei2_obs(obs, cfg)
    inf <- list(stopped = state$stopped, ess_g = if (is.null(state$ess)) NA_real_ else unname(state$ess[["g"]]))
    if (state$stopped || is.null(o) || sum(!o$placebo) < 2) return(list(dose = NA, state = state, info = inf))
    sp <- cei2_fit_step(o, state, cfg, seq_len(nc), seed_add = 777L)
    # V2.3: only ELIGIBLE pairs (engine mask cfg$eligible2: >= 3 rule
    # patients with an observed outcome at the pair); no mask = every pair (the V2.2 rule).
    el <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nc); if (length(el) != nc) el <- rep(TRUE, nc)
    good <- which(-sp$mu_f >= cfg$p_goal + cei2_par(cfg, "cei_margin", 0) &
                  sp$psafe >= cei2_par(cfg, "cei_psafe", 0.8) & cei2_open(cfg, nc) & as.logical(el))
    state$rec_info <- list(resp = -sp$mu_f, psafe = sp$psafe, ess = c(f = sp$ess_f, g = sp$ess_g))
    if (!length(good)) return(list(dose = NA, state = state, info = inf))
    j <- cei2_order(G, good)[1]
    list(dose = as.numeric(G[j, ]), state = state, info = inf)
  }
)
