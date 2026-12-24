## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## ewoc2_v2.R -- rule_A2_ewoc2: R0483 (Jimenez & Tighiouart 2022, two cytotoxics, EWOC stage I + adaptive
## randomization along the MTD curve in stage II) on the Set A V2 interface, two-drug table only
## The statistical engine of ewoc2.R (sourced,
## not edited) is reused: toxicity posterior by self-normalized importance sampling over fixed prior draws,
## efficacy posterior by mode + adaptive multiple importance sampling, conditional EWOC quantiles, plug-in MTD
## curve, rejection sampling along the curve.
##
## V2 changes against rule_A_ewoc2 (ewoc2.R, mode "common")
##   W1. Doses are the trial engine's two-drug grid cfg$levels2 (main: 5 x 5, {0.2..., 1.0}^2; placebo (0, 0) is
##       allocated by the trial engine). The rule computes its continuous doses exactly as before and then ROUNDS EACH
##       COMPONENT TO THE NEAREST LEVEL of that drug (ties to the lower level; option rounding = "floor" rounds
##       down, which keeps EWOC's overdose control exact on the grid). next_dose returns an n x 2 matrix of rows of
##       cfg$levels2; recommend returns c(d1, d2) or NA. The rounded doses are the doses given, so the alternation
##       rule (X[p] == X[p-2]), the conditioning dose of the other drug and the +delta1 cap all use them.
##   W2. own_safety = TRUE: no shared safety rule. The rule's own safety is EWOC overdose control in stage I
##       (alpha-th quantile of the conditional MTD, cap +delta1 per step) and allocation on the estimated MTD curve
##       in stage II. Option stop_rules = TRUE adds the paper's stopping rules (stage I: P(piZ(0,0) > thZ + 0.1) >
##       0.5; stage II: P(overall DLT rate > thZ + 0.1) > 0.7 under Beta(0.5, 0.5); futility: max over the curve of
##       P(piE > theta_E) < 0.1); after a stop the rule gives the lowest pair, sets stop = TRUE and recommends NA.
##       By default they are off, as in the authors' simulation code. cfg$open2 (logical over rows of levels2) and
##       a closed2 matrix are respected if the trial engine passes them (all open with own_safety = TRUE).
##   W3. Data: only rows with observed = TRUE and non-missing y, tox enter the posteriors (delay, dropout).
##       Placebo patients enter both models at (0, 0) (they inform rho00 and b0); option use_placebo = FALSE.
##   W4. Sample sizes: n_act = number of non-placebo patients (N - floor(N / 5)); stage I = the first
##       2 ceiling(n1_frac n_act / 2) rule patients (n1_frac = 0.5 = the paper's N1 = N2), then stage II. Stage I
##       pairs continue past N1 while no rule patient's outcome is observed yet (long delay), because stage II
##       needs a fitted curve.
##   W5. theta_Z = cfg$tox_limit (0.30). Start: lowest pair (0.2, 0.2), the grid version of the paper's (0, 0);
##       option start = "cfg" uses cfg$start2 / cfg$start snapped to the grid.
##   W6. Common goal (absolute p_goal = cfg$p_goal, 0.50): candidate pairs are rows of levels2 with plug-in
##       P(DLT) <= theta_Z and (rec_stat) "plugin": plug-in P(resp) at the coefficient medians >= p_goal;
##       "mean": posterior mean P(resp) >= p_goal; "prob": P(piE >= p_goal | D) >= 0.5 (pointwise posterior
##       median >= p_goal); optionally only pairs with >= rec_min_n treated patients. Pick (rec_pick): "cheapest"
##       (d1 + d2, ties |d1 - d2| then d1) or "most_n" (most treated patients, ties cheapest). NA if none.
##   W7. Speed: M_tox = 20000 fixed prior draws (ESS fallback at 500 with 10000 adaptive draws), efficacy AMIS
##       3 rounds of 600 draws (accurate version: 100000; 4 x 2000). ewoc2_v2_check.R compares both on saved
##       decision snapshots. cfg$ewoc2_accurate = TRUE restores the accurate version.
##   Unchanged: alpha schedule of the authors' code (0.40, 0.45, 0.50; option alpha_text), delta1 = 0.2, stage II
##       rejection sampling with a private seed, priors, x grid of 101 points, theta_E = 0.15.
##
## tune_grid: 16 settings; setting 1 = the paper's/authors' constants with the W-changes above.

`%||%` <- function(a, b) if (is.null(a)) b else a
if (!exists("ewoc2_opts", mode = "function"))
  source("designs/base/ewoc2.R")

ewoc2v2_defaults <- list(label = "paper", alpha_text = FALSE, rounding = "nearest", n1_frac = 0.5,
                         rec_stat = "plugin", rec_pick = "cheapest", rec_min_n = 0, stop_rules = FALSE,
                         start = "lowest", use_placebo = TRUE)

ewoc2v2_tune_grid <- local({
  g <- list()
  add <- function(...) g[[length(g) + 1L]] <<- modifyList(ewoc2v2_defaults, list(...))
  add()                                                                   # paper / authors' constants
  add(label = "alpha_text", alpha_text = TRUE)                            # paper text: 0.25 rising to 0.50
  add(label = "floor", rounding = "floor")
  add(label = "n1_0.25", n1_frac = 0.25)
  add(label = "n1_0.75", n1_frac = 0.75)
  add(label = "rec_mean", rec_stat = "mean")
  add(label = "rec_prob", rec_stat = "prob")
  add(label = "most_n", rec_pick = "most_n")
  add(label = "min3", rec_min_n = 3)
  add(label = "min3_most_n", rec_min_n = 3, rec_pick = "most_n")
  add(label = "prob_min3", rec_stat = "prob", rec_min_n = 3)
  add(label = "mean_min3", rec_stat = "mean", rec_min_n = 3)
  add(label = "floor_min3", rounding = "floor", rec_min_n = 3)
  add(label = "stop_rules", stop_rules = TRUE)
  add(label = "start_cfg", start = "cfg")
  add(label = "alpha_text_min3_most_n", alpha_text = TRUE, rec_min_n = 3, rec_pick = "most_n")
  g
})
stopifnot(length(ewoc2v2_tune_grid) <= 20)

ewoc2v2_par <- function(cfg, name) {
  for (src in list(cfg$tune, cfg$ewoc2v2)) if (!is.null(src) && name %in% names(src)) return(src[[name]])
  ewoc2v2_defaults[[name]]
}

## grid of pairs (rows) and per-drug levels
ewoc2v2_levels <- function(cfg) {
  L <- cfg$levels2 %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
  if (is.data.frame(L)) L <- as.matrix(L[, 1:2])
  G <- if (is.matrix(L) && ncol(L) >= 2) L[, 1:2, drop = FALSE] else if (is.list(L))
    as.matrix(expand.grid(d1 = L[[1]], d2 = L[[2]])) else as.matrix(expand.grid(d1 = L, d2 = L))
  G <- matrix(as.numeric(G), ncol = 2, dimnames = list(NULL, c("d1", "d2")))
  list(G = G, v1 = sort(unique(G[, 1])), v2 = sort(unique(G[, 2])))
}
ewoc2v2_open <- function(cfg, G) {
  op <- cfg$open2
  if (!is.null(op) && length(op) == nrow(G)) return(as.logical(op))
  rep(TRUE, nrow(G))
}
ewoc2v2_order <- function(G, j) j[order(round(G[j, 1] + G[j, 2], 9), round(abs(G[j, 1] - G[j, 2]), 9), G[j, 1])]

snap1 <- function(v, lev, how) {
  vapply(v, function(z) {
    if (how == "floor") { k <- which(lev <= z + 1e-9); if (length(k)) lev[max(k)] else lev[1] }
    else lev[which.min(abs(lev - z) + 1e-12 * seq_along(lev))]
  }, numeric(1))
}
## snap a continuous pair to the grid; if the snapped pair is not an (open) row, take the open row that is not
## higher in either component with the largest total (fallback: nearest open row)
ewoc2v2_snap <- function(d1, d2, st, cfg) {
  how <- st$rounding; a <- snap1(d1, st$v1, how); b <- snap1(d2, st$v2, how)
  G <- st$G; op <- ewoc2v2_open(cfg, G)
  out <- matrix(NA_real_, length(a), 2)
  for (i in seq_along(a)) {
    j <- which(abs(G[, 1] - a[i]) < 1e-9 & abs(G[, 2] - b[i]) < 1e-9 & op)
    if (!length(j)) {
      k <- which(op & G[, 1] <= a[i] + 1e-9 & G[, 2] <= b[i] + 1e-9)
      j <- if (length(k)) k[which.max(G[k, 1] + G[k, 2])] else
        which(op)[which.min((G[op, 1] - a[i])^2 + (G[op, 2] - b[i])^2)]
    }
    out[i, ] <- G[j[1], ]
  }
  out
}

## obs -> data.frame(id, dose, dose2, y, tox, placebo) of the usable rows
ewoc2v2_obs <- function(obs, cfg) {
  e <- data.frame(id = integer(0), dose = numeric(0), dose2 = numeric(0), y = integer(0), tox = integer(0),
                  placebo = logical(0))
  if (is.null(obs) || !NROW(obs)) return(e)
  pl <- if (!is.null(obs$placebo)) as.logical(obs$placebo) else rep(FALSE, nrow(obs))
  pl[is.na(pl)] <- FALSE
  if (is.matrix(obs$dose) && ncol(obs$dose) >= 2) { d1 <- obs$dose[, 1]; d2 <- obs$dose[, 2] }
  else if (!is.null(obs$dose2)) { d1 <- obs$dose; d2 <- obs$dose2 }
  else if (!is.null(obs$d1)) { d1 <- obs$d1; d2 <- obs$d2 }
  else if (!is.null(obs$dose1)) { d1 <- obs$dose1; d2 <- obs$dose2 }
  else { d1 <- obs$dose; d2 <- obs$dose }
  d1 <- as.numeric(d1); d2 <- as.numeric(d2); d1[pl] <- 0; d2[pl] <- 0
  ob <- if (!is.null(obs$observed)) as.logical(obs$observed) else rep(TRUE, nrow(obs))
  ok <- !is.na(ob) & ob & !is.na(obs$y) & !is.na(obs$tox) & !is.na(d1) & !is.na(d2)
  if (!isTRUE(ewoc2v2_par(cfg, "use_placebo"))) ok <- ok & !pl
  if (!any(ok)) return(e)
  id <- if (!is.null(obs$id)) obs$id else seq_len(nrow(obs))
  data.frame(id = id[ok], dose = d1[ok], dose2 = d2[ok], y = as.integer(obs$y[ok]), tox = as.integer(obs$tox[ok]),
             placebo = pl[ok])
}
## all treated (non-placebo) rows, observed or not, for the per-pair counts
ewoc2v2_treated <- function(obs) {
  if (is.null(obs) || !NROW(obs)) return(matrix(numeric(0), 0, 2))
  pl <- if (!is.null(obs$placebo)) as.logical(obs$placebo) else rep(FALSE, nrow(obs))
  pl[is.na(pl)] <- FALSE
  D <- if (is.matrix(obs$dose) && ncol(obs$dose) >= 2) obs$dose[, 1:2, drop = FALSE] else
    if (!is.null(obs$dose2)) cbind(obs$dose, obs$dose2) else if (!is.null(obs$d1)) cbind(obs$d1, obs$d2) else
      cbind(obs$dose, obs$dose)
  D[!pl, , drop = FALSE]
}

ewoc2v2_init <- function(cfg) {
  acc <- isTRUE(cfg$ewoc2_accurate)
  sp <- if (acc) list() else list(M_tox = 20000, ess_min = 500, M_adapt = 10000, K_eff = 600, eff_iter = 3)
  if (is.list(cfg$ewoc2_post)) sp[names(cfg$ewoc2_post)] <- cfg$ewoc2_post   # posterior settings override (checks)
  opts <- do.call(ewoc2_opts, c(list(mode = "common", theta_Z = cfg$tox_limit %||% 0.30,
                                     alpha_text = isTRUE(ewoc2v2_par(cfg, "alpha_text")),
                                     seed = cfg$seed %||% 1), sp))
  lv <- ewoc2v2_levels(cfg)
  N <- cfg$N %||% 60
  n_act <- N - N %/% 5
  opts$N1 <- 2 * ceiling(ewoc2v2_par(cfg, "n1_frac") * n_act / 2)
  st <- list(opts = opts, X = numeric(0), Y = numeric(0), pending = NULL, tcache = NULL, eff_start = NULL,
             log = list(), n_decisions = 0, G = lv$G, v1 = lv$v1, v2 = lv$v2,
             rounding = ewoc2v2_par(cfg, "rounding"), stopped = FALSE, stop_reason = NA_character_)
  s0 <- if (identical(ewoc2v2_par(cfg, "start"), "cfg") && !is.null(cfg$start2 %||% cfg$start))
    rep_len(as.numeric(cfg$start2 %||% cfg$start), 2) else lv$G[ewoc2v2_order(lv$G, seq_len(nrow(lv$G)))[1], ]
  st$opts$start <- as.numeric(ewoc2v2_snap(s0[1], s0[2], st, cfg)[1, ])
  st
}

ewoc2v2_stop_check <- function(state, ob, post, stage) {
  o <- state$opts; thZ <- o$theta_Z
  if (stage == 1) {
    if (!is.null(post) && sum(post$w[pnorm(post$a0) > thZ + 0.1]) > o$delta_Z1) return("safety stage I")
  } else {
    tr <- ob[!ob$placebo, , drop = FALSE]
    if (nrow(tr) && pbeta(thZ + 0.1, 0.5 + sum(tr$tox), 0.5 + nrow(tr) - sum(tr$tox), lower.tail = FALSE) >
        o$delta_Z2) return("safety stage II")
  }
  NA_character_
}

ewoc2v2_next_dose <- function(obs, state, n_next, cfg) {
  o <- state$opts
  ob <- ewoc2v2_obs(obs, cfg)
  stops <- isTRUE(ewoc2v2_par(cfg, "stop_rules"))
  out <- matrix(numeric(0), 0, 2)
  post <- NULL
  low <- state$G[ewoc2v2_order(state$G, which(ewoc2v2_open(cfg, state$G)))[1], ]
  while (nrow(out) < n_next) {
    if (state$stopped) { out <- rbind(out, matrix(low, n_next - nrow(out), 2, byrow = TRUE)); break }
    k <- length(state$X)
    if (!is.null(state$pending)) {
      nd <- matrix(state$pending, 1); state$pending <- NULL
    } else if (k < o$N1 || sum(!ob$placebo) == 0) {       # stage I (also while nothing observed: W4)
      if (k == 0) {
        sn <- rbind(o$start, o$start)                      # patients 1-2 at the start pair
      } else {
        if (is.null(post)) {                               # (empty ob = prior: all weights equal)
          tp <- tox_posterior(ob, o, state$tcache); state$tcache <- tp$cache; post <- tp$post
          ps1 <- sum(post$w[pnorm(post$a0) > o$theta_Z + 0.1])
          state$log[[length(state$log) + 1]] <- list(n_obs = nrow(ob), ess_tox = post$ess, p_safety1 = ps1)
          if (stops && nrow(ob) > 0) { r <- ewoc2v2_stop_check(state, ob, post, 1)
            if (!is.na(r)) { state$stopped <- TRUE; state$stop_reason <- r; next } }
        }
        pr <- ewoc2_pair(state, post)                      # continuous EWOC doses (rounded doses as history)
        sn <- ewoc2v2_snap(pr[, 1], pr[, 2], state, cfg)
      }
      nd <- sn[1, , drop = FALSE]; state$pending <- sn[2, ]
    } else {
      if (stops) { r <- ewoc2v2_stop_check(state, ob, NULL, 2)
        if (!is.na(r)) { state$stopped <- TRUE; state$stop_reason <- r; next } }
      need <- n_next - nrow(out)
      s2 <- ewoc2_stage2_draw(state, ob, need); state <- s2$state
      if (stops) {                                         # futility along the current curve
        lg <- state$log[[length(state$log)]]
        ep <- eff_posterior(ob, o, state$eff_start)
        xg <- o$x_grid; yg <- pmin(pmax(mtd_curve(lg$med_tox, o$theta_Z, xg), 0), 1)
        if (max(post_prob_eff(ep, xg, yg, o$theta_E)) < o$delta_E0) {
          state$stopped <- TRUE; state$stop_reason <- "futility"; next }
      }
      sn <- ewoc2v2_snap(s2$d, s2$d2, state, cfg)
      state$X <- c(state$X, sn[, 1]); state$Y <- c(state$Y, sn[, 2])
      out <- rbind(out, sn)
      next
    }
    state$X <- c(state$X, nd[1, 1]); state$Y <- c(state$Y, nd[1, 2])
    out <- rbind(out, nd)
  }
  state$n_decisions <- state$n_decisions + 1
  dimnames(out) <- list(NULL, c("d1", "d2"))
  list(dose = out[seq_len(n_next), , drop = FALSE], state = state, stop = state$stopped)
}

ewoc2v2_recommend <- function(obs, state, cfg) {
  o <- state$opts; G <- state$G
  ob <- ewoc2v2_obs(obs, cfg)
  if (state$stopped || sum(!ob$placebo) < 2) return(list(dose = NA, state = state))
  tp <- tox_posterior(ob, o, state$tcache); med <- tox_medians(tp$post)
  oe <- o                                                  # W7: heavier efficacy fit, once per trial
  if (!isTRUE(cfg$ewoc2_accurate)) { oe$K_eff <- cfg$ewoc2_rec_K %||% 5000; oe$eff_iter <- 4 }
  ep <- eff_posterior(ob, oe, state$eff_start)
  rs <- ewoc2v2_par(cfg, "rec_stat"); pg <- cfg$p_goal %||% 0.5
  pe <- switch(rs,
    plugin = peff_b(ep$med, G[, 1], G[, 2]),
    mean = drop(pnorm(mm_t(eff_design(G[, 1], G[, 2]), ep$B)) %*% ep$w),
    prob = post_prob_eff(ep, G[, 1], G[, 2], pg),
    stop("unknown rec_stat ", rs))
  cut <- if (rs == "prob") 0.5 else pg
  pt <- pdlt_med(med, G[, 1], G[, 2])
  D <- ewoc2v2_treated(obs)
  n_at <- vapply(seq_len(nrow(G)), function(j) sum(abs(D[, 1] - G[j, 1]) < 1e-9 & abs(D[, 2] - G[j, 2]) < 1e-9),
                 numeric(1))
  ## V2.3: only ELIGIBLE pairs (engine mask cfg$eligible2: >= 3 rule patients with an observed
  ## outcome at the pair; this also settles review, treated vs observed counts). No mask = the V2.2 rule.
  el <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(G)); if (length(el) != nrow(G)) el <- rep(TRUE, nrow(G))
  ok <- which(pe >= cut - 1e-12 & pt <= o$theta_Z & n_at >= ewoc2v2_par(cfg, "rec_min_n") &
                ewoc2v2_open(cfg, G) & as.logical(el))
  state$rec_info <- list(pe = pe, pt = pt, n_at = n_at, ess_tox = tp$post$ess, ess_eff = ep$ess)
  if (!length(ok)) return(list(dose = NA, state = state))
  j <- if (ewoc2v2_par(cfg, "rec_pick") == "most_n") {
    oc <- ewoc2v2_order(G, ok); oc[which.max(n_at[oc])]
  } else ewoc2v2_order(G, ok)[1]
  list(dose = as.numeric(G[j, ]), state = state)
}

rule_A2_ewoc2 <- list(
  name = "ewoc2", when = "cohort", own_safety = TRUE, two_drug = TRUE,
  tune_grid = ewoc2v2_tune_grid,
  init = ewoc2v2_init, next_dose = ewoc2v2_next_dose, recommend = ewoc2v2_recommend)
