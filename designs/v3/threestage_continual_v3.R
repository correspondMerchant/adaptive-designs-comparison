## Origin: ported from https://github.com/ISIDLSHTM/Model_Size_Selection (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:756. The full notice is in THIRD_PARTY_NOTICES.md.
## Origin: the Nelder-Mead optimizer is a port of scipy.optimize.fmin of SciPy 1.4.1, BSD 3-Clause License. The full notice is in THIRD_PARTY_NOTICES.md.
## continual_v2.R -- R0555 (Benest et al. 2022, Vaccines 10:756) rules for the Set A V2 interface
## Defines:
##   rule_A_threestage  design D4 (three stages: even spread, softmax high exploration, softmax low exploration)
##   rule_A_continual   design D3 (one patient at a time, refit, softmax draw, escalation window)
##   rule_A_spread      design D1 (equal spread, one fit at the end; supplement only, superseded by F1/F2)
##   RULES_CONTINUAL_V2 list of the three.
## The model code (curves, pseudo-data, Nelder-Mead port of scipy fmin, softmax, Akaike-type weights) is taken
## unchanged from continual.R (V1, accepted against the authors' PublishedData). It is
## loaded into a private environment, so the V1 rule objects of continual.R are NOT copied here and the V1 file is
## untouched. If both files are sourced into one environment, the one sourced last defines rule_A_threestage /
## rule_A_continual; source continual_v2.R alone (or last) for V2.
##
## V2 changes against the V1 Set A version (C1-C7 of continual.R still hold where not replaced):
##   V1 levels. Doses are cfg$levels (non-placebo levels, default 0.2, 0.4, 0.6, 0.8, 1.0) instead of the 21-point
##      grid; every dose returned is one of cfg$levels. On the paper's scale x = 10 * dose these are 2, 4, 6, 8, 10.
##   V2 open levels. Every dose returned at a decision is an open level (cfg$open). A planned dose that is not open
##      is moved to the highest open level below it (the lowest open level if none is below). Recommendation is
##      restricted to open levels at the end of the trial.
##   V3 observed flag. Fits use only rows with observed = TRUE and non-missing y. Placebo rows (placebo = TRUE,
##      dose 0) enter the efficacy fit at x = 0 (option ms_use_placebo, default TRUE): the paper's curves are defined
##      from dose 0 and the placebo arm anchors the curve; they never count as a tried level.
##   V2.3 eligibility: the recommendation is restricted to ELIGIBLE levels as well (cfg$elig,
##      given by the trial engine: >= 3 rule patients with an observed outcome at the level at the end of the trial).
##   V4 window (continual). The paper's escalation window (tested range +- 0.5 on 0-10, i.e. one grid step) becomes
##      one LEVEL beyond the lowest and highest level tried so far, counting assigned patients whose outcome is not
##      yet observed (the paper's 0.5 step would be smaller than the 0.2 level spacing and freeze the rule). The
##      first patient gets the start level cfg$start (default 0.6 = planned guess, which is also the middle level,
##      as the paper's start 5 is the middle of 0-10). The final choice must lie in the final window (paper).
##   V5 goal. Utility U(d) = min(p_hat(d), p_goal) - lambda * d (lambda = tune$lambda); p_goal = cfg$p_goal (0.50).
##      Recommendation = lowest open level with at least tune$rec_min_n observed patients whose fitted response
##      (final fit, no pseudo-data, as in the paper) is >= p_goal + tune$rec_margin; NA (no-go) if none. The
##      trial engine then applies the go test against concurrent placebo.
##   V6 exploration. beta_SetA = beta_paper * tune$eff_score (paper efficacy weight 0.133 as in V1 C3).
##   V7 three-stage stage 1. The paper's stage 1 is an even spread over the dose range; here an equal allocation
##      over the open levels (sorted increasing, remainder to the lower levels). Stage sizes come from the trial engine
##      (when = "stage", n_stages = 3, near-equal stages as in the paper's 10/10/10).
## Tuning constants (cfg$tune, one element of tune_grid; missing entries fall back to the paper's defaults):
##   eff_score (beta scale; 0.133 paper efficacy weight), pseudo (pseudo-data weight while running; continual 0.01,
##   three-stage c(0.01, 0.001) as in the paper), lambda (0.05), rec_margin (0), rec_min_n (1), model ("weighted").
## No MCMC. Rule random numbers come from the trial engine RNG stream (softmax draws only).

`%||%` <- function(a, b) if (is.null(a)) b else a

## helpers are copied into the environment this file is sourced into (globalenv for source, envir for sys.source)
.ms2_home <- environment()
local({
  f <- "designs/base/continual.R"
  e <- new.env(parent = globalenv())
  sys.source(f, envir = e)
  keep <- c("ms_nm", "ms_sat", "ms_peak", "ms_pool", "MS_PSE_E", "ms_eff_data", "ms_nll_bin",
            "ms_eff_hat", "ms_softmax_draw", "ms_argmax", "ms_linspace")
  for (k in keep) {
    v <- get(k, envir = e)
    if (is.function(v)) environment(v) <- .ms2_home
    assign(k, v, envir = .ms2_home)
  }
})
## ms_nll_sat / ms_nll_peak are closures over ms_nll_bin's argument f; rebuild them here
ms_nll_sat <- ms_nll_bin(ms_sat)
ms_nll_peak <- ms_nll_bin(ms_peak)

## V3.
##   1. Speed: the Nelder-Mead fits use a compiled copy of ms_nm with the same arithmetic in the same order
##      (one_drug/v3/src/ms_nm.c; bit-identical on 4520 test fits, tools/ms_nm_check.R). Learning and
##      selection are unchanged.
##   2. recommend also returns v3stat: 2 analysis variants (rec_min_n 1, 3) x levels, the final fitted response
##      at every candidate level (open, eligible, at least rec_min_n observed patients, inside the final
##      window for continual), NA elsewhere. Final selection cut-off c = rec_margin: the lowest candidate with
##      statistic >= p_goal + c - 1e-9.
.ms3_so <- "one_drug/v3/src/ms_nm.so"
if (!is.loaded("ms_nm_c")) dyn.load(.ms3_so)
ms3_nm <- function(de, x0, model) {
  r <- .Call("ms_nm_c", as.double(de$x), as.double(de$y), as.double(de$w), as.double(x0), as.integer(model))
  list(par = r[seq_along(x0)])
}

## efficacy-only fit (same as continual.R ms_fit without the toxicity part)
ms2_fit <- function(x, yE, model = "weighted", wp = 0.01) {
  de <- ms_eff_data(x, yE, wp)
  out <- list(model = model)
  if (model %in% c("saturating", "weighted"))
    out$ps <- ms3_nm(de, c(1, 5, 0.8), 1L)$par
  if (model %in% c("peaking", "weighted"))
    out$pp <- ms3_nm(de, c(-1, 0.6, -0.05), 2L)$par
  if (model == "weighted") {
    if (length(x)) {
      da <- ms_pool(x, yE, rep(1, length(x)))
      nl <- c(ms_nll_sat(out$ps, da), ms_nll_peak(out$pp, da))
      if (anyNA(nl)) nl[is.na(nl)] <- Inf
      u <- exp(-(nl - min(nl)))
      out$wt <- if (all(is.finite(u)) && sum(u) > 0) u / sum(u) else c(0.5, 0.5)
    } else out$wt <- c(0.5, 0.5)
  }
  out
}

TUNE_DEFAULT_CONTINUAL <- list(eff_score = 0.133, pseudo = 0.01, lambda = 0.05, rec_margin = 0, rec_min_n = 1,
                               model = "weighted")
TUNE_DEFAULT_THREESTAGE <- list(eff_score = 0.133, pseudo = c(0.01, 0.001), lambda = 0.05, rec_margin = 0,
                                rec_min_n = 1, model = "weighted")

ms2_opt <- function(cfg, default) {
  o <- modifyList(default, cfg$tune %||% list())
  o$levels <- cfg$levels %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
  o$open <- if (is.null(cfg$open)) rep(TRUE, length(o$levels)) else as.logical(cfg$open)
  o$use_pl <- cfg$ms_use_placebo %||% TRUE
  o
}

## observed rows for the fit (x on the paper's 0-10 scale)
ms2_fitdata <- function(obs, o) {
  if (is.null(obs) || !nrow(obs)) return(list(x = numeric(0), y = integer(0)))
  pl <- if (is.null(obs$placebo)) rep(FALSE, nrow(obs)) else as.logical(obs$placebo)
  ob <- if (is.null(obs$observed)) !is.na(obs$y) else (as.logical(obs$observed) & !is.na(obs$y))
  keep <- ob & (o$use_pl | !pl)
  list(x = 10 * obs$dose[keep], y = as.integer(obs$y[keep]))
}
## level index of every non-placebo patient (observed or not)
ms2_tried <- function(obs, o) {
  if (is.null(obs) || !nrow(obs)) return(integer(0))
  pl <- if (is.null(obs$placebo)) obs$dose <= 0 else as.logical(obs$placebo)
  d <- obs$dose[!pl & !is.na(obs$dose)]
  if (!length(d)) return(integer(0))
  vapply(d, function(z) which.min(abs(o$levels - z)), 1L)
}
## move level indices into the open set: highest open level not above; else lowest open level
ms2_to_open <- function(j, o) {
  op <- which(o$open)
  if (!length(op)) return(rep(1L, length(j)))
  vapply(j, function(k) { b <- op[op <= k]; if (length(b)) max(b) else min(op) }, 1L)
}
ms2_util <- function(fit, lev, cfg, o) pmin(ms_eff_hat(fit, 10 * lev), cfg$p_goal) - o$lambda * lev

ms2_recommend <- function(obs, cfg, o, win = NULL) {
  L <- length(o$levels); st <- matrix(NA_real_, 2L, L)
  dd <- ms2_fitdata(obs, o)
  if (!length(dd$x)) return(structure(NA_real_, v3stat = st))
  f <- ms2_fit(dd$x, dd$y, o$model, 0)
  p <- ms_eff_hat(f, 10 * o$levels)
  pl <- if (is.null(obs$placebo)) obs$dose <= 0 else as.logical(obs$placebo)
  ob <- if (is.null(obs$observed)) !is.na(obs$y) else (as.logical(obs$observed) & !is.na(obs$y))
  nlev <- vapply(o$levels, function(l) sum(!pl & ob & abs(obs$dose - l) < 1e-9), 1)
  el <- cfg$elig; if (is.null(el) || length(el) != length(o$levels)) el <- rep(TRUE, length(o$levels))
  ## V2.3: candidates are open AND eligible (>= 3 observed rule patients, cfg$elig)
  ok <- o$open & as.logical(el) & nlev >= o$rec_min_n & !is.na(p) & p >= cfg$p_goal + o$rec_margin - 1e-9
  if (!is.null(win)) ok <- ok & seq_along(o$levels) >= win[1] & seq_along(o$levels) <= win[2]
  ## V3: statistic for re-scoring at any rec_margin, variants rec_min_n 1 and 3
  cand <- o$open & as.logical(el) & !is.na(p)
  if (!is.null(win)) cand <- cand & seq_along(o$levels) >= win[1] & seq_along(o$levels) <= win[2]
  for (v in 1:2) { cv <- cand & nlev >= c(1, 3)[v]; st[v, cv] <- p[cv] }
  k <- which(ok)
  structure(if (length(k)) o$levels[k[1]] else NA_real_, v3stat = st)
}

ms2_start_index <- function(cfg, o) which.min(abs(o$levels - (cfg$start %||% 0.6)))
ms2_window <- function(tr, start_j, nlev) {
  if (!length(tr)) return(c(start_j, start_j))
  c(max(1L, min(min(tr) - 1L, start_j)), min(nlev, max(max(tr) + 1L, start_j)))
}

## ------------------------------------------------------------------ tune grids (<= 20 each; first = paper default)
ms2_grid <- function(default, pseudo_alt) {
  g <- list(default)
  for (es in c(0.133, 0.0665, 0.266)) for (mg in c(0, 0.05)) for (mn in c(1, 3)) {
    s <- modifyList(default, list(eff_score = es, rec_margin = mg, rec_min_n = mn))
    if (!(es == 0.133 && mg == 0 && mn == 1)) g[[length(g) + 1L]] <- s
  }
  g[[length(g) + 1L]] <- modifyList(default, list(pseudo = pseudo_alt))
  g[[length(g) + 1L]] <- modifyList(default, list(lambda = 0.02))
  g[[length(g) + 1L]] <- modifyList(default, list(lambda = 0.10))
  g[[length(g) + 1L]] <- modifyList(default, list(model = "saturating"))
  g   # 12 + 4 = 16 settings
}

## ------------------------------------------------------------------ rule objects
rule_A_continual <- list(
  name = "continual", when = "patient", own_safety = FALSE,
  tune_grid = ms2_grid(TUNE_DEFAULT_CONTINUAL, 0.05),
  init = function(cfg) list(),
  next_dose = function(obs, state, n_next, cfg) {
    o <- ms2_opt(cfg, TUNE_DEFAULT_CONTINUAL)
    L <- length(o$levels)
    sj <- ms2_start_index(cfg, o)
    tr <- ms2_tried(obs, o)
    if (!length(tr)) {
      j <- sj
    } else {
      w <- ms2_window(tr, sj, L)
      cand <- which(o$open)
      if (!length(cand)) cand <- 1L
      dd <- ms2_fitdata(obs, o)
      if (length(dd$x)) {
        f <- ms2_fit(dd$x, dd$y, o$model, o$pseudo[1])
        U <- ms2_util(f, o$levels[cand], cfg, o)
        U[is.na(U)] <- -Inf
        j <- cand[ms_softmax_draw(U, 69 * o$eff_score)]   # paper: softmax over the whole grid, then the window
      } else j <- sj                                        # nothing observed yet: stay at the start level
      j <- min(max(j, w[1]), w[2])
    }
    j <- ms2_to_open(j, o)
    list(dose = rep(o$levels[j], n_next), state = state)
  },
  recommend = function(obs, state, cfg) {
    o <- ms2_opt(cfg, TUNE_DEFAULT_CONTINUAL)
    tr <- ms2_tried(obs, o)
    w <- if (length(tr)) ms2_window(tr, ms2_start_index(cfg, o), length(o$levels)) else NULL
    r <- ms2_recommend(obs, cfg, o, w)
    list(dose = as.numeric(r), state = state, v3stat = attr(r, "v3stat"))
  }
)

## equal allocation of n over the open levels, increasing order, remainder to the lower levels
ms2_spread <- function(n, o) {
  op <- which(o$open)
  if (!length(op)) op <- 1L
  sort(o$levels[op[rep_len(seq_along(op), n)]])
}

rule_A_threestage <- list(
  name = "threestage", when = "stage", n_stages = 3, own_safety = FALSE,
  tune_grid = ms2_grid(TUNE_DEFAULT_THREESTAGE, c(0.05, 0.005)),
  init = function(cfg) list(stage = 0L),
  next_dose = function(obs, state, n_next, cfg) {
    o <- ms2_opt(cfg, TUNE_DEFAULT_THREESTAGE)
    state$stage <- state$stage + 1L
    s <- cfg$stage %||% state$stage
    dd <- ms2_fitdata(obs, o)
    if (s <= 1 || !length(dd$x)) {
      d <- ms2_spread(n_next, o)
    } else {
      k <- min(s - 1L, 2L)
      cand <- which(o$open)
      if (!length(cand)) cand <- 1L
      f <- ms2_fit(dd$x, dd$y, o$model, rep_len(o$pseudo, 2)[k])
      U <- ms2_util(f, o$levels[cand], cfg, o)
      U[is.na(U)] <- -Inf
      d <- sort(o$levels[cand[ms_softmax_draw(U, c(58.88, 294)[k] * o$eff_score, n_next)]])
    }
    list(dose = d, state = state)
  },
  recommend = function(obs, state, cfg) {
    r <- ms2_recommend(obs, cfg, ms2_opt(cfg, TUNE_DEFAULT_THREESTAGE))
    list(dose = as.numeric(r), state = state, v3stat = attr(r, "v3stat"))
  }
)

rule_A_spread <- list(
  name = "spread", when = "stage", n_stages = 1, own_safety = FALSE,
  tune_grid = list(modifyList(TUNE_DEFAULT_CONTINUAL, list(pseudo = 0)),
                   modifyList(TUNE_DEFAULT_CONTINUAL, list(pseudo = 0, rec_margin = 0.05)),
                   modifyList(TUNE_DEFAULT_CONTINUAL, list(pseudo = 0, rec_min_n = 3)),
                   modifyList(TUNE_DEFAULT_CONTINUAL, list(pseudo = 0, rec_margin = 0.05, rec_min_n = 3))),
  init = function(cfg) list(),
  next_dose = function(obs, state, n_next, cfg)
    list(dose = ms2_spread(n_next, ms2_opt(cfg, TUNE_DEFAULT_CONTINUAL)), state = state),
  recommend = function(obs, state, cfg)
    list(dose = as.numeric(ms2_recommend(obs, cfg, ms2_opt(cfg, TUNE_DEFAULT_CONTINUAL))), state = state)
)

RULES_CONTINUAL_V2 <- list(threestage = rule_A_threestage, continual = rule_A_continual, spread = rule_A_spread)
