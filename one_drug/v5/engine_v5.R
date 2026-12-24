## Set A V2 engine: run_trial_v2(rule, truth, cfg, seed) simulates one trial and returns one data.frame row.
## Follows and ("Set A V2"). Source truth_v2.R first.
## Two-drug rules (rule_A2_*) run through the same function when truth$two = TRUE (levels from cfg$levels2).
##
## Patients and calendar time.
##   Patients i = 1..N in enrolment order; accrual cfg$rate = 2 per week, so without pauses patient i is enrolled at
##   week (i - 1) / 2. Placebo = every 5th patient (i %% 5 == 0), dose 0 (two drugs: (0, 0)); the rule only gets the
##   other ("rule") patients. Outcome time T = cfg$ratio * N / cfg$rate weeks (delay ratio T * rate / N in
##   {0, 0.1, 0.25, 0.5}); the response and the toxicity of patient i are known from week t_i + T on, except for
##   dropouts (10%, cfg$dropout), whose outcomes are never observed (observed = FALSE, y = tox = NA throughout).
## Decision meetings. rule$when = "patient" (before every rule patient), "cohort" (before every cohort of
##   cfg$tune$cohort %||% rule$cohort %||% cfg$cohort rule patients) or "stage" (before each of K near-equal stages of
##   rule patients, K = cfg$tune$n_stages %||% rule$n_stages %||% cfg$n_stages). A fixed design is when = "stage",
##   n_stages = 1. The meeting before the first rule patient is the design meeting; n_meetings = next_dose calls - 1
##   (interim decision meetings).
## Policies. "continue": enrolment never stops; a meeting sees the outcomes known at the current week.
##   "pause": at every interim meeting enrolment stops until all outcomes of enrolled patients are known (the clock
##   jumps to max(t_i) + T over enrolled i), then resumes at 2 per week; the meeting sees all those outcomes
##   (dropouts excepted). With T = 0 the policies coincide.
## Shared safety rule (applied unless rule$own_safety = TRUE or cfg$shared_safety = FALSE). Beta(0.5, 0.5) prior on
##   the toxicity probability of each non-placebo level; using observed toxicity outcomes of non-placebo patients,
##   a level with >= 3 such patients and P(tox > cfg$tox_limit | data) > 0.80 closes, together with every higher
##   level (two drugs: every pair at least as high in both components). Closure is permanent within a trial.
##   No skipping: open levels are at most one level above the highest level given so far (two drugs: per
##   component); the start level cfg$start (0.6; two drugs cfg$start2) counts as given. cfg$open (logical over the
##   levels; two drugs also cfg$open2) is passed to every next_dose / recommend call. The rule is re-checked before
##   every rule patient: a planned level that is not open is lowered to the highest open level below it (two drugs:
##   the open pair dominated by the planned pair with the largest d1 + d2, ties: closest d1 - d2) and counted in
##   n_clamped; if no level is open, accrual stops (stop_reason "safety"). A level returned by recommend that is
##   closed at the end of the trial gives no-go (rec_closed = TRUE). With own_safety = TRUE every level is open and
##   no dose is changed. Doses returned off the level set are snapped to the nearest level (n_offgrid counts them).
## Rule stop. If next_dose returns stop = TRUE, accrual stops (stop_reason "rule"); recommend is still called.
## End of trial: when the last enrolled patient's outcome time is reached (duration = max(t_i) + T weeks). obs then
##   contains every enrolled patient (observed = !dropout); cfg$open is the shared rule's state with all outcomes.
## Selection, confirmed go and scoring.
##   SELECTION (main decision) = recommend gives a level that is open at the end (sel; a closed level counts
##   as no selection, rec_closed = TRUE). The rule's own test (MCP-Mod in F1/F2, BQD's PoC gate) is inside
##   recommend. Absolute goal p_goal = 0.50: sel_cls = none | correct (true p at the level in
##   [p_goal, p_goal + 0.10] and the level is safe, true p_tox <= limit) | low (p < p_goal, safe) | high
##   (p > p_goal + 0.10, or an unsafe level; sel_unsafe flags the latter). false_sel = selection when the truth has
##   no safe level with p >= p_goal (S0, S6, S7, C0). correct = no selection when there is no goal, sel_correct
##   otherwise. *_rel: the same against the goal relative to the TRUE placebo rate (p_pl + 0.20).
##   CONFIRMED GO (secondary; the V2 "go" columns, renamed cgo_*): cgo = selection AND the observed response rate
##   on that level beats concurrent placebo (all placebo patients are concurrent: they are randomized
##   throughout): pooled two-proportion z test, one-sided, z > qnorm(1 - cfg$alpha_go) (0.025); no go if either
##   arm has no observed patient or the pooled rate is 0 or 1. cgo_cls / cgo_correct / cgo_low / cgo_high /
##   cgo_unsafe / false_cgo / correct_cgo (+ *_rel) score the confirmed go exactly as V2 scored "go".
##   p3 = probability that a phase III trial at the selected level succeeds (300 per arm, one-sided 0.025,
##   normal approximation with pooled null variance, true rates vs true placebo); 0 without selection.
##   p3_sel = the same given selection; p3_cgo = the same with confirmed go (0 otherwise; the V2 "p3").
##   share_unsafe = share of rule (non-placebo) patients on levels with true p_tox > limit (share_unsafe_all: of all
##   patients); mean_resp = mean true response probability of all trial patients (mean_resp_trt: rule patients);
##   n_levels = number of distinct levels given. Estimate at the chosen level (whenever recommend gives a level):
##   est = Beta(0.5, 0.5) posterior mean of the observed patients on that level, Wilson 95% CI (lo, hi);
##   err = est - true p, cover = lo <= true p <= hi.
## Common random numbers. set.seed(seed); U = matrix(runif(3 N), N, 3, byrow = TRUE): patient i uses
##   U[i, ] = (u_resp, u_tox, u_drop) whatever N, rule, scenario, delay or policy. y = 1{u_resp < p}, tox =
##   1{u_tox < p_tox}, dropout = 1{u_drop < 0.10}. With truth$rho_rt != 0 (S1c), u_tox is replaced by
##   pnorm(rho z_resp + sqrt(1 - rho^2) qnorm(u_tox)), z_resp = qnorm(u_resp) (Gaussian copula). The rule's own random
##   numbers come from set.seed(seed + 1e6) after U is drawn; cfg$seed = seed is passed to the rule.
## Extra columns: if recommend returns info = list(<name> = scalar...), they are added as info_<name>.
## V2.3.
##   ELIGIBILITY (item 1). At the end of the trial a level is ELIGIBLE when at least cfg$elig_min (3) rule
##   (non-placebo) patients on it have an observed outcome. recommend receives cfg$elig (logical over the levels)
##   and applies its own criterion over eligible levels only. Safety net: a recommended level that is open but not
##   eligible is scored as no selection (net_fired = TRUE; no confirmed go). cfg$eligibility = FALSE switches the
##   rule off (cfg$elig all TRUE, no net): the V2.2 behavior.
##   OLD SCORING (sensitivity). recommend is called a second time with cfg$elig all TRUE and the same RNG state
##   (cfg$score_old, default TRUE); its selection is scored as in V2.2 (any open level) in the *_old columns:
##   sel_old, sel_correct_old, sel_low_old, sel_high_old, sel_none_old, false_sel_old, correct_old,
##   sel_untried_old (old selection at a level with no observed rule patient), sel_inelig_old (fewer than
##   elig_min). The main columns are unchanged in meaning.
##   STAGE FRACTIONS (item 4). A rule with when = "stage" may declare stage_frac (cfg$tune$stage_frac, else
##   rule$stage_frac): stage s gets round(nr * cumsum(frac))-differences of the nr rule patients (frac is
##   normalized to sum 1). Without it, the K near-equal stages as before.
##   cfg$v22_compat = TRUE (checks only): stage_frac is ignored, and rules that changed in V2.3 in a way the tune
##   cannot express (F2 kept arms, bsa toxicity stop) use their V2.2 code path, so V2.2 cells can be reproduced.

## V3. Three changes, none of
##   which alters a trial or a selection when the new options are left at their defaults:
##   1. TOXICITY DELAY. cfg$tox_ratio (default 1): toxicity of patient i is known from week t_i + tox_ratio * T on,
##      efficacy from t_i + T as before. obs gets a column observed_tox; tox is NA until it is known; observed
##      still refers to efficacy. The shared safety rule uses the toxicity outcomes known at the decision time.
##   2. OLD SCORING off by default (cfg$score_old = TRUE switches it on); it never changed the main columns.
##   3. RE-SCORING STATISTICS. If recommend returns v3stat (a matrix, analysis variants x levels: the statistic
##      the rule compares with its final selection cut-off, NA where a level is not a candidate), the row gets
##      attribute "v3stat" and attribute "v3lev" (per level: class 0 low, 1 correct, 2 high or unsafe, judged as
##      for the main selection; p3 = phase III success probability of selecting that level; elig, open = the
##      level is eligible / open at the end; z = the confirmed-go z statistic of the level against placebo).
`%||%` <- function(a, b) if (is.null(a)) b else a

default_cfg_A2 <- function(N = 100, ratio = 0, policy = "continue", two = FALSE, grid = 5,
                           levels = c(0.2, 0.4, 0.6, 0.8, 1.0)) {
  list(N = N, ratio = ratio, policy = policy, rate = 2, p_goal = 0.50, rel_delta = 0.20, window = 0.10,
       tox_limit = 0.30, levels = levels, levels2 = if (two) levels2_grid(grid) else NULL,
       start = 0.6, start2 = c(0.6, 0.6), cohort = 3, n_stages = 3, placebo_every = 5, dropout = 0.10,
       shared_safety = TRUE, safety = list(a = 0.5, b = 0.5, min_n = 3, cut = 0.80, no_skip = TRUE),
       alpha_go = 0.025, n3 = 300, alpha3 = 0.025, tune = NULL)
}

## phase III success probability: two arms of n, one-sided alpha, normal approximation (pooled null variance)
p3_power <- function(p1, p0, n = 300, alpha = 0.025) {
  pb <- (p1 + p0) / 2
  num <- (p1 - p0) * sqrt(n) - qnorm(1 - alpha) * sqrt(2 * pb * (1 - pb))
  den <- sqrt(p1 * (1 - p1) + p0 * (1 - p0))
  ifelse(den > 0, pnorm(num / den), as.numeric(p1 > p0))
}

wilson_ci <- function(x, n, z = qnorm(0.975)) {
  if (n == 0) return(c(NA_real_, NA_real_))
  ctr <- (x + z^2 / 2) / (n + z^2); hw <- z / (n + z^2) * sqrt(x * (n - x) / n + z^2 / 4)
  c(max(0, ctr - hw), min(1, ctr + hw))
}

## level structure: LV (L x k matrix of levels), CI (component index of each level, L x k)
level_struct <- function(cfg, two) {
  LV <- if (two) as.matrix(cfg$levels2)[, 1:2, drop = FALSE] else matrix(cfg$levels, ncol = 1)
  CI <- apply(LV, 2, function(v) match(round(v, 10), sort(unique(round(v, 10)))))
  CI <- matrix(CI, nrow(LV))
  st <- if (two) rep_len(cfg$start2 %||% cfg$start, 2) else cfg$start
  hi0 <- vapply(seq_len(ncol(LV)), function(k) {
    u <- sort(unique(round(LV[, k], 10))); which.min(abs(u - st[k])) }, 1L)
  list(LV = LV, CI = CI, L = nrow(LV), k = ncol(LV), hi0 = hi0, sum = rowSums(LV))
}

## shared rule: update permanent closure from observed tox and return the open vector
safety_update <- function(ls, li, tox, closed, hi, cfg) {
  sp <- cfg$safety
  if (length(li)) {
    n <- tabulate(li, ls$L); x <- tabulate(li[tox == 1L], ls$L)
    has <- which(n >= sp$min_n & !closed)
    if (length(has)) {
      pp <- pbeta(cfg$tox_limit, sp$a + x[has], sp$b + n[has] - x[has], lower.tail = FALSE)
      for (r in has[pp > sp$cut]) {
        dom <- rep(TRUE, ls$L)
        for (k in seq_len(ls$k)) dom <- dom & ls$CI[, k] >= ls$CI[r, k]
        closed <- closed | dom
      }
    }
  }
  open <- !closed
  if (isTRUE(sp$no_skip)) for (k in seq_len(ls$k)) open <- open & ls$CI[, k] <= hi[k] + 1L
  list(open = open, closed = closed)
}

clamp_level <- function(ls, r, open) {
  if (open[r]) return(r)
  cand <- open
  for (k in seq_len(ls$k)) cand <- cand & ls$CI[, k] <= ls$CI[r, k]
  cand <- which(cand)
  if (!length(cand)) return(NA_integer_)
  cand <- cand[ls$sum[cand] == max(ls$sum[cand])]
  if (length(cand) > 1 && ls$k == 2)
    cand <- cand[which.min(abs((ls$CI[cand, 1] - ls$CI[cand, 2]) - (ls$CI[r, 1] - ls$CI[r, 2])))]
  cand[1]
}

dose_to_level <- function(ls, d) {
  d <- matrix(as.numeric(d), ncol = ls$k)
  vapply(seq_len(nrow(d)), function(j) {
    dd <- rowSums((ls$LV - matrix(d[j, ], ls$L, ls$k, byrow = TRUE))^2)
    which.min(dd)
  }, 1L) -> r
  off <- vapply(seq_len(nrow(d)), function(j) sum((ls$LV[r[j], ] - d[j, ])^2) > 1e-12, TRUE)
  list(r = r, off = off)
}

stage_sizes_v2 <- function(n, k) { s <- diff(round(seq(0, n, length.out = k + 1))); as.integer(s[s > 0]) }
stage_sizes_frac_v2 <- function(n, frac) {
  frac <- as.numeric(unlist(frac)); frac <- frac / sum(frac)
  s <- diff(round(n * c(0, cumsum(frac)))); s[length(s)] <- n - sum(s[-length(s)])
  as.integer(s[s > 0])
}

run_trial_v2 <- function(rule, truth, cfg, seed, info = NULL) {
  two <- isTRUE(truth$two)
  N <- cfg$N; rate <- cfg$rate; Tw <- cfg$ratio * N / rate
  Tt <- Tw * (cfg$tox_ratio %||% 1)          # V3: toxicity delay
  pause <- identical(cfg$policy, "pause")
  ls <- level_struct(cfg, two)
  shared <- !isTRUE(rule$own_safety) && !identical(cfg$shared_safety, FALSE)
  if (is.null(info)) info <- truth_info(truth, ls$LV, cfg$p_goal, cfg$tox_limit, cfg$rel_delta, cfg$window)
  set.seed(seed)
  U <- matrix(runif(3 * N), N, 3, byrow = TRUE)
  rho <- truth$rho_rt %||% 0
  if (rho != 0) U[, 2] <- pnorm(rho * qnorm(U[, 1]) + sqrt(1 - rho^2) * qnorm(U[, 2]))
  drop <- U[, 3] < cfg$dropout
  pl <- seq_len(N) %% cfg$placebo_every == 0
  set.seed(seed + 1e6)
  cfg$seed <- seed
  p_lev <- info$p; t_lev <- info$t
  p_pl <- truth$p_pl
  t_pl <- if (two) truth$p_tox(0, 0) else truth$p_tox(0)

  nr <- sum(!pl)
  when <- rule$when %||% "cohort"
  sizes <- switch(when,
    patient = rep(1L, nr),
    cohort = { cs <- cfg$tune$cohort %||% rule$cohort %||% cfg$cohort
               c(rep(as.integer(cs), nr %/% cs), if (nr %% cs) nr %% cs) },
    stage = { sfr <- if (isTRUE(cfg$v22_compat)) NULL else cfg$tune$stage_frac %||% rule$stage_frac
              if (!is.null(sfr)) stage_sizes_frac_v2(nr, sfr)
              else stage_sizes_v2(nr, cfg$tune$n_stages %||% rule$n_stages %||% cfg$n_stages) },
    stop("unknown when: ", when))

  li <- integer(N)          # level index, 0 = placebo
  tt <- rep(NA_real_, N)    # enrolment week
  y <- integer(N); tox <- integer(N)
  hi <- ls$hi0; closed <- rep(FALSE, ls$L)
  queue <- integer(0); s <- 0L; clock <- 0
  n_calls <- 0L; n_clamped <- 0L; n_off <- 0L; t_rule <- 0; n_enr <- 0L
  stop_reason <- "none"

  mk_obs <- function(n, t, final = FALSE) {
    idx <- seq_len(n)
    ob <- !drop[idx] & (final | tt[idx] + Tw <= t + 1e-9)
    obt <- !drop[idx] & (final | tt[idx] + Tt <= t + 1e-9)
    lv <- li[idx]
    d <- matrix(0, n, ls$k); d[lv > 0, ] <- ls$LV[lv[lv > 0], , drop = FALSE]
    df <- data.frame(id = idx, dose = d[, 1])
    if (two) df$dose2 <- d[, 2]
    df$y <- ifelse(ob, y[idx], NA_integer_); df$tox <- ifelse(obt, tox[idx], NA_integer_)
    df$week_enrolled <- tt[idx]; df$observed <- ob; df$placebo <- pl[idx]
    if (Tt != Tw) df$observed_tox <- obt
    df
  }
  open_now <- function(n, t, final = FALSE) {
    if (!shared) return(list(open = rep(TRUE, ls$L), closed = closed))
    idx <- seq_len(n)
    k <- idx[li[idx] > 0 & !drop[idx] & (final | tt[idx] + Tt <= t + 1e-9)]
    safety_update(ls, li[k], tox[k], closed, hi, cfg)
  }
  cfg_for <- function(sf, stage, t, n) {
    cf <- cfg; cf$open <- sf$open; if (two) cf$open2 <- sf$open
    cf$stage <- stage; cf$week <- t; cf$time <- t; cf$n_done <- n; cf$T_out <- Tw
    cf
  }

  sf0 <- open_now(0, 0)
  state <- rule$init(cfg_for(sf0, 0L, 0, 0L))
  for (i in seq_len(N)) {
    if (!pl[i]) {
      if (!length(queue)) {
        s <- s + 1L
        if (s > length(sizes)) break
        if (pause && s > 1L && n_enr > 0) clock <- max(clock, max(tt[seq_len(n_enr)]) + Tw)
        sf <- open_now(n_enr, clock); closed <- sf$closed
        if (!any(sf$open)) { stop_reason <- "safety"; break }
        ob <- mk_obs(n_enr, clock)
        t0 <- proc.time()[["elapsed"]]
        res <- rule$next_dose(ob, state, sizes[s], cfg_for(sf, s, clock, n_enr))
        t_rule <- t_rule + proc.time()[["elapsed"]] - t0
        n_calls <- n_calls + 1L
        state <- res$state
        if (isTRUE(res$stop)) { stop_reason <- "rule"; break }
        dm <- matrix(as.numeric(res$dose), ncol = ls$k)
        dm <- dm[(seq_len(sizes[s]) - 1L) %% nrow(dm) + 1L, , drop = FALSE]
        m <- dose_to_level(ls, dm)
        n_off <- n_off + sum(m$off)
        queue <- m$r
      }
      r <- queue[1]; queue <- queue[-1]
      if (shared) {
        sf <- open_now(n_enr, clock); closed <- sf$closed
        if (!any(sf$open)) { stop_reason <- "safety"; break }
        r2 <- clamp_level(ls, r, sf$open)
        if (is.na(r2)) { stop_reason <- "safety"; break }
        if (r2 != r) n_clamped <- n_clamped + 1L
        r <- r2
      }
      li[i] <- r
      hi <- pmax(hi, ls$CI[r, ])
      y[i] <- as.integer(U[i, 1] < p_lev[r]); tox[i] <- as.integer(U[i, 2] < t_lev[r])
    } else {
      li[i] <- 0L
      y[i] <- as.integer(U[i, 1] < p_pl); tox[i] <- as.integer(U[i, 2] < t_pl)
    }
    tt[i] <- clock; n_enr <- i
    clock <- clock + 1 / rate
  }
  ## end of trial
  en <- seq_len(n_enr)
  t_end <- if (n_enr) max(tt[en]) + Tw else 0
  sf_end <- open_now(n_enr, t_end, final = TRUE); closed <- sf_end$closed
  ob_end <- mk_obs(n_enr, t_end, final = TRUE)
  ## V2.3 item 1: eligible levels = >= elig_min rule patients with an observed outcome at the end
  elig_on <- !identical(cfg$eligibility, FALSE); elig_min <- cfg$elig_min %||% 3L
  n_obs_lev <- tabulate(li[en][li[en] > 0 & !drop[en]], ls$L)
  elig <- if (elig_on) n_obs_lev >= elig_min else rep(TRUE, ls$L)
  cf_end <- cfg_for(sf_end, length(sizes) + 1L, t_end, n_enr); cf_end$elig <- elig; if (two) cf_end$elig2 <- elig
  rec_level <- function(rc) {
    rd <- rc$dose
    na <- is.null(rd) || !length(rd) || anyNA(rd) || length(rd) < ls$k
    if (na) return(list(na = TRUE, r = NA_integer_, off = 0L))
    m <- dose_to_level(ls, matrix(as.numeric(rd)[1:ls$k], ncol = ls$k))
    list(na = FALSE, r = m$r, off = sum(m$off))
  }
  seed_rec <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  t0 <- proc.time()[["elapsed"]]
  rec <- rule$recommend(ob_end, state, cf_end)
  t_rule <- t_rule + proc.time()[["elapsed"]] - t0
  rl <- rec_level(rec)
  rec_na <- rl$na; rr <- rl$r; n_off <- n_off + rl$off; rec_closed <- FALSE
  if (!rec_na && shared && !sf_end$open[rr]) rec_closed <- TRUE
  ## safety net: an open selection that is not eligible counts as no selection
  net_fired <- elig_on && !rec_na && !rec_closed && !elig[rr]
  ## old scoring (sensitivity): the rule's selection when every open level may be chosen (cfg$elig all TRUE)
  if (elig_on && isTRUE(cfg$score_old)) {
    if (!is.null(seed_rec)) assign(".Random.seed", seed_rec, envir = globalenv())
    cf_old <- cf_end; cf_old$elig <- rep(TRUE, ls$L); if (two) cf_old$elig2 <- cf_old$elig
    t0 <- proc.time()[["elapsed"]]
    ro <- rec_level(rule$recommend(ob_end, state, cf_old))
    t_rule <- t_rule + proc.time()[["elapsed"]] - t0
  } else ro <- rl
  rr_old <- ro$r; sel_old <- !ro$na && !(shared && !sf_end$open[rr_old])
  ## go test
  go <- FALSE; z_go <- NA_real_
  a_idx <- if (!is.na(rr)) en[li[en] == rr & !drop[en]] else integer(0)
  b_idx <- en[pl[en] & !drop[en]]
  if (!is.na(rr) && !rec_closed && !net_fired && length(a_idx) && length(b_idx)) {
    pa <- mean(y[a_idx]); pb <- mean(y[b_idx]); pp <- mean(y[c(a_idx, b_idx)])
    se <- sqrt(pp * (1 - pp) * (1 / length(a_idx) + 1 / length(b_idx)))
    if (se > 0) { z_go <- (pa - pb) / se; go <- z_go > qnorm(1 - cfg$alpha_go) }
  }
  p_rec <- if (is.na(rr)) NA_real_ else p_lev[rr]
  t_rec <- if (is.na(rr)) NA_real_ else t_lev[rr]
  unsafe_rec <- !is.na(rr) && info$unsafe[rr]
  ## : SELECTION (recommend gives an open level) is the main decision; the confirmed go
  ## (selection AND the concurrent-placebo test above) is secondary.
  sel <- !is.na(rr) && !rec_closed && !net_fired
  classify <- function(g, d, pr = p_rec, ur = unsafe_rec) {
    if (!d) return("none")
    if (ur || pr > g + cfg$window + SETA2_TOL) return("high")
    if (pr < g - SETA2_TOL) return("low")
    "correct"
  }
  ocl <- if (sel_old) classify(cfg$p_goal, TRUE, p_lev[rr_old], info$unsafe[rr_old]) else "none"
  scl <- classify(cfg$p_goal, sel); scl_rel <- classify(info$p_goal_rel, sel)
  ccl <- classify(cfg$p_goal, go); ccl_rel <- classify(info$p_goal_rel, go)
  none <- is.na(info$goal_i); none_rel <- is.na(info$goal_rel_i)
  p3s <- if (sel) p3_power(p_rec, p_pl, cfg$n3, cfg$alpha3) else NA_real_
  ## estimate at the chosen level
  est <- lo <- hi_ci <- NA_real_; n_rec_obs <- 0L
  if (!is.na(rr)) {
    n_rec_obs <- length(a_idx); xs <- sum(y[a_idx])
    est <- (xs + 0.5) / (n_rec_obs + 1)
    ci <- wilson_ci(xs, n_rec_obs); lo <- ci[1]; hi_ci <- ci[2]
  }
  trt <- en[li[en] > 0]
  unsafe_pat <- if (length(trt)) info$unsafe[li[trt]] else logical(0)
  p_pat <- c(if (length(trt)) p_lev[li[trt]], rep(p_pl, sum(pl[en])))
  lv_rec <- if (is.na(rr)) rep(NA_real_, 2) else c(ls$LV[rr, ], NA)[1:2]
  out <- data.frame(seed = seed, N = N, ratio = cfg$ratio, policy = cfg$policy, n_enrolled = n_enr,
    n_placebo = sum(pl[en]), n_dropout = sum(drop[en]), stopped = stop_reason != "none", stop_reason = stop_reason,
    rec1 = lv_rec[1], rec2 = lv_rec[2], rec_i = rr, rec_na = rec_na, rec_closed = rec_closed,
    ## main (selection = recommend); *_rel against the placebo-relative goal
    sel = sel, sel_cls = scl, sel_correct = scl == "correct", sel_low = scl == "low", sel_high = scl == "high",
    sel_none = !sel, sel_unsafe = sel && unsafe_rec, false_sel = sel && none,
    correct = if (none) !sel else scl == "correct",
    sel_correct_rel = scl_rel == "correct", sel_low_rel = scl_rel == "low", sel_high_rel = scl_rel == "high",
    false_sel_rel = sel && none_rel, correct_rel = if (none_rel) !sel else scl_rel == "correct",
    p3 = if (sel) p3s else 0, p3_sel = p3s,
    ## secondary: confirmed go = selection AND the concurrent-placebo test (the V2 "go" columns, renamed cgo_*)
    cgo = go, z_go = z_go, cgo_cls = ccl, cgo_correct = ccl == "correct", cgo_low = ccl == "low",
    cgo_high = ccl == "high", cgo_unsafe = go && unsafe_rec, false_cgo = go && none,
    correct_cgo = if (none) !go else ccl == "correct",
    cgo_correct_rel = ccl_rel == "correct", cgo_low_rel = ccl_rel == "low", cgo_high_rel = ccl_rel == "high",
    false_cgo_rel = go && none_rel, correct_cgo_rel = if (none_rel) !go else ccl_rel == "correct",
    p_rec_true = p_rec, t_rec_true = t_rec, p3_cgo = if (go) p3s else 0, p3_cgo_given = if (go) p3s else NA_real_,
    share_unsafe = if (length(trt)) mean(unsafe_pat) else 0,
    share_unsafe_all = if (n_enr) sum(unsafe_pat) / n_enr else 0, n_unsafe = sum(unsafe_pat),
    mean_resp = if (n_enr) mean(p_pat) else NA_real_,
    mean_resp_trt = if (length(trt)) mean(p_lev[li[trt]]) else NA_real_,
    duration = t_end, n_meetings = max(0L, n_calls - 1L), n_calls = n_calls,
    n_levels = length(unique(li[trt])), n_clamped = n_clamped, n_offgrid = n_off, n_closed_end = sum(closed),
    est = est, est_lo = lo, est_hi = hi_ci, n_rec_obs = n_rec_obs,
    err = if (is.na(rr)) NA_real_ else est - p_rec,
    cover = if (is.na(rr) || is.na(lo)) NA else (lo <= p_rec + 1e-12 && p_rec <= hi_ci + 1e-12),
    goal_i = info$goal_i, goal_rel_i = info$goal_rel_i, t_rule = t_rule,
    ## V2.3: eligibility, safety net, and the old scoring (any open level) as a sensitivity
    eligibility = elig_on, n_elig = sum(elig), net_fired = net_fired,
    sel_untried = !is.na(rr) && !rec_closed && n_obs_lev[rr] == 0L,
    rec_old_i = rr_old, sel_old = sel_old, sel_cls_old = ocl, sel_correct_old = ocl == "correct",
    sel_low_old = ocl == "low", sel_high_old = ocl == "high", sel_none_old = !sel_old,
    sel_unsafe_old = sel_old && info$unsafe[rr_old], false_sel_old = sel_old && none,
    correct_old = if (none) !sel_old else ocl == "correct",
    sel_untried_old = sel_old && n_obs_lev[rr_old] == 0L, sel_inelig_old = sel_old && n_obs_lev[rr_old] < elig_min,
    stringsAsFactors = FALSE)
  if (is.list(rec$info)) for (nm in names(rec$info)) {
    v <- rec$info[[nm]]
    if (length(v) == 1 && (is.numeric(v) || is.logical(v))) out[[paste0("info_", nm)]] <- v
  }
  ## V3: re-scoring statistics and the score of selecting each level
  if (!is.null(rec$v3stat)) {
    st <- rec$v3stat; if (!is.matrix(st)) st <- matrix(st, 1)
    cls <- vapply(seq_len(ls$L), function(j) {
      if (info$unsafe[j] || p_lev[j] > cfg$p_goal + cfg$window + SETA2_TOL) 2L
      else if (p_lev[j] < cfg$p_goal - SETA2_TOL) 0L else 1L }, 1L)
    ## confirmed-go z statistic of each level against concurrent placebo (as the go test above)
    zl <- vapply(seq_len(ls$L), function(j) {
      ai <- en[li[en] == j & !drop[en]]
      if (!length(ai) || !length(b_idx)) return(NA_real_)
      pa <- mean(y[ai]); pb <- mean(y[b_idx]); pp <- mean(y[c(ai, b_idx)])
      se <- sqrt(pp * (1 - pp) * (1 / length(ai) + 1 / length(b_idx)))
      if (se > 0) (pa - pb) / se else NA_real_ }, 1)
    attr(out, "v3stat") <- st
    attr(out, "v3lev") <- rbind(cls = cls, p3 = p3_power(p_lev, p_pl, cfg$n3, cfg$alpha3),
                                elig = as.numeric(elig), open = as.numeric(!shared | sf_end$open), z = zl)
  }
  out
}
