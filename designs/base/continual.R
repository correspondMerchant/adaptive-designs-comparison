## Origin: ported from https://github.com/ISIDLSHTM/Model_Size_Selection (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:756. The full notice is in THIRD_PARTY_NOTICES.md.
## Origin: the Nelder-Mead optimizer is a port of scipy.optimize.fmin of SciPy 1.4.1, BSD 3-Clause License. The full notice is in THIRD_PARTY_NOTICES.md.
## continual.R -- three Set A rules from R0555 (rule file name: continual)
##   rule_A_spread      design D1  "full uniform exploration": even spread, model fitted once at the end
##   rule_A_threestage  design D4  "three-stage (softmax)": 1/3 even spread, 1/3 softmax with high exploration,
##                                 1/3 softmax with low exploration, refits at the two interims
##   rule_A_continual   design D3  "fully continual, balanced exploration (softmax)": one patient at a time,
##                                 refit after every patient; option ms_softmax = FALSE gives design D2
##                                 ("fully continual standard", next dose = predicted optimum)
##
## Paper: Benest J, Rhodes S, Evans TG, White RG. Mathematical Modelling for Optimal Vaccine Dose Finding:
##   Maximizing Efficacy and Minimizing Toxicity. Vaccines 2022;10:756. doi:10.3390/vaccines10050756 (R0555).
## Follows the paper, sections 3 (designs D1-D4), 6 (constants), 7 (authors'
##   simulation), 11 (test targets), 12-13. Every equation that the saved text of the paper lacks is taken instead from the
##   authors' Python code the authors' repository Model_Size_Selection-main (MSS below):
##   * saturating  p = m / (1 + exp(-g (x - mid))), g = min(6,|g|), mid = |mid|, m = min(1,|m|)
##                                                   [MSS important_functions/shape_functions.py L13-L19, L33-L38]
##   * peaking     p = logistic(mu + b1 x + b2 x^2), b1 = min(6,|b1|), b2 = -|b2|        [shape_functions L21-L46]
##   * toxicity    ordinal probit, P(T <= k) = Phi(t_{k+1} - w x), w = min(|w|, 6), thresholds free
##                 (unordered thresholds give a negative probability -> NaN likelihood, as in the code)
##                                                   [shape_functions L27-L31, L69-L83]
##   * weighted    p = w_s p_sat + w_p p_peak, w ~ exp(-NLL) on the REAL data only (both models have 3
##                 parameters, so this equals Akaike weights)                        [shape_functions L491-L507, L541-L546]
##   * utility     U = s0 p_E + s1 P(T=1) + s2 P(T=2) + s3 P(T=3), s = (0.133 or 0.266, -0.006, -0.051, -0.133)
##                                                   [shape_functions L551-L581; scenarios_and_approaches.py L149-L236]
##   * fit maximum likelihood, Nelder-Mead from fixed starts sat (1,5.8), peak (-1.6,-.05),
##                 tox (.2.2,1,2) [shape_functions L145-L170]
##   * pseudo-data efficacy: dose 1/5/9 with 10/50/90 responders of 100; toxicity: dose 1 grades 0-3 =
##                 45/35/10/10, dose 9 = 2/3/5/90; each pseudo row has weight w_pseudo [MSS crm_classes.py L261-L273;
##                 shape_functions L172-L178]
##   * softmax     P(x_j) ~ exp(beta U_j) over the WHOLE query grid, then the drawn dose is moved into the
##                 escalation window                 [shape_functions L180-L209, L353-L372]
##   * window      [min(min tested - 0.5, start_min), max(max tested + 0.5, start_max)], ends moved INTO the
##                 query grid; applied to every continual dose AND to the final choice [shape_functions L244-L266,
##                 L362-L369]; start_min = start_max = 5 (first patient gets 5) for continual, 0/10 (no effect)
##                 for uniform and three-stage   [scenarios_and_approaches.py L10-L102]
##   * constants   uniform n = 30: linspace(0,10,30), final pseudo weight 0, query grid 1001 points;
##                 continual: grid 101, pseudo weight 0.01 while running, 0 at the end, step 0.5, beta = 69
##                 ("CRMBalanced_2", the version in Figure 10-12 [MSS plotting_files/plot_objective_2.py L63-L65]);
##                 three-stage: 10/10/10, pseudo weights 0 / 0.01 / 0.001 / final 0, beta 58.88 then 294, grid 101
##                 [scenarios_and_approaches.py L59-L74, L94-L102]. beta = ln(19)/tol: 58.88 = 2.944/0.05,
##                 294 = 2.94/0.01, 69 = 2.944/0.0427 (code comment L63 "95% ... within 0.05, 0.01").
##   No MCMC is used by the paper. APPROXIMATION / numerical choice: the Nelder-Mead is a line-by-line port of
##   scipy 1.4.1 optimize.fmin (initial simplex +5% per coordinate, 0.00025 if zero; reflection 1, expansion 2,
##   contraction 0.5, shrink 0.5; xatol = fatol = 1e-4; at most 200 * n_par iterations and evaluations; NaN
##   compares as False, sorted last). Identical data rows are pooled with summed weights (same likelihood). The
##   random number streams differ from numpy, so agreement with PublishedData is within Monte Carlo error only.
##
## PAPER VERSION (own goal, own scenarios, ordinal toxicity): ms_paper_trial; used by accept_continual.R.
##
## SET A VERSION (common goal: lowest dose with true P(response) >= p_goal). Stated changes:
##   C1 dose scale: the paper's models, pseudo-data, starts and caps are kept on x = 10 * dose, i.e. the Set A dose
##      [0,1] is the paper's log10 dose 0-10 divided by 10 (window 0.5 -> 0.05 = one Set A grid step).
##   C2 utility (cfg$ms_utility = "goal", the only choice in the trial engine): U(d) = min(p_E(d), p_goal) - lambda d,
##      lambda = cfg$ms_lambda (default 0.05, set here, same as cobe.R). The paper's toxicity term is dropped
##      because the Set A safety event is binary and handled by the shared safety rule; toxicity is not modelled.
##   C3 exploration: beta_SetA = beta_paper * cfg$ms_eff_score (default 0.133, the paper's efficacy weight in 12
##      of 14 scenarios), so a dose whose response probability is lower by the same amount is drawn equally rarely:
##      69 -> 9.18, 58.88 -> 7.83, 294 -> 39.1.
##   C4 safety: softmax/argmax candidates are only grid doses <= cfg$max_safe; the recommendation is the lowest
##      grid dose <= max_safe with fitted p_E >= p_goal (pseudo-data dropped, as in the paper's final fit), and for
##      the continual rule it must also lie in the paper's final window; NA if none.
##   C5 grid: cfg$grid (21 doses, 0.05) for decisions and recommendation (paper: 101 doses on 0-10 = 0.01 on
##      [0,1]); cfg$ms_grid overrides.
##   C6 timing: the window uses observed doses plus doses this rule already assigned (with a delay the paper
##      assumes none). Three-stage doses within a stage are given in increasing order (the paper's stage has no
##      order) so the trial engine's +0.2 escalation limit clamps fewer patients. Stage 1 spreads over [0,1]; doses above
##      max_safe are lowered by the trial engine.
##   C7 start: continual first patient gets cfg$start (paper: 5 on 0-10 = 0.5, the same).
## Options (cfg$...): ms_model "weighted" (default; best sum of ranks in the paper's Table 3) / "saturating" /
##   "peaking"; ms_softmax (continual, default TRUE); ms_lambda; ms_eff_score; ms_beta (paper beta for continual,
##   69); ms_beta_stages (c(58.88, 294)); ms_pseudo_run (0.01); ms_pseudo_stages (c(0.01, 0.001)); ms_step (0.5 on
##   the x scale); ms_grid; ms_spread_levels (spread rule: NULL = N distinct doses as in the paper, or k levels
##   repeated, which gives the shared Beta safety rule more than one patient per dose).

`%||%` <- function(a, b) if (is.null(a)) b else a

## ------------------------------------------------------------------ optimizer (scipy 1.4.1 fmin port)
ms_nm <- function(fn, x0, xatol = 1e-4, fatol = 1e-4) {
  N <- length(x0)
  sim <- matrix(x0, N + 1L, N, byrow = TRUE)
  for (k in seq_len(N)) sim[k + 1L, k] <- if (x0[k] != 0) (1 + 0.05) * x0[k] else 0.00025
  maxit <- 200L * N
  fsim <- numeric(N + 1L)
  for (k in seq_len(N + 1L)) fsim[k] <- fn(sim[k, ])
  fcalls <- N + 1L
  o <- order(fsim); fsim <- fsim[o]; sim <- sim[o, , drop = FALSE]
  it <- 1L; N1 <- N + 1L
  while (fcalls < maxit && it < maxit) {
    if (isTRUE(max(abs(sim[-1L, , drop = FALSE] - rep(sim[1L, ], each = N))) <= xatol) &&
        isTRUE(max(abs(fsim[1L] - fsim[-1L])) <= fatol)) break
    xbar <- sim[1L, ]
    if (N > 1L) for (i in 2:N) xbar <- xbar + sim[i, ]
    xbar <- xbar / N
    xw <- sim[N1, ]
    xr <- 2 * xbar - xw
    fxr <- fn(xr); fcalls <- fcalls + 1L
    shrink <- FALSE
    if (isTRUE(fxr < fsim[1L])) {
      xe <- 3 * xbar - 2 * xw
      fxe <- fn(xe); fcalls <- fcalls + 1L
      if (isTRUE(fxe < fxr)) { sim[N1, ] <- xe; fsim[N1] <- fxe } else { sim[N1, ] <- xr; fsim[N1] <- fxr }
    } else if (isTRUE(fxr < fsim[N])) {
      sim[N1, ] <- xr; fsim[N1] <- fxr
    } else {
      if (isTRUE(fxr < fsim[N1])) {
        xc <- 1.5 * xbar - 0.5 * xw
        fxc <- fn(xc); fcalls <- fcalls + 1L
        if (isTRUE(fxc <= fxr)) { sim[N1, ] <- xc; fsim[N1] <- fxc } else shrink <- TRUE
      } else {
        xcc <- 0.5 * xbar + 0.5 * xw
        fxcc <- fn(xcc); fcalls <- fcalls + 1L
        if (isTRUE(fxcc < fsim[N1])) { sim[N1, ] <- xcc; fsim[N1] <- fxcc } else shrink <- TRUE
      }
      if (shrink) for (j in 2:N1) {
        sim[j, ] <- sim[1L, ] + 0.5 * (sim[j, ] - sim[1L, ])
        fsim[j] <- fn(sim[j, ]); fcalls <- fcalls + 1L
      }
    }
    o <- order(fsim); fsim <- fsim[o]; sim <- sim[o, , drop = FALSE]
    it <- it + 1L
  }
  list(par = sim[1L, ], value = fsim[1L], fcalls = fcalls, iter = it)
}

## ------------------------------------------------------------------ model curves (MSS shape_functions.py)
ms_sat <- function(x, p) {
  g <- min(6, abs(p[1])); mid <- abs(p[2]); m <- min(1, max(0, abs(p[3])))
  m / (1 + exp(-g * (x - mid)))
}
ms_peak <- function(x, p) {
  b1 <- min(6, abs(p[2])); b2 <- -abs(p[3])
  1 / (1 + exp(-(p[1] + b1 * x + b2 * x^2)))
}
ms_ord <- function(x, p) {
  w <- min(abs(p[1]), 6)
  c1 <- pnorm(p[2] - w * x); c2 <- pnorm(p[3] - w * x); c3 <- pnorm(p[4] - w * x)
  cbind(c1, c2 - c1, c3 - c2, 1 - c3)
}

## pooled data rows: x, y, w
ms_pool <- function(x, y, w) {
  if (!length(x)) return(list(x = numeric(0), y = numeric(0), w = numeric(0)))
  key <- paste(x, y)
  u <- !duplicated(key)
  list(x = x[u], y = y[u], w = as.vector(tapply(w, factor(key, levels = key[u]), sum)))
}
MS_PSE_E <- list(x = rep(c(1, 5, 9), each = 2), y = rep(c(1, 0), 3), n = c(10, 90, 50, 50, 90, 10))
MS_PSE_T <- list(x = rep(c(1, 9), each = 4), y = rep(0:3, 2), n = c(45, 35, 10, 10, 2, 3, 5, 90))

ms_eff_data <- function(x, y, wp) {
  a <- ms_pool(x, y, rep(1, length(x)))
  list(x = c(MS_PSE_E$x, a$x), y = c(MS_PSE_E$y, a$y), w = c(MS_PSE_E$n * wp, a$w))
}
ms_tox_data <- function(x, g, wp) {
  a <- ms_pool(x, g, rep(1, length(x)))
  list(x = c(MS_PSE_T$x, a$x), y = c(MS_PSE_T$y, a$y), w = c(MS_PSE_T$n * wp, a$w))
}
ms_nll_bin <- function(f) function(p, d) {
  pr <- f(d$x, p)
  L <- pr * d$y + (1 - pr) * (1 - d$y)
  L[!is.na(L) & L < 0] <- NaN
  -sum(d$w * log(L))
}
ms_nll_sat <- ms_nll_bin(ms_sat)
ms_nll_peak <- ms_nll_bin(ms_peak)
ms_nll_ord <- function(p, d) {
  P <- ms_ord(d$x, p)
  L <- P[cbind(seq_along(d$x), d$y + 1L)]
  L[!is.na(L) & L < 0] <- NaN
  -sum(d$w * log(L))
}

## fit the efficacy model (and the toxicity model if tox grades are given). Returns an efficacy curve function.
ms_fit <- function(x, yE, model = "weighted", wp = 0.01, g = NULL) {
  de <- ms_eff_data(x, yE, wp)
  out <- list(model = model)
  if (model %in% c("saturating", "weighted"))
    out$ps <- ms_nm(function(p) ms_nll_sat(p, de), c(1, 5, 0.8))$par
  if (model %in% c("peaking", "weighted"))
    out$pp <- ms_nm(function(p) ms_nll_peak(p, de), c(-1, 0.6, -0.05))$par
  if (model == "weighted") {
    da <- ms_pool(x, yE, rep(1, length(x)))
    nl <- c(ms_nll_sat(out$ps, da), ms_nll_peak(out$pp, da))
    u <- exp(-(nl - min(nl)))
    out$wt <- u / sum(u)
  }
  if (!is.null(g)) {
    dt <- ms_tox_data(x, g, wp)
    out$pt <- ms_nm(function(p) ms_nll_ord(p, dt), c(0.2, 0.2, 1, 2))$par
  }
  out
}
ms_eff_hat <- function(fit, q) switch(fit$model,
  saturating = ms_sat(q, fit$ps), peaking = ms_peak(q, fit$pp),
  weighted = fit$wt[1] * ms_sat(q, fit$ps) + fit$wt[2] * ms_peak(q, fit$pp))
ms_util_paper <- function(fit, q, s) {
  P <- ms_ord(q, fit$pt)
  ms_eff_hat(fit, q) * s[1] + (0 * P[, 1] + s[2] * P[, 2] + s[3] * P[, 3] + s[4] * P[, 4])
}

## softmax index draw over the grid (MSS soft_max L180-L193)
ms_softmax_draw <- function(U, beta, n = 1) {
  sc <- beta * U
  mx <- max(sc)
  if (mx >= 705) sc <- sc - (mx - 705)
  e <- exp(sc); pr <- e / sum(e)
  sample.int(length(U), n, replace = TRUE, prob = pr)
}
## escalation window (MSS min_and_max / acceptable_dose_from_chosen L244-L266)
ms_window <- function(chosen, q, prev, smin, smax, step) {
  if (length(prev)) {
    lo <- min(min(prev) - step, smin); hi <- max(max(prev) + step, smax)
  } else { lo <- smin; hi <- smax }
  if (!(lo %in% q)) lo <- min(q[q > lo])
  if (!(hi %in% q)) hi <- max(q[q < hi])
  if (chosen <= lo) return(lo)
  if (chosen >= hi) return(hi)
  chosen
}
ms_linspace <- function(a, b, n) if (n == 1) a else c(a, a + seq_len(n - 2) * ((b - a) / (n - 1)), b)
ms_argmax <- function(v) { v[is.na(v)] <- -Inf; which.max(v) }

## ------------------------------------------------------------------ paper scenarios (MSS scenarios_and_approaches.py L149-L236)
MS_SCEN <- list(
  S1 = list("saturating", c(1, 6, .9), c(1, 3, 9, 10.5), c(.133, -.006, -.051, -.133)),
  S2 = list("saturating", c(1.8, 2.5, .9), c(.5, 1, 4, 5), c(.133, -.006, -.051, -.133)),
  S3 = list("saturating", c(2.5, 2, .9), c(.5, .1, 2.5, 3), c(.133, -.006, -.051, -.133)),
  S4 = list("saturating", c(.7, 7.5, .9), c(.5, 1, 2, 5), c(.266, -.006, -.051, -.133)),
  S5 = list("saturating", c(.1, 8, 1), c(.5, 1, 4, 5), c(.266, -.006, -.051, -.133)),
  P1 = list("peaking", c(-9, 3, -3 / 14), c(1, 3, 9, 10.5), c(.133, -.006, -.051, -.133)),
  P2 = list("peaking", c(-4, 2, -2 / 12), c(.1, .1, .4, 1.5), c(.133, -.006, -.051, -.133)),
  P3 = list("peaking", c(-6, 5, -6 / (2 * 4)), c(.5, 1, 3, 5), c(.133, -.006, -.051, -.133)),
  P4 = list("peaking", c(-12, 2.5, -2.5 / (2 * 11)), c(.3, 1, 1.5, 2), c(.266, -.006, -.051, -.133)),
  P5 = list("peaking", c(0, 0.8, -0.8 / (2 * 6)), c(.1, .1, .4, 1.5), c(.133, -.006, -.051, -.133)),
  X1 = list("flat", .02, c(.5, 0, 3, 5), c(.133, -.006, -.051, -.133)),
  X2 = list("biphasic", c(.5, 3, 4, 6, .9, .5), c(.5, 1, 3, 5), c(.133, -.006, -.051, -.133)),
  X3 = list("biphasic", c(1, 2, 4, 7, .5, 2), c(.5, 1, 3, 5), c(.133, -.006, -.051, -.133)),
  X4 = list("hill", c(3, 1.2), c(.2, 1, 1.2, 2), c(.133, -.006, -.051, -.133)))
MS_SCEN <- lapply(MS_SCEN, function(z) setNames(z, c("f", "e", "t", "s")))

ms_true_eff <- function(sc, x) {
  e <- sc$e
  switch(sc$f, saturating = ms_sat(x, e), peaking = ms_peak(x, e),
         flat = rep(e, length(x)),
         biphasic = e[5] * e[6] / (1 + exp(-e[1] * (x - e[3]))) + e[5] * (1 - e[6]) / (1 + exp(-e[2] * (x - e[4]))),
         hill = e[2] * x / (e[1] + x))
}
ms_true_util <- function(sc, x) {
  P <- ms_ord(x, sc$t)
  ms_true_eff(sc, x) * sc$s[1] + (0 * P[, 1] + sc$s[2] * P[, 2] + sc$s[3] * P[, 3] + sc$s[4] * P[, 4])
}
ms_scen_range <- function(sc) {
  u <- ms_true_util(sc, ms_linspace(0, 10, 1001)); c(max = max(u), min = min(u))
}

## ------------------------------------------------------------------ one trial in the paper's own setting
## design: "uniform", "threestage", "standard", "balanced"; model: saturating/peaking/weighted
ms_paper_trial <- function(sc, design, model, seed, n = 30, beta_cont = 69, beta_st = c(58.88, 294)) {
  set.seed(seed)
  x <- numeric(0); yE <- integer(0); g <- integer(0)
  give <- function(d) {
    e <- as.integer(ms_true_eff(sc, d) > runif(length(d)))
    P <- ms_ord(d, sc$t); u <- runif(length(d))
    t <- as.integer(P[, 1] < u) + as.integer(P[, 1] + P[, 2] < u) + as.integer(P[, 1] + P[, 2] + P[, 3] < u)
    x <<- c(x, d); yE <<- c(yE, e); g <<- c(g, t)
  }
  q101 <- ms_linspace(0, 10, 101)
  if (design == "uniform") {
    give(ms_linspace(0, 10, n)); q <- ms_linspace(0, 10, 1001); smin <- 0; smax <- 10; step <- 1
  } else if (design == "threestage") {
    sz <- c(10, 10, 10) * n / 30
    give(ms_linspace(0, 10, sz[1]))
    for (k in 1:2) {
      f <- ms_fit(x, yE, model, c(0.01, 0.001)[k], g)
      give(q101[ms_softmax_draw(ms_util_paper(f, q101, sc$s), beta_st[k], sz[k + 1])])
    }
    q <- q101; smin <- 0; smax <- 10; step <- 1
  } else {
    q <- q101; smin <- 5; smax <- 5; step <- 0.5
    give(5)
    for (i in 2:n) {
      f <- ms_fit(x, yE, model, 0.01, g)
      U <- ms_util_paper(f, q, sc$s)
      j <- if (design == "balanced") ms_softmax_draw(U, beta_cont) else ms_argmax(U)
      give(ms_window(q[j], q, x, smin, smax, step))
    }
  }
  f <- ms_fit(x, yE, model, 0, g)
  U <- ms_util_paper(f, q, sc$s)
  dh <- ms_window(q[ms_argmax(U)], q, x, smin, smax, step)
  pred <- ms_util_paper(f, dh, sc$s)
  rg <- ms_scen_range(sc)
  tu <- ms_true_util(sc, dh)
  avg <- (sum(yE == 1) * sc$s[1] + sum(g == 1) * sc$s[2] + sum(g == 2) * sc$s[3] + sum(g == 3) * sc$s[4]) / length(x)
  data.frame(dhat = dh, pred = pred, true_u = tu, avg_util = avg,
             psr = 100 * (1 - (tu - rg[["min"]]) / (rg[["max"]] - rg[["min"]])),
             inacc = pred - tu, ar = rg[["max"]] - avg,
             par = 100 * (1 - (avg - rg[["min"]]) / (rg[["max"]] - rg[["min"]])))
}

## ------------------------------------------------------------------ Set A rule objects (common goal)
ms_opt <- function(cfg) list(
  model = cfg$ms_model %||% "weighted", lambda = cfg$ms_lambda %||% 0.05, s0 = cfg$ms_eff_score %||% 0.133,
  beta = cfg$ms_beta %||% 69, beta_st = cfg$ms_beta_stages %||% c(58.88, 294),
  wrun = cfg$ms_pseudo_run %||% 0.01, wst = cfg$ms_pseudo_stages %||% c(0.01, 0.001),
  step = cfg$ms_step %||% 0.5, grid = cfg$ms_grid %||% cfg$grid, softmax = cfg$ms_softmax %||% TRUE)

ms_goal_util <- function(fit, q, cfg, o) pmin(ms_eff_hat(fit, q), cfg$p_goal) - o$lambda * q / 10

## lowest admissible grid dose with fitted p >= p_goal, final fit without pseudo-data
ms_goal_recommend <- function(obs, cfg, o, window = NULL) {
  if (!nrow(obs)) return(NA_real_)
  q <- 10 * o$grid
  f <- ms_fit(10 * obs$dose, obs$y, o$model, 0)
  ok <- q <= 10 * cfg$max_safe + 1e-9
  if (!is.null(window)) ok <- ok & q >= window[1] - 1e-9 & q <= window[2] + 1e-9
  p <- ms_eff_hat(f, q)
  k <- which(ok & !is.na(p) & p >= cfg$p_goal - 1e-9)
  if (length(k)) o$grid[k[1]] else NA_real_
}

rule_A_spread <- list(
  name = "R0555_spread", when = "stage", n_stages = 1,
  init = function(cfg) list(),
  next_dose = function(obs, state, n_next, cfg) {
    o <- ms_opt(cfg)
    L <- cfg$ms_spread_levels      # NULL (default, paper D1): n_next distinct doses; k: k even levels, repeated
    d <- if (is.null(L)) ms_linspace(min(o$grid), max(o$grid), n_next)
         else sort(rep_len(ms_linspace(min(o$grid), max(o$grid), L), n_next))
    list(dose = d, dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) list(dose = ms_goal_recommend(obs, cfg, ms_opt(cfg)), dose2 = NA, state = state)
)

rule_A_threestage <- list(
  name = "R0555_threestage", when = "stage", n_stages = 3,
  init = function(cfg) list(),
  next_dose = function(obs, state, n_next, cfg) {
    o <- ms_opt(cfg)
    s <- cfg$stage
    if (s == 1 || !nrow(obs)) {
      d <- ms_linspace(min(o$grid), max(o$grid), n_next)
    } else {
      k <- min(s - 1, 2)
      cand <- o$grid[o$grid <= cfg$max_safe + 1e-9]
      if (!length(cand)) cand <- min(o$grid)
      f <- ms_fit(10 * obs$dose, obs$y, o$model, o$wst[k])
      U <- ms_goal_util(f, 10 * cand, cfg, o)
      d <- sort(cand[ms_softmax_draw(U, o$beta_st[k] * o$s0, n_next)])
    }
    list(dose = d, dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) list(dose = ms_goal_recommend(obs, cfg, ms_opt(cfg)), dose2 = NA, state = state)
)

ms_cont_window <- function(prev_x, start_x, step, q) {
  lo <- if (length(prev_x)) min(min(prev_x) - step, start_x) else start_x
  hi <- if (length(prev_x)) max(max(prev_x) + step, start_x) else start_x
  if (!(lo %in% q)) lo <- min(q[q > lo - 1e-9])
  if (!(hi %in% q)) hi <- max(q[q < hi + 1e-9])
  c(lo, hi)
}

rule_A_continual <- list(
  name = "R0555_continual", when = "patient",
  init = function(cfg) list(given = numeric(0)),
  next_dose = function(obs, state, n_next, cfg) {
    o <- ms_opt(cfg)
    q <- 10 * o$grid
    prev <- round(10 * c(obs$dose, state$given), 10)
    if (!length(prev)) {
      d <- cfg$start
    } else {
      cand <- which(q <= 10 * cfg$max_safe + 1e-9)
      if (!length(cand)) cand <- 1L
      if (nrow(obs)) {
        f <- ms_fit(10 * obs$dose, obs$y, o$model, o$wrun)
        U <- ms_goal_util(f, q[cand], cfg, o)
        j <- cand[if (o$softmax) ms_softmax_draw(U, o$beta * o$s0) else ms_argmax(U)]
      } else j <- cand[ms_argmax(-abs(q[cand] - 10 * cfg$start))]   # nothing observed yet: stay at the start
      w <- ms_cont_window(prev, 10 * cfg$start, o$step, q)
      d <- min(max(q[j], w[1]), w[2]) / 10
    }
    state$given <- c(state$given, rep(d, n_next))
    list(dose = rep(d, n_next), dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) {
    o <- ms_opt(cfg)
    w <- if (nrow(obs)) ms_cont_window(round(10 * obs$dose, 10), 10 * cfg$start, o$step, 10 * o$grid) else NULL
    list(dose = ms_goal_recommend(obs, cfg, o, w), dose2 = NA, state = state)
  }
)

rule_A_continual_standard <- modifyList(rule_A_continual, list(name = "R0555_continual_standard",
                                                               options = list(ms_softmax = FALSE)))

RULES_CONTINUAL <- list(R0555_spread = rule_A_spread, R0555_threestage = rule_A_threestage,
                        R0555_continual = rule_A_continual)
