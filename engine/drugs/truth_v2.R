## Set A V2 truth. Source it; run it as a script to print the tables and write
## truth_v2_levels.csv and truth_v2_goals.csv.
##
## A truth object: list(name, two = FALSE/TRUE, desc, p_pl (true placebo rate), p_resp(d) / p_resp(d1, d2),
##   p_tox(d) / p_tox(d1, d2)). Doses are on [0, 1] (placebo = 0, or (0, 0)), so the same object serves the 5 main
##   levels, the continuous-dose sensitivity levels seq(0.05, 1, 0.05) and the two-drug grids.
## truth_info(tr, levels, p_goal, tox_limit) gives, for a set of levels (vector, or a 2-column matrix of pairs):
##   p (response), t (toxicity), unsafe = t > tox_limit,
##   goal      = lowest SAFE level with p >= p_goal (absolute goal; NA = no such level, the correct decision is no-go),
##   goal_eff  = lowest level with p >= p_goal ignoring safety (differs from goal only when toxicity binds, e.g. S7),
##   goal_rel  = lowest SAFE level with p >= p_pl + 0.20 (goal relative to the TRUE placebo rate),
##   and the index of each in `levels`. "Lowest" for pairs = smallest d1 + d2, ties: smaller |d1 - d2|, then d1.
## A tolerance of 1e-9 counts p exactly at the goal as reaching it.
##
## Toxicity (all scenarios unless stated): logit p_tox(d) = logit(0.05) + b d with p_tox(c) = 0.30 at c = 0.95
##   so level 1.0 (p_tox 0.324) is unsafe. Exception, stated: S2 and S8 need level 1.0 to be a safe
##   goal ("goal only at 1.0" / "relative goal only at 1.0"; with c = 0.95 S2 would be the same as S7), so their
##   toxicity reaches 0.30 at c = 1.05 (p_tox(1.0) = 0.278).
## Scenarios (placebo 0.30 unless stated; values at levels 0.2/0.4/0.6/0.8/1.0 in truth_v2_levels.csv):
##   S0 null: 0.30 everywhere.
##   S1 logistic, p(0) = 0.30, p(0.6) = 0.53: goal 0.6 (the planned guess); p(0.8) = 0.61 is already too high.
##   S2 logistic, p(0) = 0.30, p(1) = 0.53: goal only at 1.0 (guess too low); p(0.8) = 0.48.
##   S3 Emax 0.30 + 0.35 d / (0.10 + d): goal 0.2 (guess too high), p(0.2) = 0.533.
##   S4 Emax 0.30 + E d / (ED50 + d), ED50 = 0.4135, E = 0.311 (p(0.8) = 0.505, p(1) = 0.52): goal first at 0.8, just.
##   S5 peaking 0.30 + 1.04 d (1 - d): 0.47 / 0.55 / 0.55 / 0.47 / 0.30: goal reached only at 0.4-0.6 (goal 0.4).
##   S6 logistic, p(0) = 0.30, p(1) = 0.45: unreachable (no-go).
##   S7 efficacy of S2 (goal 1.0) but toxicity crosses 0.30 at c = 0.70 (p_tox(0.8) = 0.37): correct = no-go.
##   S8 placebo 0.40, piecewise linear 0.40 / 0.46 / 0.51 / 0.55 / 0.58 / 0.62 at 0 / 0.2 / ... / 1.0: absolute goal
##      0.4; goal relative to placebo (0.60) only at 1.0.
##   S1c option: S1 with response and toxicity correlated (latent Gaussian copula, rho = 0.3); the engine reads
##      tr$rho_rt (0 elsewhere).
## Calibration curves (not reporting scenarios), toxicity as above:
##   C0 logistic p(0) = 0.30, p(1) = 0.42 (no goal); C1 Emax 0.30 + 0.385 d / (0.3 + d), goal 0.4 (p = 0.52);
##   C2 sigmoid Emax 0.30 + 0.30 d^4 / (0.65^4 + d^4), goal 0.8 (p = 0.509).
## Random curves, random_truth(seed): one curve per seed (RNG seeded with seed, state restored afterwards):
##   Emax or sigmoid Emax (50/50); placebo U(0.15, 0.35); maximum effect U(0, 0.45) = the effect at the top level 1.0
##   (as maxEff in DoseFinding::Mods), before any peaking; ED50 U(0.1, 1); Hill U(1, 4) for sigmoid. Peaking in 20% of draws: effect
##   multiplied by 1 - delta * max(0, d - d_pk) / (1 - d_pk), d_pk U(0.3, 0.8), delta U(0.3, 1). Toxicity logistic
##   with p_tox(0) = 0.05 and the dose at which it reaches 0.30 U(0.6, 1.5).
## Two drugs (separate table): p2(d1, d2) = f(s), s = 0.25 (d1 + d2) + 0.5 sqrt(d1 d2) (s = d on the diagonal),
##   tox p_tox((d1 + d2) / 2), for S0-S6 ("S1_2d" etc.). Grids: levels2_grid(3) = {0.2, 0.6, 1.0}^2,
##   levels2_grid(5) = {0.2..., 1.0}^2 (rows of expand.grid(d1, d2); placebo (0, 0) is not a row).

SETA2_LEVELS <- c(0.2, 0.4, 0.6, 0.8, 1.0)
SETA2_TOL <- 1e-9
SETA2_TOX_CROSS <- 0.95

tox_logistic <- function(cross = SETA2_TOX_CROSS, p0 = 0.05, limit = 0.30) {
  a <- qlogis(p0); b <- (qlogis(limit) - qlogis(p0)) / cross
  function(d) plogis(a + b * d)
}
logis_through <- function(p0, d1, p1) {
  a <- qlogis(p0); b <- (qlogis(p1) - qlogis(p0)) / d1
  function(d) plogis(a + b * d)
}
emax_curve <- function(p0, E, ed50) function(d) p0 + E * d / (ed50 + d)
sigemax_curve <- function(p0, E, ed50, h) function(d) p0 + E * d^h / (ed50^h + d^h)

S4_ED50 <- 0.4135; S4_E <- 0.22 * (1 + S4_ED50)

SETA2_SCEN <- list(
  S0 = list(desc = "null, flat 0.30", f = function(d) rep(0.30, length(d))),
  S1 = list(desc = "logistic, goal at the guess 0.6", f = logis_through(0.30, 0.6, 0.53)),
  S2 = list(desc = "logistic, goal only at 1.0 (guess too low)", f = logis_through(0.30, 1.0, 0.53),
            tox = tox_logistic(1.05)),
  S3 = list(desc = "Emax, goal at 0.2 (guess too high)", f = emax_curve(0.30, 0.35, 0.10)),
  S4 = list(desc = "Emax plateau, goal first at 0.8 (just)", f = emax_curve(0.30, S4_E, S4_ED50)),
  S5 = list(desc = "peaking, goal only at 0.4-0.6", f = function(d) 0.30 + 1.04 * d * (1 - d)),
  S6 = list(desc = "maximum 0.45, unreachable", f = logis_through(0.30, 1.0, 0.45)),
  S7 = list(desc = "goal at 1.0 but toxicity > 0.30 from 0.8 (no-go)", f = logis_through(0.30, 1.0, 0.53),
            tox = tox_logistic(0.70)),
  S8 = list(desc = "placebo 0.40, absolute goal 0.4, relative goal only 1.0",
            f = approxfun(c(0, 0.2, 0.4, 0.6, 0.8, 1.0), c(0.40, 0.46, 0.51, 0.55, 0.58, 0.62), rule = 2),
            tox = tox_logistic(1.05)),
  S1c = list(desc = "S1 with response-toxicity correlation 0.3", f = logis_through(0.30, 0.6, 0.53), rho = 0.3),
  C0 = list(desc = "calibration: maximum 0.42, no goal", f = logis_through(0.30, 1.0, 0.42)),
  C1 = list(desc = "calibration: Emax, goal at 0.4", f = emax_curve(0.30, 0.385, 0.3)),
  C2 = list(desc = "calibration: sigmoid, goal at 0.8", f = sigemax_curve(0.30, 0.30, 0.65, 4))
)
SETA2_SCENARIOS <- paste0("S", 0:8)
SETA2_CALIB <- c("C0", "C1", "C2")
SETA2_SCENARIOS_2D <- paste0("S", 0:6, "_2d")

s_index2 <- function(d1, d2) 0.25 * (d1 + d2) + 0.5 * sqrt(pmax(d1, 0) * pmax(d2, 0))

levels2_grid <- function(k = 3) {
  v <- if (k == 3) c(0.2, 0.6, 1.0) else round(seq(0.2, 1, length.out = k), 10)
  g <- as.matrix(expand.grid(d1 = v, d2 = v)); dimnames(g) <- list(NULL, c("d1", "d2")); g
}

## get_truth_v2("S1"), get_truth_v2("C0"), get_truth_v2("S1_2d")
get_truth_v2 <- function(name) {
  two <- grepl("_2d$", name); key <- sub("_2d$", "", name)
  sc <- SETA2_SCEN[[key]]
  if (is.null(sc)) stop("unknown scenario ", name)
  f <- sc$f; tx <- sc$tox %||% tox_logistic()
  if (two && !key %in% paste0("S", 0:6)) stop("two-drug versions exist for S0-S6 only")
  if (!two) {
    list(name = name, key = key, two = FALSE, desc = sc$desc, p_pl = f(0), p_resp = f, p_tox = tx,
         rho_rt = sc$rho %||% 0)
  } else {
    list(name = name, key = key, two = TRUE, desc = paste(sc$desc, "(two drugs)"), p_pl = f(0),
         p_resp = function(d1, d2) f(s_index2(d1, d2)), p_tox = function(d1, d2) tx((d1 + d2) / 2), rho_rt = 0)
  }
}

random_truth <- function(seed) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  u <- runif(10)
  sig <- u[1] < 0.5
  p0 <- 0.15 + 0.20 * u[2]; E <- 0.45 * u[3]; ed50 <- 0.1 + 0.9 * u[4]; h <- if (sig) 1 + 3 * u[5] else 1
  pk <- u[6] < 0.20; dpk <- 0.3 + 0.5 * u[7]; dl <- 0.3 + 0.7 * u[8]
  cross <- 0.6 + 0.9 * u[9]
  base <- function(d) E * (d^h / (ed50^h + d^h)) / (1 / (ed50^h + 1))     # effect at the top level 1.0 = E
  f <- if (!pk) function(d) p0 + base(d) else
    function(d) p0 + base(d) * (1 - dl * pmax(0, d - dpk) / (1 - dpk))
  list(name = sprintf("R%d", seed), key = "random", two = FALSE,
       desc = sprintf("%s p0=%.3f E=%.3f ED50=%.3f h=%.2f%s tox30=%.3f", if (sig) "sigEmax" else "Emax", p0, E,
                      ed50, h, if (pk) sprintf(" peak d=%.2f drop=%.2f", dpk, dl) else "", cross),
       p_pl = p0, p_resp = f, p_tox = tox_logistic(cross), rho_rt = 0,
       par = c(sig = sig, p0 = p0, E = E, ed50 = ed50, h = h, peak = pk, d_pk = dpk, delta = dl, tox30 = cross))
}

## order of "lowest" for levels (vector or 2-col matrix)
lev_order <- function(LV) {
  LV <- as.matrix(LV)
  if (ncol(LV) == 1) order(LV[, 1]) else order(rowSums(LV), abs(LV[, 1] - LV[, 2]), LV[, 1])
}

truth_info <- function(tr, levels = SETA2_LEVELS, p_goal = 0.50, tox_limit = 0.30, rel_delta = 0.20,
                       window = 0.10) {
  LV <- as.matrix(levels)
  p <- if (ncol(LV) == 1) tr$p_resp(LV[, 1]) else tr$p_resp(LV[, 1], LV[, 2])
  t <- if (ncol(LV) == 1) tr$p_tox(LV[, 1]) else tr$p_tox(LV[, 1], LV[, 2])
  unsafe <- t > tox_limit + 1e-12
  o <- lev_order(LV)
  first <- function(ok) { k <- o[ok[o]]; if (length(k)) k[1] else NA_integer_ }
  g_rel <- tr$p_pl + rel_delta
  list(p = p, t = t, unsafe = unsafe, p_pl = tr$p_pl, p_goal = p_goal, p_goal_rel = g_rel, window = window,
       goal_i = first(p >= p_goal - SETA2_TOL & !unsafe),
       goal_eff_i = first(p >= p_goal - SETA2_TOL),
       goal_rel_i = first(p >= g_rel - SETA2_TOL & !unsafe),
       ## levels whose response lies in the go-correct window and that are safe
       n_in_window = sum(p >= p_goal - SETA2_TOL & p <= p_goal + window + SETA2_TOL & !unsafe),
       n_in_window_rel = sum(p >= g_rel - SETA2_TOL & p <= g_rel + window + SETA2_TOL & !unsafe))
}

lev_label <- function(LV, i) {
  LV <- as.matrix(LV)
  if (is.na(i)) return(NA_character_)
  paste(format(LV[i, ], nsmall = 1), collapse = ",")
}

if (sys.nframe() == 0L) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
  out <- "engine/drugs"
  nm <- c(SETA2_SCENARIOS, "S1c", SETA2_CALIB)
  lev <- SETA2_LEVELS
  tab <- do.call(rbind, lapply(nm, function(s) {
    tr <- get_truth_v2(s); ti <- truth_info(tr, lev)
    data.frame(scen = s, p_pl = round(tr$p_pl, 3), t(setNames(round(ti$p, 3), paste0("p", lev))),
               t(setNames(round(ti$t, 3), paste0("t", lev))),
               goal = lev[ti$goal_i], goal_eff = lev[ti$goal_eff_i], goal_rel = lev[ti$goal_rel_i],
               win = ti$n_in_window, check.names = FALSE)
  }))
  print(tab, row.names = FALSE)
  write.csv(tab, file.path(out, "truth_v2_levels.csv"), row.names = FALSE)
  ## two-drug goals
  g2 <- do.call(rbind, lapply(SETA2_SCENARIOS_2D, function(s) {
    tr <- get_truth_v2(s)
    r <- lapply(c(3, 5), function(k) { L <- levels2_grid(k); ti <- truth_info(tr, L)
      c(lev_label(L, ti$goal_i), round(if (is.na(ti$goal_i)) NA else ti$p[ti$goal_i], 3)) })
    data.frame(scen = s, goal_3x3 = r[[1]][1], p_3x3 = r[[1]][2], goal_5x5 = r[[2]][1], p_5x5 = r[[2]][2])
  }))
  cat("\n"); print(g2, row.names = FALSE)
  ## random curves: summary of 5000
  ri <- t(vapply(1:5000, function(k) {
    tr <- random_truth(20261206 + 5e6 + k); ti <- truth_info(tr, lev)
    c(goal = !is.na(ti$goal_i), goal_rel = !is.na(ti$goal_rel_i), win = ti$n_in_window > 0,
      peak = tr$par[["peak"]], unsafe1 = ti$unsafe[5])
  }, numeric(5)))
  cat(sprintf("\nrandom curves (5000): P(abs goal exists) %.3f, P(rel goal exists) %.3f, P(some level in window) %.3f, peaking %.3f, P(level 1.0 unsafe) %.3f\n",
              mean(ri[, 1]), mean(ri[, 2]), mean(ri[, 3]), mean(ri[, 4]), mean(ri[, 5])))
  write.csv(g2, file.path(out, "truth_v2_goals_2d.csv"), row.names = FALSE)
}
