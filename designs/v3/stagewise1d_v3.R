# lago_v2.R -- LAGO rules adapted to. lago.R (V1) is unchanged and is
# V3 copy (designs/v3/stagewise1d_v3.R; designs/base/lago_v2.R is unchanged): only rule_A_stagewise's
#   recommend changed. It also returns v3stat = rbind(eta_hat, se) at the candidate levels, so the selection
#   can be re-applied at any rec_conf (eta_hat - qnorm(rec_conf) se >= logit(p_goal) - 1e-12, lowest level first).
#   The learning (next_dose, which always uses the point estimate) is unchanged.
#
# 2509.11479. See the paper sections 2-4, 6, 11.
#
# Objects
#   rule_A_stagewise Set A, 5 manufactured levels, placebo allocated by the trial engine (A3).
#   rule_A2_stagewise     Set A two-drug table (cfg$levels2), same rule on (d1, d2), cost = d1 + d2.
#   rule_B_lago           Set B, B3 (3 stages). Variants by tune (cfg$tune) or by the fixed objects
#   rule_B_lago2          B3-2 (2 stages),
#   rule_B_lago_t         B3t (period term = stage factor in the rule's model),
#   lago_v2_tune(rule, tune)  returns the rule with tune applied as its defaults (and n_stages / n_stages_needed
#                         set from tune$n_stages), for trial engines that read the stage count from the rule object.
#
# SET A RULE (stage-wise re-optimization; LAGO's step on individual patients)
#   when = "stage", n_stages = 3 (tune n_stages = 2 gives the 2-stage variant). own_safety = FALSE: the
#   trial engine applies the shared safety rule and passes cfg$open; the rule only ever returns open levels.
#   Stage 1: every non-placebo patient at cfg$start (planned guess 0.6; if not open, the highest open level
#   below it, else the lowest open level), spread as below.
#   At each later stage boundary: logistic fit logit p = b0 + b1 d on all OBSERVED patients (obs$observed;
#   placebo patients included at d = 0 when tune use_placebo = TRUE, as LAGO includes control centers at
#   x = 0). Next stage level = lowest OPEN level with p_hat >= p_goal (LAGO's cheapest package with
#   cost = dose); if no open level reaches the goal, the shrinkage rule towards the
#   previous level on the continuous scale [0, 1], then snapped to the nearest open level.
#   recommend: same fit on all observed outcomes; lowest open level whose goal criterion holds; NA = no-go.
#     V2.3: only eligible levels (cfg$elig, >= 3 rule patients with an observed outcome at the
#     level at the end) are candidates, so the rule never names a level that no patient received.
#     Criterion: eta_hat(d) - qnorm(rec_conf) * se(eta_hat(d)) >= logit(p_goal) (Wald, logit scale).
#     rec_conf = 0.5 is the point-estimate rule of [B] (p_hat >= p_goal); larger values require more evidence.
#
# SET B RULE (B3, B3-2, B3t)
#   As V1 (lago.R header): stage 1 at cfg$start; after each stage the pooled logistic fit on all centers,
#   controls at x = (0, 0) (V2: control centers are in every stage, obs$arm == "ctl"); the cheapest
#   package with p_hat(z_ref) >= p_goal by the linear-cost greedy optimizer; shrinkage when the goal is not
#   reachable. Components are the DELIVERED levels in obs (V2 trial engine).
#   B3t: the fit adds a stage factor (period term); predictions for the next stage and for recommend use the
#   latest observed stage's period effect.
#   recommend: goal criterion as in Set A with rec_conf (0.5 = [B] point estimate); NA if no package meets it.
#
# STATED CHANGES (V2, on top of V1 changes A1-A3, B1-B3 in lago.R)
#   V2-A1. Levels replace the 0.05 grid. The within-stage spread (V1 change A1) is in level steps: tune spread = 1
#          cycles patients over (level below, level, level above) among open levels (clamped at the ends);
#          spread = 0 gives everyone the stage level (the slope is still identified through placebo patients).
#   V2-A2. Only observed outcomes (observed = TRUE, y not NA) enter the fit (calendar time / dropout).
#   V2-A3. The goal is the absolute p_goal = 0.50 (cfg$p_goal); the rule needs no change (cost = dose).
#   V2-A4. Recommendation criterion rec_conf (above) as a declared tuning constant; the paper's value is 0.5.
#   V2-B1. obs carries control centers in every stage; z is used only if present and varying.
#   V2-B2. B3t period term is our addition, not in [B] (whose model has no time effect).
#
# TUNING CONSTANTS (tune_grid; the first element is the paper's default)
#   Set A: n_stages {3 (default), 2}; spread {1 (V1 default), 0}; rec_conf {0.5 (paper), 0.7, 0.8};
#          use_placebo {TRUE (paper: controls at x = 0)} plus one setting with FALSE. 13 settings.
#          V2.2, two-drug object only (A2_TUNE_GRID): settings 1-13 as above plus 16 settings with the forced
#          stage-1 spread spread1 = "corners" (start pair + the 4 corner pairs) x spread {1, 0} x n_stages {3, 2} x
#          rec_conf {0.5, 0.7, 0.8, 0.9}: 29 settings. spread1 absent = V2 behavior.
#   Set B: n_stages {3, 2}; period {FALSE (paper), TRUE}; rec_conf {0.5 (paper), 0.7, 0.8}. 12 settings.
#          V2.2: rule_B_lago / rule_B_lago2 / rule_B_lago_t add rec_conf {0.85, 0.9, 0.95, 0.975, 0.99} at their
#   Fixed (not tuned): shrinkage beta_min = beta_max / 2; Haldane 0.5 fallback (V1 change A2);
# APPROXIMATIONS: none (closed-form logistic MLE by glm.fit; no MCMC).

# lago.R is always sourced first, so the V2 objects below replace its V1 objects of the same name
source("designs/base/lago.R")
`%||%` <- function(a, b) if (is.null(a)) b else a

lago_v2_tune <- function(rule, tune) {
  d <- rule$defaults; d[names(tune)] <- tune
  rule$make(d)            # rebuilt so the closures see the new defaults; n_stages(_needed) follow tune
}
lago_v2_par <- function(rule_defaults, cfg) {
  p <- rule_defaults
  if (!is.null(cfg$tune)) p[names(cfg$tune)] <- cfg$tune
  p
}

# ------------------------------------------------ fast logistic fit (patients) with vcov
# X: model matrix (with intercept column). Returns list(b, V, ok).
lago_v2_glm <- function(X, y) {
  f <- suppressWarnings(stats::glm.fit(X, y, family = stats::binomial()))
  b <- f$coefficients
  mu <- f$fitted.values
  ok <- isTRUE(f$converged) && all(is.finite(b)) && max(abs(X %*% b)) < 15
  V <- if (all(is.finite(b))) tryCatch(solve(crossprod(X * sqrt(mu * (1 - mu)))), error = function(e) NULL) else NULL
  list(b = b, V = V, ok = ok && !is.null(V))
}
# Fit with the Haldane fallback (0.5 success + 0.5 failure at each distinct design row, weights 0.5 each).
lago_v2_fitA <- function(X, y) {
  f <- lago_v2_glm(X, y)
  if (f$ok) return(f)
  key <- apply(X, 1, paste, collapse = "_")
  U <- X[!duplicated(key), , drop = FALSE]
  Xa <- rbind(X, U, U); ya <- c(y, rep(1, nrow(U)), rep(0, nrow(U)))
  w <- c(rep(1, length(y)), rep(0.5, 2 * nrow(U)))
  g <- suppressWarnings(stats::glm.fit(Xa, ya, weights = w, family = stats::binomial()))
  b <- g$coefficients; mu <- g$fitted.values
  V <- if (all(is.finite(b))) tryCatch(solve(crossprod(Xa * sqrt(w * mu * (1 - mu)))), error = function(e) NULL) else NULL
  list(b = b, V = V, ok = isTRUE(g$converged) && all(is.finite(b)) && !is.null(V), haldane = TRUE)
}
# lowest candidate (rows of D, already ordered by cost) meeting the goal criterion; NA index if none
lago_v2_first_ok <- function(f, D, goal, conf) {
  if (is.null(f$V) || !all(is.finite(f$b))) return(NA_integer_)
  Xc <- cbind(1, D)
  eta <- drop(Xc %*% f$b)
  se <- sqrt(pmax(0, rowSums((Xc %*% f$V) * Xc)))
  ok <- which(eta - stats::qnorm(conf) * se >= stats::qlogis(goal) - 1e-12)
  if (length(ok)) ok[1] else NA_integer_
}

# ======================================================================= Set A
lago_v2_grid <- function(G) lapply(seq_len(nrow(G)), function(i) as.list(G[i, , drop = FALSE]))
A_TUNE_GRID <- c(
  lago_v2_grid(expand.grid(rec_conf = c(0.5, 0.7, 0.8), spread = c(1, 0), n_stages = c(3, 2),
                           use_placebo = TRUE, KEEP.OUT.ATTRS = FALSE)[, c("n_stages", "spread", "rec_conf", "use_placebo")]),
  list(list(n_stages = 3, spread = 1, rec_conf = 0.5, use_placebo = FALSE)))

make_rule_A_stagewise_v2 <- function(defaults = A_TUNE_GRID[[1]]) {
  lv_of <- function(cfg) cfg$levels %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
  open_of <- function(cfg, lv) { o <- cfg$open %||% rep(TRUE, length(lv)); if (length(o) != length(lv)) o <- rep(TRUE, length(lv)); as.logical(o) }
  obs_used <- function(obs, p) {
    if (is.null(obs) || !nrow(obs)) return(NULL)
    keep <- !is.na(obs$y)
    if (!is.null(obs$observed)) keep <- keep & as.logical(obs$observed)
    if (!p$use_placebo && !is.null(obs$placebo)) keep <- keep & !as.logical(obs$placebo)
    o <- obs[keep, , drop = FALSE]
    if (!nrow(o)) NULL else o
  }
  fit_obs <- function(o) if (is.null(o) || length(unique(o$dose)) < 2) NULL else lago_v2_fitA(cbind(1, o$dose), o$y)
  snap_open <- function(v, lv, open) { io <- which(open); io[which.min(abs(lv[io] - v))] }
  rule <- list(
    name = "stagewise", when = "stage", n_stages = defaults$n_stages, own_safety = FALSE,
    tune_grid = A_TUNE_GRID, defaults = defaults,
    init = function(cfg) list(i = NA_integer_, k = 0, log = list()),
    next_dose = function(obs, state, n_next, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      lv <- lv_of(cfg); open <- open_of(cfg, lv)
      if (!any(open)) return(list(dose = rep(lv[1], n_next), state = state))  # trial engine stops accrual
      state$k <- state$k + 1
      if (is.na(state$i)) {                              # stage 1: planned guess
        s0 <- cfg$start %||% 0.6
        cand <- which(open & lv <= s0 + 1e-9)
        state$i <- if (length(cand)) max(cand) else min(which(open))
        state$log[[state$k]] <- list(i = state$i, how = "start")
      } else {
        f <- fit_obs(obs_used(obs, p))
        how <- "keep"
        if (!is.null(f) && all(is.finite(f$b))) {
          io <- which(open)
          j <- lago_v2_first_ok(f, matrix(lv[io], ncol = 1), cfg$p_goal, 0.5)
          if (!is.na(j)) { state$i <- io[j]; how <- "goal" }
          else {
            xs <- lago_shrink(f$b[1], f$b[2], 0, 1, cfg$p_goal, lv[state$i])
            state$i <- snap_open(xs, lv, open); how <- "shrink"
          }
        }
        if (!open[state$i]) state$i <- snap_open(lv[state$i], lv, open)   # closed since: nearest open
        state$log[[state$k]] <- list(i = state$i, how = how, b = if (!is.null(f)) f$b else NA)
      }
      io <- which(open); pos <- match(state$i, io)
      if (p$spread > 0) {
        off <- c(-1, 0, 1)[(seq_len(n_next) - 1) %% 3 + 1] * p$spread
        dose <- lv[io[pmin(length(io), pmax(1, pos + off))]]
      } else dose <- rep(lv[state$i], n_next)
      list(dose = dose, state = state)
    },
    recommend = function(obs, state, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      lv <- lv_of(cfg); open <- open_of(cfg, lv)
      f <- fit_obs(obs_used(obs, p))
      ## V2.3: only ELIGIBLE open levels (cfg$elig: >= 3 observed rule patients) may be chosen
      el <- cfg$elig; if (is.null(el) || length(el) != length(lv)) el <- rep(TRUE, length(lv))
      open <- open & as.logical(el)
      ## V3: v3stat rows eta_hat and se(eta_hat) at the candidate levels (re-scoring at any rec_conf)
      st <- matrix(NA_real_, 2L, length(lv))
      if (is.null(f) || !any(open)) return(list(dose = NA, state = state, v3stat = st))
      io <- which(open)
      if (!is.null(f$V) && all(is.finite(f$b))) {
        Xc <- cbind(1, lv[io])
        st[1, io] <- drop(Xc %*% f$b); st[2, io] <- sqrt(pmax(0, rowSums((Xc %*% f$V) * Xc)))
      }
      j <- lago_v2_first_ok(f, matrix(lv[io], ncol = 1), cfg$p_goal, p$rec_conf)
      list(dose = if (is.na(j)) NA else lv[io[j]], state = state, v3stat = st)
    })
  rule$make <- function(d) make_rule_A_stagewise_v2(d)
  rule
}
rule_A_stagewise <- make_rule_A_stagewise_v2()

# --------------------------------------------- Set A, two drugs (levels2 = matrix of (d1, d2) rows)
# obs doses: a two-column matrix column `dose`, or columns dose1/dose2, or dose/dose2.
lago_v2_D2 <- function(o) {
  if (is.matrix(o$dose)) return(cbind(o$dose[, 1], o$dose[, 2]))
  if (!is.null(o$dose1)) return(cbind(o$dose1, o$dose2))
  cbind(o$dose, o$dose2)
}
lago_v2_obs_used <- function(obs) {
  if (is.null(obs) || !nrow(obs)) return(NULL)
  keep <- !is.na(obs$y)
  if (!is.null(obs$observed)) keep <- keep & as.logical(obs$observed)
  o <- obs[keep, , drop = FALSE]
  if (!nrow(o)) NULL else o
}
# Two-drug tune grid. Settings 1-13 are A_TUNE_GRID unchanged (same numbering). Settings
# 14-29 add spread1 = "corners": a forced stage-1 spread in which the stage-1 rule patients cycle over the start
# pair and the 4 corner pairs of the open grid (for each corner (min/max d1, min/max d2) of the open pairs, the
# nearest open pair), so the first fit sees variation in both components; crossed with spread {1, 0} for the later
# stages, n_stages {3, 2} and rec_conf {0.5, 0.7, 0.8, 0.9}. Without spread1 (or spread1 = "none") the rule is
# exactly the V2 rule (default behavior unchanged).
A2_TUNE_GRID <- c(A_TUNE_GRID,
  lago_v2_grid(expand.grid(rec_conf = c(0.5, 0.7, 0.8, 0.9), spread = c(1, 0), n_stages = c(3, 2),
                           use_placebo = TRUE, spread1 = "corners", stringsAsFactors = FALSE,
                           KEEP.OUT.ATTRS = FALSE)[, c("n_stages", "spread", "rec_conf", "use_placebo", "spread1")]))
make_rule_A2_stagewise_v2 <- function(defaults = A_TUNE_GRID[[1]]) {
  rule <- list(
    name = "stagewise2d", when = "stage", n_stages = defaults$n_stages, own_safety = FALSE,
    tune_grid = A2_TUNE_GRID, defaults = defaults,
    init = function(cfg) list(i = NA_integer_, k = 0),
    next_dose = function(obs, state, n_next, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      L <- as.matrix(cfg$levels2); L <- L[rowSums(L) > 0, , drop = FALSE]
      open <- cfg$open2 %||% rep(TRUE, nrow(L)); if (length(open) != nrow(L)) open <- rep(TRUE, nrow(L))
      ordc <- order(rowSums(L), -L[, 1])
      state$k <- state$k + 1
      if (is.na(state$i)) {
        s0 <- rep_len(cfg$start2 %||% cfg$start %||% c(0.5, 0.5), 2)
        dd <- abs(L[, 1] - s0[1]) + abs(L[, 2] - s0[2]); dd[!open] <- Inf
        state$i <- which.min(dd)
      } else {
        o <- lago_v2_obs_used(obs)
        D <- if (is.null(o)) NULL else lago_v2_D2(o)
        if (!is.null(o) && nrow(unique(D)) >= 3) {
          f <- lago_v2_fitA(cbind(1, D), o$y)
          io <- ordc[open[ordc]]
          j <- lago_v2_first_ok(f, L[io, , drop = FALSE], cfg$p_goal, 0.5)
          if (!is.na(j)) state$i <- io[j]
          else if (all(is.finite(f$b))) {
            xs <- lago_shrink(f$b[1], f$b[2:3], c(0, 0), c(1, 1), cfg$p_goal, L[state$i, ])
            dd <- abs(L[, 1] - xs[1]) + abs(L[, 2] - xs[2]); dd[!open] <- Inf; state$i <- which.min(dd)
          }
        }
      }
      x <- L[state$i, ]
      nb <- which(open & abs(L[, 1] - x[1]) + abs(L[, 2] - x[2]) > 0)
      nb <- nb[order(abs(L[nb, 1] - x[1]) + abs(L[nb, 2] - x[2]))][seq_len(min(2, length(nb)))]
      pool <- if (p$spread > 0) c(state$i, nb) else state$i
      if (state$k == 1 && identical(p$spread1, "corners") && any(open)) {   # V2.2 forced stage-1 spread
        io <- which(open); r1 <- range(L[io, 1]); r2 <- range(L[io, 2])
        cn <- vapply(list(c(r1[1], r2[1]), c(r1[1], r2[2]), c(r1[2], r2[1]), c(r1[2], r2[2])), function(cc)
          io[which.min(abs(L[io, 1] - cc[1]) + abs(L[io, 2] - cc[2]))], 1L)
        pool <- unique(c(state$i, cn))
      }
      idx <- pool[(seq_len(n_next) - 1) %% length(pool) + 1]
      list(dose = L[idx, , drop = FALSE], state = state)
    },
    recommend = function(obs, state, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      L <- as.matrix(cfg$levels2); L <- L[rowSums(L) > 0, , drop = FALSE]
      open <- cfg$open2 %||% rep(TRUE, nrow(L)); if (length(open) != nrow(L)) open <- rep(TRUE, nrow(L))
      # V2.3: only ELIGIBLE pairs (engine mask cfg$eligible2: >= 3 rule patients with an
      # observed outcome); the lowest-cost open eligible pair meeting the goal criterion. No mask = V2.2 rule.
      elig <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(L)); if (length(elig) != nrow(L)) elig <- rep(TRUE, nrow(L))
      o <- lago_v2_obs_used(obs)
      if (is.null(o)) return(list(dose = NA, state = state))
      D <- lago_v2_D2(o)
      if (nrow(unique(D)) < 3) return(list(dose = NA, state = state))
      f <- lago_v2_fitA(cbind(1, D), o$y)
      ordc <- order(rowSums(L), -L[, 1]); io <- ordc[open[ordc] & elig[ordc]]
      if (!length(io)) return(list(dose = NA, state = state))
      j <- lago_v2_first_ok(f, L[io, , drop = FALSE], cfg$p_goal, p$rec_conf)
      list(dose = if (is.na(j)) NA else L[io[j], ], state = state)
    })
  rule$make <- function(d) make_rule_A2_stagewise_v2(d)
  rule
}
rule_A2_stagewise <- make_rule_A2_stagewise_v2()

# ======================================================================= Set B
B_TUNE_GRID <- lago_v2_grid(expand.grid(rec_conf = c(0.5, 0.7, 0.8), period = c(FALSE, TRUE), n_stages = c(3, 2),
                                         KEEP.OUT.ATTRS = FALSE)[, c("n_stages", "period", "rec_conf")])
# V2.2: stricter recommendation constants rec_conf {0.85, 0.9, 0.95, 0.975, 0.99}, added to the
# tune grids of rule_B_lago (3 stages, no period), rule_B_lago2 (2 stages, no period) and rule_B_lago_t (3 stages,
# period) for each object's own (n_stages, period). Appended after the 12 V2 settings, so the V2 setting numbers and
# is unchanged.
B_REC_CONF_V22 <- c(0.85, 0.9, 0.95, 0.975, 0.99)
lago_v2_B_grid_v22 <- function(n_stages, period)
  c(B_TUNE_GRID, lago_v2_grid(data.frame(n_stages = n_stages, period = period, rec_conf = B_REC_CONF_V22)))
# V2.3: tune option vcov in {"model" (default; the information-matrix variance, as before),
# "robust"}. "robust" = center-level cluster-robust variance in the recommend criterion: CR2 (clubSandwich
# vcovCR, rows are centers) with a CR0 fallback if CR2 fails. next_packages uses point estimates only, so it is
# unchanged. The V2.3 calibration grid per object is rec_conf {0.8, 0.85, 0.9, 0.95, 0.975, 0.99} x vcov {model,
# robust} at the object's own (n_stages, period), 12 settings, appended to each object's tune_grid as settings
# 18-29 (settings 1-17 keep their numbers and meaning; the model-variance V2.3 settings of B3 / B3-2 repeat
# settings 3 and 13-17). For the period-term object (period = TRUE) the V2.3 settings carry ref1 = TRUE:
# recommend predicts at the stage-1 period effect (the calendar reference of the truth and of the scoring;
#  minor 3) instead of the latest stage's; next_packages keeps the latest stage's effect.
B_REC_CONF_V23 <- c(0.8, 0.85, 0.9, 0.95, 0.975, 0.99)
lago_v2_B_grid_v23 <- function(n_stages, period) {
  G <- expand.grid(rec_conf = B_REC_CONF_V23, vcov = c("model", "robust"), n_stages = n_stages, period = period,
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)[, c("n_stages", "period", "rec_conf", "vcov")]
  if (period) G$ref1 <- TRUE
  lago_v2_grid(G)
}
lago_v2_B_grid_all <- function(n_stages, period)
  c(lago_v2_B_grid_v22(n_stages, period), lago_v2_B_grid_v23(n_stages, period))
# robust variance of the Set B fit (CR2 by center; CR0 if CR2 fails); X, d as in lago_v2_B_fit
lago_v2_B_vcov_robust <- function(X, d, b, V) {
  g <- tryCatch(suppressWarnings(stats::glm(cbind(d$y, d$n - d$y) ~ X - 1, family = stats::binomial(),
                                            start = unname(b))), error = function(e) NULL)
  Vr <- if (!is.null(g) && requireNamespace("clubSandwich", quietly = TRUE))
    tryCatch(unname(as.matrix(clubSandwich::vcovCR(g, cluster = d$centre, type = "CR2"))), error = function(e) NULL)
  if (!is.null(Vr) && all(is.finite(Vr))) return(list(V = Vr, type = "CR2"))
  r <- d$y - d$n * stats::plogis(drop(X %*% b))
  list(V = V %*% crossprod(X * r) %*% V, type = "CR0")
}

lago_v2_B_data <- function(obs) {
  ctl <- obs$arm == "ctl"
  data.frame(centre = obs$centre, stage = obs$stage,
             x1 = ifelse(ctl, 0, obs$x1), x2 = ifelse(ctl, 0, obs$x2), n = obs$n, y = obs$y,
             z = if (is.null(obs$z)) 0 else obs$z, arm = obs$arm)
}
# pooled fit with optional stage factor; returns eta0 (at z_ref, latest stage), b, V (for eta at a package)
# V2.3: vcov = "robust" replaces V by lago_v2_B_vcov_robust (CR2 by centre, CR0 fallback); np = number of
# columns before the stage dummies (used by the B3t stage-1 reference in recommend).
lago_v2_B_fit <- function(d, period, z_ref, vcov = "model") {
  d <- d[d$n > 0, , drop = FALSE]
  use_z <- isTRUE(stats::sd(d$z) > 1e-10)
  per <- period && length(unique(d$stage)) > 1
  X <- cbind(1, d$x1, d$x2)
  zc <- NULL
  if (use_z) X <- cbind(X, d$z)
  if (per) {
    st <- sort(unique(d$stage)); last <- max(st)
    S <- sapply(st[st != min(st)], function(s) as.numeric(d$stage == s)); S <- matrix(S, nrow = nrow(d))
    X <- cbind(X, S)
  }
  f <- suppressWarnings(stats::glm.fit(X, cbind(d$y, d$n - d$y), family = stats::binomial()))
  b <- f$coefficients
  if (!all(is.finite(b))) return(list(ok = FALSE))
  mu <- f$fitted.values
  V <- tryCatch(solve(crossprod(X * sqrt(d$n * mu * (1 - mu)))), error = function(e) NULL)
  # reference row (intercept, x1 = 0, x2 = 0, z_ref, latest stage)
  r0 <- c(1, 0, 0, if (use_z) z_ref, if (per) as.numeric(st[st != min(st)] == last))
  vtype <- "model"
  if (identical(vcov, "robust") && !is.null(V)) { R <- lago_v2_B_vcov_robust(X, d, b, V); V <- R$V; vtype <- R$type }
  list(ok = !is.null(V), b = b, V = V, r0 = r0, eta0 = sum(r0 * b), bx = b[2:3], np = 3L + use_z, vtype = vtype)
}
lago_v2_B_crit <- function(fl, x, goal, conf) {
  r <- fl$r0; r[2:3] <- x
  eta <- sum(r * fl$b); se <- sqrt(max(0, drop(t(r) %*% fl$V %*% r)))
  eta - stats::qnorm(conf) * se >= stats::qlogis(goal) - 1e-9
}

make_rule_B_lago_v2 <- function(defaults = B_TUNE_GRID[[1]],
                                name = "lago", tune_grid = B_TUNE_GRID) {
  rule <- list(
    name = name, n_stages_needed = defaults$n_stages, n_stages = defaults$n_stages,
    tune_grid = tune_grid, defaults = defaults,
    init = function(cfg) list(x_prev = cfg$start, k = 0, log = list()),
    next_packages = function(obs, state, n_centres, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      state$k <- state$k + 1
      lo <- cfg$lower; up <- cfg$upper; cost <- cfg$cost
      x <- state$x_prev; how <- "start"; goal <- cfg$p_goal
      if (!is.null(obs) && nrow(obs) && any(obs$arm == "int")) {
        d <- lago_v2_B_data(obs)
        z_ref <- cfg$z_ref %||% cfg$z_bar %||% mean(d$z)
        fl <- lago_v2_B_fit(d, p$period, z_ref)
        how <- "keep"
        if (isTRUE(fl$ok)) {
          {
            g <- lago_greedy(fl$eta0, fl$bx, cost, lo, up, goal)
            if (g$reached) { x <- g$x; how <- "goal" }
            else { x <- lago_shrink(fl$eta0, fl$bx, lo, up, goal, state$x_prev); how <- "shrink" }
          }
        }
      }
      x <- pmin(up, pmax(lo, x))
      state$log[[state$k]] <- list(x = x, how = how, goal = goal)
      state$x_prev <- x
      list(x = matrix(rep(x, each = n_centres), nrow = n_centres, ncol = 2), state = state)
    },
    recommend = function(obs, state, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      d <- lago_v2_B_data(obs)
      z_ref <- cfg$z_ref %||% cfg$z_bar %||% mean(d$z)
      fl <- lago_v2_B_fit(d, p$period, z_ref, p$vcov %||% "model")
      if (!isTRUE(fl$ok)) return(list(x = NA, state = state))
      if (isTRUE(p$ref1) && length(fl$r0) > fl$np) { fl$r0[-seq_len(fl$np)] <- 0; fl$eta0 <- sum(fl$r0 * fl$b) }  # V2.3 B3t: stage-1 period reference
      g <- lago_greedy(fl$eta0, fl$bx, cfg$cost, cfg$lower, cfg$upper, cfg$p_goal)
      if (!g$reached) return(list(x = NA, state = state))
      x <- g$x
      if (p$rec_conf > 0.5) {
        # cheapest package meeting the confidence criterion: walk the greedy path in small cost steps
        if (!lago_v2_B_crit(fl, x, cfg$p_goal, p$rec_conf)) {
          found <- FALSE
          for (gg in seq(cfg$p_goal, 0.999, by = 0.0025)[-1]) {
            h <- lago_greedy(fl$eta0, fl$bx, cfg$cost, cfg$lower, cfg$upper, gg)
            if (!h$reached) break
            if (lago_v2_B_crit(fl, h$x, cfg$p_goal, p$rec_conf)) { x <- h$x; found <- TRUE; break }
          }
          if (!found) { xm <- ifelse(fl$bx > 0, cfg$upper, cfg$lower)
            if (lago_v2_B_crit(fl, xm, cfg$p_goal, p$rec_conf)) x <- xm else return(list(x = NA, state = state, info = fl$vtype)) }
        }
      }
      list(x = x, state = state, info = fl$vtype)
    })
  rule$make <- function(d) make_rule_B_lago_v2(d, name = name, tune_grid = tune_grid)
  rule
}
rule_B_lago <- make_rule_B_lago_v2(tune_grid = lago_v2_B_grid_all(3, FALSE))
rule_B_lago2 <- make_rule_B_lago_v2(list(n_stages = 2, period = FALSE, rec_conf = 0.5), name = "lago2",
                                    tune_grid = lago_v2_B_grid_all(2, FALSE))
rule_B_lago_t <- make_rule_B_lago_v2(list(n_stages = 3, period = TRUE, rec_conf = 0.5), name = "lago_t",
                                     tune_grid = lago_v2_B_grid_all(3, TRUE))
