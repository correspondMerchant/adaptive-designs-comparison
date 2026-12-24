# rules_fixed_v2.R -- Set B V2 fixed comparator rules.
# All three use the trial engine's concurrent control centers (allocated by the engine, 1 in 4 per stage).
# Shared tuning constant (tune_grid, cfg$tune$margin): a package is recommended only if its FITTED p at z_bar is
#   >= p_goal + margin, margin in {0 (default), 0.025, 0.05, 0.075, 0.10}. The fitted model is the package model
#   y ~ x1 + x2 + z (+ factor(stage) when more than one stage is in the data), delivered levels, controls at 0.
# B1 rule_B_fixed: every intervention center in every stage gets cfg$start (the planned package, (3, 5)). At the end
#    the fitted p at cfg$start is from y ~ int + z + factor(stage) (the package model is not identified with one
#    package); recommend cfg$start if fitted p >= p_goal + margin, else NA.
# B2 rule_B_factorial: 3x3 factorial spread, launch days {1, 3, 5} x visits {1, 20.5, 40}, random-order blocks of
#    9 continuing over stages (a fixed design). End: cheapest package on the 0.1-day x 1-visit grid with fitted
#    p >= p_goal + margin (NA if none).
# B2m rule_B_most: MOST-like. Stage 1: 2x2 factorial at the corner packages (1, 1), (5, 1), (1, 40), (5, 40)
#    (low/high of each component), centers in random-order blocks of 4. After stage 1: fit y ~ x1 + x2 + z on the
#    stage-1 intervention and control centers and choose the cheapest package with fitted p >= p_goal + margin;
#    if none, the high-high corner (5, 40). All intervention centers of stages 2..K get the chosen package. End:
#    final pooled fit over all stages (package model with stage factor) and the cheapest package with fitted p >=
#    p_goal + margin (NA if none).
if (!exists("fit_pkg_v2")) source("engine/centers/engine_v2.R")

FIXED_TUNE_GRID <- lapply(c(0, 0.025, 0.05, 0.075, 0.10), function(m) list(margin = m))
tune_margin <- function(cfg) if (!is.null(cfg$tune$margin)) cfg$tune$margin else 0
B2_GRID_V2 <- as.matrix(expand.grid(x1 = c(1, 3, 5), x2 = c(1, 20.5, 40)))
B2M_CORNERS <- as.matrix(expand.grid(x1 = c(1, 5), x2 = c(1, 40)))

rec_cheapest <- function(obs, cfg, period = TRUE) {
  f <- fit_pkg_v2(obs, period = period)
  cfg2 <- cfg; cfg2$p_goal <- min(0.999, cfg$p_goal + tune_margin(cfg))
  r <- cheapest_fit_v2(f, cfg2)
  if (any(is.na(r))) NA else as.numeric(r)
}

rule_B_fixed <- list(
  name = "B1_fixed", n_stages_needed = 1L, tune_grid = FIXED_TUNE_GRID,
  init = function(cfg) list(),
  next_packages = function(obs, state, n_centres, cfg)
    list(x = matrix(rep(cfg$start, each = n_centres), n_centres, 2), state = state),
  recommend = function(obs, state, cfg) {
    d <- obs; d$int <- as.numeric(d$arm == "int"); d$stage_f <- factor(d$stage)
    fo <- if (nlevels(d$stage_f) > 1) cbind(y, n - y) ~ int + z + stage_f else cbind(y, n - y) ~ int + z
    f <- suppressWarnings(glm(fo, family = binomial, data = d))
    b <- coef(f)
    if (!f$converged || any(!is.finite(b[c("(Intercept)", "int", "z")]))) return(list(x = NA, state = state))
    ph <- plogis(b[["(Intercept)"]] + b[["int"]] + b[["z"]] * cfg$z_bar)
    list(x = if (ph >= cfg$p_goal + tune_margin(cfg)) cfg$start else NA, state = state)
  }
)

rule_B_factorial <- list(
  name = "B2_factorial", n_stages_needed = 1L, tune_grid = FIXED_TUNE_GRID,
  init = function(cfg) list(order = as.vector(replicate(ceiling(cfg$n_int / 9) + 2, sample(9))), used = 0),
  next_packages = function(obs, state, n_centres, cfg) {
    id <- state$order[state$used + seq_len(n_centres)]
    state$used <- state$used + n_centres
    list(x = B2_GRID_V2[id, , drop = FALSE], state = state)
  },
  recommend = function(obs, state, cfg) list(x = rec_cheapest(obs, cfg), state = state)
)

rule_B_most <- list(
  name = "B2m_most", n_stages_needed = 2L, tune_grid = FIXED_TUNE_GRID,
  init = function(cfg) list(chosen = NULL),
  next_packages = function(obs, state, n_centres, cfg) {
    if (cfg$stage_now == 1) {
      id <- as.vector(replicate(ceiling(n_centres / 4), sample(4)))[seq_len(n_centres)]
      return(list(x = B2M_CORNERS[id, , drop = FALSE], state = state))
    }
    if (is.null(state$chosen)) {
      # V2.3: same choice as before (rec_cheapest on stage 1, no period term), but the
      # two reasons for the (5, 40) fallback are told apart and returned as rule_info at the end of the trial.
      f1 <- fit_pkg_v2(obs[obs$stage == 1, , drop = FALSE], period = FALSE)
      cfg2 <- cfg; cfg2$p_goal <- min(0.999, cfg$p_goal + tune_margin(cfg))
      r <- cheapest_fit_v2(f1, cfg2)
      state$s1 <- if (!isTRUE(f1$fit_ok)) "s1_fit_failed" else if (any(is.na(r))) "s1_none_cleared" else "s1_chosen"
      state$chosen <- if (any(is.na(r))) cfg$upper else as.numeric(r)
    }
    list(x = matrix(rep(state$chosen, each = n_centres), n_centres, 2), state = state)
  },
  recommend = function(obs, state, cfg) list(x = rec_cheapest(obs, cfg), state = state, info = state$s1)
)

RULES_B_V2 <- list(B1 = rule_B_fixed, B2 = rule_B_factorial, B2m = rule_B_most)
