## Origin: ported from https://github.com/ISIDLSHTM/CoBeDOA (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:1838. The full notice is in THIRD_PARTY_NOTICES.md.
# cobe.R -- rule_A_cobe: Correlated Beta dose optimization (CoBe), Set A (one drug).
#
# Paper: Benest J, Rhodes S, Evans TG, White RG. The Correlated Beta Dose Optimization Approach:
#   Optimal Vaccine Dosing Using Mathematical Modelling and Adaptive Trial Design. Vaccines 2022;
#   10:1838. doi:10.3390/vaccines10111838. Record R0509.
# Follows the paper, sections 3 (design steps), 6 (tuning
#   constants), 7 (authors' simulation), 11 (implementability). Where the text of the paper leaves out
#   a missing equation, the authors' Python code (the authors' repository CoBeDOA-main) was used instead:
#   * kernel K(d, d') = exp(-(d - d')^2 / l^2)   [functions_for_modelling/kernels.py L28-L32]
#     (NOT exp(-(d-d')^2/(2 l^2)) as guessed in the paper; the code has no factor 2)
#   * l = 0.2 for one administration             [Running/Objective_1/simulate.py L48; paper L68]
#   * prior Beta(1, 1) at every grid dose         [useful_functions.create_flat_prior L20-L29]
#   * update alpha_j += K(d_t, d_j) y_t, beta_j += K(d_t, d_j)(1 - y_t)
#                                                 [models.py CoBe_Model.update_likelihood_efficient
#                                                  L163-L177, update_posterior L205-L213]
#   * Thompson sampling: for EACH patient slot of the cohort, one fresh Beta draw at every grid dose
#     from the same pre-cohort posterior, dose = argmax of the utility, ties at random
#                                                 [selection_methods.py L10-L25; randargmax
#                                                  useful_functions L50-L56]
#   * final pick: argmax of the utility at the Beta MEDIANS, ties at random
#                                                 [final_selection_methods.py L6-L30]
#   * utilities: maximise_efficacy U = p_eff; utility_contour U = 1 - [((1-p_eff)/(1-pi1))^r +
#     (p_tox/pi2)^r]^(1/r), pi1 = 0.4, pi2 = 0.7, r = 2.07 [utility_functions.py L1-L36]
#   * paper setting: grid 0, 0.01..., 1 (101 doses), cohorts of 6, 50 cohorts, toxicity not
#     modelled in objective 1 (Null_Model)       [Running/Objective_1/simulate.py L22-L23, L48-L52]
#   No MCMC is involved: the posterior is closed form (kernel-weighted pseudo counts), so the rule
#   recomputes it from obs at every call (stateless, identical to the authors' incremental update).
#   No approximation is used.
#
# STATED CHANGES for the common Set A goal (lowest dose with P(response) >= p_goal):
#   C1 (utility, default cfg$cobe_utility = "goal"): U(p, d) = min(p, p_goal) - lambda * d,
#      lambda = cfg$cobe_lambda (default 0.05, chosen here, not from the paper). It rewards a
#      response probability up to p_goal and charges dose, so among doses whose (drawn or median)
#      probability reaches p_goal the lowest is preferred; if none reaches it, the dose with the
#      largest p - lambda d is explored. The paper's own utilities stay available as
#      cfg$cobe_utility = "max_eff" (objective 1) and "contour" (objective 3, uses tox).
#   C2 (recommendation under "goal"): the lowest grid dose whose Beta median is >= p_goal, i.e.
#      P(p_d >= p_goal | data) >= 0.5; NA if no admissible dose has median >= p_goal. This is the
#      argmax of C1 at the medians except that lambda cannot trade a dose that reaches the goal for a
#      cheaper one that does not.
#   C3 (safety): argmax is taken only over grid doses <= cfg$max_safe (the paper has no safety rule,
#      the paper); the trial engine clamps anyway, this avoids piling clamped patients on max_safe.
#   C4 (grid and cohort): Set A grid cfg$grid (0.05 steps, 21 doses) and cfg$cohort = 3 instead of
#      the paper's 101-dose grid and cohort of 6; cfg$cobe_grid overrides the grid. l stays 0.2.
#   C5 (start): the paper starts Thompson sampling at patient 1 (no start dose). Kept; with
#      cfg$cobe_use_start = TRUE the first cohort gets cfg$start instead.
# Tuning constants: l = 0.2 (code simulate.py L48 / paper L68); prior a = b = 1 (code L20-L29 /
#   paper L57); pi1 = 0.4, pi2 = 0.7, r = 2.07 (utility_functions.py L15); lambda = 0.05 (this file).

cobe_kernel <- function(grid, d, l) exp(-outer(grid, d, "-")^2 / l^2)

cobe_post <- function(grid, d, y, l, a0 = 1, b0 = 1) {
  if (length(d) == 0) return(list(a = rep(a0, length(grid)), b = rep(b0, length(grid))))
  # kernel-weighted pseudo counts; rowSums instead of %*% so no multithreaded BLAS is triggered
  K <- cobe_kernel(grid, d, l)
  w1 <- rep(y, each = length(grid))
  list(a = a0 + .rowSums(K * w1, length(grid), length(d)),
       b = b0 + .rowSums(K * (1 - w1), length(grid), length(d)))
}

cobe_randargmax <- function(v) {
  w <- which(v == max(v))
  if (length(w) == 1) w else w[sample.int(length(w), 1)]
}

cobe_utility <- function(pe, pt, d, cfg) {
  type <- if (is.null(cfg$cobe_utility)) "goal" else cfg$cobe_utility
  switch(type,
    goal    = pmin(pe, cfg$p_goal) - (if (is.null(cfg$cobe_lambda)) 0.05 else cfg$cobe_lambda) * d,
    max_eff = pe,
    contour = {
      pi1 <- 0.4; pi2 <- 0.7; r <- 2.07
      1 - (((1 - pe) / (1 - pi1))^r + (pt / pi2)^r)^(1 / r)
    },
    stop("unknown cobe_utility"))
}

cobe_grid <- function(cfg) if (!is.null(cfg$cobe_grid)) cfg$cobe_grid else cfg$grid
cobe_l    <- function(cfg) if (!is.null(cfg$cobe_l)) cfg$cobe_l else 0.2
cobe_adm  <- function(grid, cfg) {
  ms <- if (is.null(cfg$max_safe)) Inf else cfg$max_safe
  ok <- grid <= ms + 1e-9
  if (!any(ok)) ok[1] <- TRUE
  ok
}

rule_A_cobe <- list(
  name = "cobe",
  when = "cohort",
  init = function(cfg) list(n_calls = 0),
  next_dose = function(obs, state, n_next, cfg) {
    grid <- cobe_grid(cfg); l <- cobe_l(cfg)
    state$n_calls <- state$n_calls + 1
    if (isTRUE(cfg$cobe_use_start) && nrow(obs) == 0 && state$n_calls == 1)
      return(list(dose = rep(cfg$start, n_next), dose2 = NA, state = state))
    pe <- cobe_post(grid, obs$dose, obs$y, l)
    use_tox <- identical(cfg$cobe_utility, "contour")
    if (use_tox) pt <- cobe_post(grid, obs$dose, obs$tox, l)
    ok <- which(cobe_adm(grid, cfg)); m <- length(grid)
    dose <- numeric(n_next)
    for (i in seq_len(n_next)) {
      de <- rbeta(m, pe$a, pe$b)
      dt <- if (use_tox) rbeta(m, pt$a, pt$b) else rep(0, m)
      u <- cobe_utility(de, dt, grid, cfg)
      dose[i] <- grid[ok[cobe_randargmax(u[ok])]]
    }
    list(dose = dose, dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) {
    grid <- cobe_grid(cfg); l <- cobe_l(cfg)
    pe <- cobe_post(grid, obs$dose, obs$y, l)
    me <- qbeta(0.5, pe$a, pe$b)
    ok <- which(cobe_adm(grid, cfg))
    type <- if (is.null(cfg$cobe_utility)) "goal" else cfg$cobe_utility
    if (type == "goal") {
      hit <- ok[me[ok] >= cfg$p_goal]
      d <- if (length(hit)) grid[min(hit)] else NA_real_
    } else {
      pt <- if (type == "contour") { q <- cobe_post(grid, obs$dose, obs$tox, l); qbeta(0.5, q$a, q$b) } else rep(0, length(grid))
      u <- cobe_utility(me, pt, grid, cfg)
      d <- grid[ok[cobe_randargmax(u[ok])]]
    }
    list(dose = d, dose2 = NA, state = state, median = me)
  }
)
