# lago.R -- LAGO (Learn-As-you-GO) rules for the simulation study.
#
# Paper: [B] Nevo, Lok, Spiegelman (2021), "Analysis of 'Learn-As-You-Go' (LAGO) studies",
#        Annals of Statistics, doi 10.1214/20-aos1978. Shrinkage step: arXiv 2509.11479 and the R package LAGOtrials.
#
# Contents
#   lago_fit_bin logistic fit on center-level (or patient-level) binomial data.
#   lago_greedy linear-cost optimizer (hand coded; checked against lago_optimization
#                         in accept_lago.R, part 2).
#   lago_shrink shrinkage rule for an unreachable goal (hand coded, written to
#                         match LAGOtrials:::shrinking_method; checked in accept_lago.R).
# The rules built on these functions are in lago_v2.R (centers and first two-drug version), designs/v3/stagewise1d_v3.R (one drug)
# and designs/v6/stagewise_2d_v6.R (two drugs). The text below describes the steps that they share and the choices behind them.
#
# SET B RULE (B3, B3')
#   Stage 1: every intervention center gets cfg$start.
#   After each stage: refit logit p = b0 + b1 x1 + b2 x2 + bz z on ALL observed centers (stages pooled,
#   control centers at x = (0, 0)); solve min C(x) s.t. p_x(b; z_ref) >= p_goal on
#   [lower, upper]; if the goal is not reachable use the shrinkage rule towards the
#   previous stage's package. Every next-stage center gets the same package.
#   recommend: same fit on all data, optimiser without shrinkage; NA if the goal is not reached.
#   Optimizer: method = "hand" (DEFAULT in the simulation) uses lago_greedy/lago_shrink, about 1 ms
#   per decision; method = "package" calls LAGOtrials::lago_optimization (center-level data,
#   numerical optimizer, linear cost via cost_list_of_vectors = list(c(0, c1), c(0, c2)),
#   prev_recommended_interventions = previous package so the package applies the shrinkage itself),
#   60-200 ms per decision, too slow for the simulation, hence not the default.
#   accept_lago.R (parts 2 and 3) shows the two give identical packages (max |dx| = 0 in 40 random
#   fits and in every stage-2 centre of the Table 1 run).
#
# SET A RULE (A3, labelled "stage-wise re-optimization", not LAGO)
#   when = "stage". Stage 1 at cfg$start. At each stage boundary: refit logit p = b0 + b'd on all
#   observed patients; next stage gets the cheapest grid dose (cost = sum of doses, i.e. the dose
#   itself for one drug) whose predicted p >= p_goal; if unreachable, shrinkage towards
#   the previous stage's dose, then snapped to the nearest grid point.
#   recommend: cheapest grid dose with predicted p >= p_goal (only grid doses <= cfg$max_safe when
#   respect_safe = TRUE); NA if none.
#
# STATED CHANGES (and why)
#   A1. Set A: patients in a stage do not all get one dose. The stage dose is delivered with a fixed
#       offset pattern (-delta, 0, +delta) cycled over patients (two drugs: (-d,0), (0,+d), (+d,-d)),
#       delta = 0.10 (2 grid steps), clamped to [0, 1]. Reason: with one dose per stage the logistic
#       slope is not identified after stage 1 (one dose value). This plays the role of LAGO's
#       unplanned variation in the delivered package h_j(x). Option jitter.
#   A2. Set A: separation / non-convergence fallback: refit after adding 0.5 success and 0.5 failure
#       at every distinct dose (Haldane-type correction). If the slope is still not estimable the
#       previous dose is kept. Not in [B]; needed because small stages often give all-0/all-1 data.
#   A3. Set A: the rule targets the common goal (lowest dose with p >= p_goal), which IS LAGO's goal
#       with cost = dose, so no goal change is needed.
#   B1. Set B: a single package for the next stage, computed for a center with z = z_ref
#       (cfg$z_ref if given, else the mean z of observed centres). The paper also allows one package per
#       centre; accept_lago.R uses that option, but the Set B trial engine does not pass the next centres' z.
#   B2. Set B: the outcome model is LAGO's fixed-effect logistic model with no center random effect
#       even when the truth has an ICC. This is the method as published.
#
# TUNING CONSTANTS (source)
#   p_goal, costs and bounds from cfg. Shrinkage beta_min = beta_max / 2.


`%||%` <- function(a, b) if (is.null(a)) b else a
lago_logit <- function(p) log(p / (1 - p))

# ---------------------------------------------------------------- fitting
# d: data.frame with columns y (successes), n, the component columns, optionally z.
lago_fit_bin <- function(d, comps, use_z = TRUE, haldane = FALSE) {
  use_z <- use_z && ("z" %in% names(d)) && isTRUE(stats::sd(d$z) > 1e-10)
  rhs <- c(comps, if (use_z) "z")
  if (haldane) {
    key <- do.call(paste, c(d[comps], sep = "_"))
    extra <- d[!duplicated(key), , drop = FALSE]
    extra$y <- 0.5; extra$n <- 1
    d <- rbind(d[, c("y", "n", rhs)], extra[, c("y", "n", rhs)])
  }
  f <- stats::as.formula(paste("cbind(y, n - y) ~", paste(rhs, collapse = " + ")))
  fit <- suppressWarnings(stats::glm(f, family = stats::binomial(), data = d))
  b <- stats::coef(fit)
  ok <- fit$converged && all(is.finite(b)) && max(abs(stats::predict(fit))) < 15
  list(fit = fit, b0 = unname(b[1]), b = unname(b[comps]),
       bz = if (use_z) unname(b["z"]) else 0, ok = ok, use_z = use_z)
}

# --------------------------------------------------------- optimizer
# Linear cost sum(cost * x) on the box [lo, up]; constraint eta0 + sum(b x) >= logit(goal).
# Returns list(x, reached). eta0 = b0 + bz * z_ref.
lago_greedy <- function(eta0, b, cost, lo, up, goal) {
  x <- lo
  target <- lago_logit(goal)
  eta <- eta0 + sum(b * x)
  ord <- order(-(b / cost))
  for (r in ord) {
    if (eta >= target) break
    if (b[r] <= 0) next
    x[r] <- min(up[r], lo[r] + (target - eta) / b[r])
    eta <- eta0 + sum(b * x)
  }
  list(x = x, reached = eta >= target - 1e-9)
}

lago_pmax <- function(eta0, b, lo, up) stats::plogis(eta0 + sum(ifelse(b > 0, b * up, b * lo)))

# ------------------------------------------------------- shrinkage
lago_shrink <- function(eta0, b, lo, up, goal, x_prev) {
  gain <- b * ifelse(b < 0, lo, up)                    # largest contribution of each component
  need <- vapply(seq_along(b), function(p) (lago_logit(goal) - eta0 - sum(gain[-p])) / up[p], 0)
  half <- need / 2                                     # need: coefficient that would just reach the goal, half: no change
  x <- x_prev + (up - x_prev) * (b - half) / (need - half)
  x <- ifelse(b >= need, up, x)
  unname(ifelse(need <= half | b <= half, x_prev, x))
}
