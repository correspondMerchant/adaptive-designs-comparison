## Origin: follows the published method of Tian F, Lin R, Wang L, Yuan Y (2024), Stat Methods Med Res, doi 10.1177/09622802241239268,
## and the authors' code at https://github.com/FTBIOS666/Bayesian-quasi-likelihood-dose-ranging-design (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
# bqd.R -- Bayesian quasi-likelihood dose-ranging design (BQD), binary efficacy, Set A rule
#
# Paper: Tian F, Lin R, Wang L, Yuan Y. "A Bayesian quasi-likelihood design for identifying the minimum
#   effective dose and maximum utility dose in dose-ranging studies." Stat Methods Med Res 2024,
#   DOI 10.1177/09622802241239268. Record R0375.
# Notes followed: the paper sections 2, 3 (steps 0-6 and final analysis), 6, 7, 11.
# Reference implementation (decides every point the saved text leaves open):
#   the authors' repository Bayesian-quasi-likelihood-dose-ranging-design-main/Binary_simulation/
#   Functions_for_sim.R (FS), QB_func_new.R (QF), QB_sim_new.R (QS). Line numbers below refer to these files.
#
# What is implemented (all from the authors' code):
#   - toxicity: pi_j ~ Beta(1 + m_j, 1 + n_j - m_j) [FS L38-L40]; T posterior draws, each draw made
#     monotone in dose by weighted PAVA with weights 1/Var(pi_j | data) [FS L43-L49];
#   - efficacy: quasi-Bernoulli theta_jk ~ Beta(1 + s_jk, 1 + n_jk - s_jk) given toxicity k = 0, 1 [FS L127-L134];
#     binary y is already on [0, 1] (scaling bounds 0 and 1, FS L114-L123);
#     mu_j = pi_j theta_j1 + (1 - pi_j) theta_j0 per draw, using the PAVA'd pi draws, then PAVA on mu with
#     weights 1 / (pi^2 Var(theta_j1) + (1 - pi)^2 Var(theta_j0)) per draw [FS L149-L158];
#   - safety monitoring: dose j dropped if Pr(pi_j - pi_1 > pi_up) > Cf_tox [FS L54-L60];
#     futility monitoring: dose j dropped if Pr(mu_j <= mu_1) > Cf_fu [FS L162-L168]; placebo always kept;
#     the admissible set is recomputed from all data at every interim, so a dropped dose can come back [QF L191];
#   - early stop when no active dose is admissible [QF L193-L195];
#   - allocation [FS L185-L239]: per-draw utility U = mu - w' pi with w' = w (1 + add_w) if pi_j > pi_1 + tox_cut;
#     p2j = Pr(j has max U), p1j = Pr(j is closest to the MED target), both over ALL arms incl. placebo;
#     with tau = 0.5 the arms that maximize p1 and p2 (active arms) are both raised to P_max in both vectors;
#     P = tau p1 + (1 - tau) p2, zero outside the admissible set; if all active P are 0, equal allocation over
#     all arms; control gets max active P; normalize; control capped at prob_cap, after which rmultinom
#     renormalises (so the cap is applied before the last renormalisation, exactly as in the code);
#   - stage 1: equal allocation (blocks if divisible, otherwise floor plus a multinomial remainder) [QF L123-L132];
#   - final analysis: PoC if Pr(mu_j > mu_1) > Cf_dr for some active j [QF L262-L268]; doses kept = admissible
#     set at the final analysis [QF L299]; closed-form posterior means, PAVA'd [FS L245-L282]; MED = kept active
#     dose closest to mu_1 + Delta [FS L284, L296]; MUD = kept active dose with max utility [FS L290-L297].
#
# Tuning constants (authors' binary run, QS L17-L24; the paper text gives C_E = 0.7 and w = 2 [paper L61],
#   but the code that produced the binary results uses the values below, so the code is followed):
#   n_post = 1000, cf_tox = 0.9, cf_fu = 0.9, cf_dr = 0.991, pi_up = 0.3, tox_cut = 0.25, add_w = 0, w = 1,
#   tau = 0.5, prob_cap = 0.25, delta (mu_low) = 0.2; Beta(1, 1) priors [FS L38-L39, L127-L130].
#
# STATED CHANGES for Set A:
#   C1. Recommendation (common goal): the lowest active dose among the doses kept at the final analysis whose
#       PAVA'd posterior mean response is >= cfg$p_goal; NA if none. The paper instead selects the MED (closest
#       to placebo + Delta) after PoC. Option bqd$rec = "med" gives the paper's MED.
#       PoC gating is off by default (the trial engine owns the end-of-trial test; Cf_dr = 0.991 was calibrated for
#       N = 160, J = 5); option bqd$poc_gate = TRUE applies it.
#   C2. Allocation target: p1j uses the per-draw dose closest to p_goal (|mu_j - p_goal|) instead of the dose
#       closest to mu_1 + Delta, so the MED half of the allocation aims at the common goal.
#       Option bqd$alloc_target = "delta" gives the authors' rule.
#   C3. Arms: placebo (dose cfg$bqd$control_dose = 0) plus 5 doses, default 0.1, 0.3, 0.5, 0.7, 0.9 (the A2 spread).
#       Arms above cfg$max_safe (shared safety rule) get allocation 0 and cannot be recommended; observed doses
#       (possibly clamped by the trial engine) are mapped to the nearest arm.
#   C4. Stage sizes and number of interims are the trial engine's (cfg$n_stages, n_next); the paper uses 80 + 4 x 20.
#   C5. The authors discard a simulated trial when some arm has all-equal outcomes in stage 1 [QF L141-L151]
#       (their scaling uses the observed range). For a binary outcome the bounds 0 and 1 are known, so the
#       known bounds are used and no trial is discarded. accept_bqd.R mimics the discard rule in paper mode.
#   C6. Early stop (no admissible active dose): the remaining patients are given placebo and state$stopped is
#       set, since the Set A trial engine has no stop signal.
#
# Approximation: none of substance. The paper's posterior is closed form plus PAVA on T = 1000 draws, as here.
#   PAVA is computed for all draws at once by the max-min formula of isotonic regression,
#   f_j = max_{i <= j} min_{k >= j} (weighted mean of y_i..y_k), which equals Iso::pava exactly
#   (checked in accept_bqd.R).

# Weighted non-decreasing isotonic regression of every row of Y (T x J), weights W (T x J or length-J vector).
bqd_pava_rows <- function(Y, W) {
  Y <- as.matrix(Y); T <- nrow(Y); J <- ncol(Y)
  if (is.null(dim(W))) W <- matrix(W, T, J, byrow = TRUE)
  if (J == 1) return(Y)
  YW <- Y * W; CY <- CW <- matrix(0, T, J + 1)
  for (j in seq_len(J)) { CY[, j + 1] <- CY[, j] + YW[, j]; CW[, j + 1] <- CW[, j] + W[, j] }
  av <- function(i, k) (CY[, k + 1] - CY[, i]) / (CW[, k + 1] - CW[, i])
  out <- matrix(NA_real_, T, J)
  for (j in seq_len(J)) {
    best <- rep(-Inf, T)
    for (i in seq_len(j)) {
      m <- rep(Inf, T)
      for (k in j:J) m <- pmin(m, av(i, k))
      best <- pmax(best, m)
    }
    out[, j] <- best
  }
  out
}

# Sufficient statistics per arm: n, m (tox), n0/s0 (no tox: patients, responders), n1/s1 (tox).
bqd_counts <- function(arm, y, tox, J) {
  f <- function(v) as.numeric(tabulate(arm[v], J))
  list(n = f(rep(TRUE, length(arm))), m = f(tox == 1),
       n0 = f(tox == 0), s0 = f(tox == 0 & y == 1), n1 = f(tox == 1), s1 = f(tox == 1 & y == 1))
}

# Posterior draws and monitoring (FS Tox_monitor + Eff_monitor).
bqd_analyse <- function(cn, n_post = 1000, pi_up = 0.3, cf_tox = 0.9, cf_fu = 0.9) {
  J <- length(cn$n)
  aT <- 1 + cn$m; bT <- 1 + cn$n - cn$m
  P0 <- matrix(NA_real_, n_post, J)
  for (j in seq_len(J)) P0[, j] <- rbeta(n_post, aT[j], bT[j])   # same order as FS L40
  var_pi <- aT * bT / ((aT + bT)^2 * (aT + bT + 1))
  PI <- bqd_pava_rows(P0, 1 / var_pi)
  aE0 <- 1 + cn$s0; bE0 <- 1 + cn$n0 - cn$s0; aE1 <- 1 + cn$s1; bE1 <- 1 + cn$n1 - cn$s1
  M0 <- M1 <- matrix(NA_real_, n_post, J)
  for (j in seq_len(J)) {                       # same random-number order as FS L133-L134
    M0[, j] <- rbeta(n_post, aE0[j], bE0[j]); M1[, j] <- rbeta(n_post, aE1[j], bE1[j])
  }
  v0 <- aE0 * bE0 / ((aE0 + bE0)^2 * (aE0 + bE0 + 1)); v1 <- aE1 * bE1 / ((aE1 + bE1)^2 * (aE1 + bE1 + 1))
  MU0 <- PI * M1 + (1 - PI) * M0
  Wm <- 1 / (PI^2 * matrix(v1, n_post, J, byrow = TRUE) + (1 - PI)^2 * matrix(v0, n_post, J, byrow = TRUE))
  MU <- bqd_pava_rows(MU0, Wm)
  keep_tox <- as.numeric(colMeans((PI - PI[, 1]) > pi_up) <= cf_tox); keep_tox[1] <- 1
  keep_eff <- as.numeric(!(colMeans(MU <= MU[, 1]) > cf_fu)); keep_eff[1] <- 1
  list(PI = PI, MU = MU, keep_tox = keep_tox, keep_eff = keep_eff,
       aT = aT, bT = bT, aE0 = aE0, bE0 = bE0, aE1 = aE1, bE1 = bE1)
}

# Allocation probabilities (FS adap_allo), returned normalized (rmultinom normalizes in the authors' code).
# target: per-draw value the MED arm should be closest to; "delta" -> mu_1 + delta, numeric -> that value.
bqd_alloc <- function(adm, PI, MU, tox_cut = 0.25, add_w = 0, w = 1, tau = 0.5, prob_cap = 0.25,
                      target = "delta", delta = 0.2) {
  draws <- nrow(PI); J <- ncol(PI); active <- 2:J
  goal <- if (identical(target, "delta")) MU[, 1] + delta else target
  penalty <- w + add_w * w * (PI > PI[, 1] + tox_cut)
  share <- function(score) tabulate(max.col(score, ties.method = "first"), J) / draws   # P(arm is best) over the draws
  best <- cbind(near = share(-abs(MU - goal)), useful = share(MU - penalty * PI))
  if (tau == 0.5) {                               # the leading active arm of each criterion gets the largest share in both
    lead <- active[apply(best[active, , drop = FALSE], 2, which.max)]
    best[lead, ] <- max(best[active, ])
  } else if (tau %in% c(0, 1)) {                  # one criterion only: placebo gets the largest active share
    k <- if (tau == 1) "near" else "useful"
    best[1, k] <- max(best[active, k])
  }
  prob <- unname(tau * best[, "near"] + (1 - tau) * best[, "useful"])
  prob[adm == 0] <- 0
  if (all(prob[active] == 0)) prob <- rep(1 / J, J)
  top <- max(prob[active]); total <- sum(prob) - prob[1] + top
  prob <- replace(prob, 1, top) / total
  prob[1] <- min(prob[1], prob_cap)
  prob / sum(prob)
}

# Final selection with closed-form posterior means (FS dose_sel), binary: scale bounds 0 and 1.
bqd_select <- function(an, adm, delta = 0.2, tox_cut = 0.25, add_w = 0, w = 1) {
  moments <- function(a, b) list(mean = a / (a + b), var = a * b / ((a + b)^2 * (a + b + 1)))
  smooth <- function(m, v) bqd_pava_rows(matrix(m, 1), 1 / v)[1, ]
  tox <- moments(an$aT, an$bT); e0 <- moments(an$aE0, an$bE0); e1 <- moments(an$aE1, an$bE1)
  pi <- smooth(tox$mean, tox$var)
  mu <- smooth(e0$mean * (1 - pi) + e1$mean * pi, pi^2 * e1$var + (1 - pi)^2 * e0$var)
  cand <- setdiff(which(adm == 1), 1L)
  if (!length(cand)) return(list(med = NA_integer_, mud = NA_integer_, mu = mu, pi = pi))
  gap <- abs(mu - mu[1] - delta)
  utility <- mu - (w + add_w * w * (pi > pi[1] + tox_cut)) * pi
  ## the first active arm, admissible or not, that has the best value among the admissible ones (as in the authors' code)
  list(med = 1 + match(min(gap[cand]), gap[-1]), mud = 1 + match(max(utility[cand]), utility[-1]), mu = mu, pi = pi)
}

bqd_poc <- function(an, cf_dr = 0.991) {
  J <- ncol(an$MU)
  any(colMeans(an$MU[, -1, drop = FALSE] > an$MU[, 1]) > cf_dr)
}

# Equal stage-1 allocation (QF L123-L132) over the arms in `avail`.
bqd_equal_counts <- function(n, avail) {
  k <- sum(avail); counts <- as.numeric(avail) * (n %/% k)
  left <- n - sum(counts)
  if (left > 0) counts[avail] <- counts[avail] + drop(rmultinom(1, left, rep(1 / k, k)))
  counts
}
