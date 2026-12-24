# bsa.R -- Bayesian stochastic approximation (BSA) dose-finding rule, Set A, cohort rule.
#
# Paper: Xu J, Zhang D, Mu R (2022). A dose-finding design for phase I clinical trials based on Bayesian
#   stochastic approximation. BMC Med Res Methodol 22:258, doi 10.1186/s12874-022-01741-3
#   Posterior form from the method paper
#   Xu J, Xiong C, Mu R, A Bayesian stochastic approximation method (arXiv 1705.02069; J Stat Plan Inference 2020),
#   eq. (6)-(16) and Sec 2 ("we will restrict the calculation of the posterior distribution of theta in the
#   domain (0,1) by truncation").
# Follows the paper, sections 3 (all steps), 6 (constants), 11 (ambiguities).
#
# Algorithm, applied after every cohort to the outcomes observed so far:
#   P1 candidate doses C = d_1 < ... < d_K in (0,1]; P2 fixed partition of (0,1] into s parts.
#   2a no event seen in the trial so far -> next cohort at d_{k+1} (stay at d_K).
#   2b m_k >= m0 = 12 patients at the current dose: p_hat_k (isotonic by PAVA over tried doses, weighted by n)
#      against the Wald interval (expit(c1), expit(c2)), c_{1,2} = logit(a) -/+ z_xi {m_k a(1-a)}^(-1/2), xi = 0.05;
#      below -> up one level, above -> down one level; above at d_1 -> stop for toxicity (own goal only).
#   2c local model on (v0, v1] containing the current dose: F(x) = a + beta (x - theta), prior uniform on
#      0 < rho0 < rho1 < 1 with rho_j = F(v_j); only patients at doses in (v0, v1];
#      E(theta | D) with theta truncated to (0, 1) (Xu et al. 2020 Sec 2); next dose = the one of
#      {d_{k-1}, d_k, d_{k+1}} closest to E(theta | D) (eq. 1).
#   Final recommendation = the dose the rule would give the next cohort.
#
# APPROXIMATION (speed rule): E(theta | D) is computed by midpoint quadrature over the triangle
#   0 < rho0 < rho1 < 1 (n_grid = 300 per axis, 44,850 points) instead of the closed-form recursion of
#   Xu et al. (2020) eq. (16)-(18). The two agree to 3 decimals on the worked example (accept_bsa.R checks
#   against an exact one-dimensional integration of eq. (16)).
#
# STATED CHANGES for the common goal of (option goal = "common", the default):
#   C1 outcome: the response y (not the safety event) drives the rule; target a = cfg$p_goal (0.6), so the rule
#      seeks the dose whose response probability is closest to p_goal on a rising curve.
#   C2 candidate doses: cfg$grid (21 points incl. 0); dose 0 is put in the first subinterval. s = 3 if K <= 6,
#      s = 5 if K >= 7 (the paper's own recommendation, L62).
#   C3 start at cfg$start (the guess dose snapped to the grid) instead of d_1 (L27); the trial engine owns the start.
#   C4 the "stop for toxicity at d_1" branch is dropped: a lowest dose that clearly reaches p_goal is a
#      success, so the rule stays there. Instead, if the TOP dose has m_K >= m0 and p_hat_K is below the
#      Wald lower limit, recommend NA ("no dose reaches the goal"); this mirrors the paper's stop branch at
#      the other end and is our addition.
#   C5 the final recommendation is the BSA next dose moved up to the next grid dose when E(theta|D) lies
#      above it (option recommend_up = TRUE), because the common goal is the LOWEST dose with p >= p_goal,
#      not the closest dose. With recommend_up = FALSE it is the paper's rule (closest dose).
#   C6 current dose = the last assigned dose clamped to cfg$max_safe (the trial engine clamps doses).
#   Own-goal version (acceptance test): goal = "own", outcome = tox, a = cfg$alpha, doses cfg$levels, start d_1,
#   toxicity stop on, recommend_up = FALSE.
#
# Tuning constants and sources: s = 3 for K <= 6; m0 = 12; xi = 0.05 (z = 1.645);
#   prior bounds rho_L = 0, rho_U = 1; theta truncated to (0,1) [Xu et al. 2020 Sec 2]; one-level moves
#   cohort 3.
# Not implemented: hBSA (historical pseudo-data, L41); not needed for the comparison.

.bsa_grid <- local({
  n <- 300L
  g <- (seq_len(n) - 0.5) / n
  r0 <- rep(g, times = n); r1 <- rep(g, each = n)
  k <- r0 < r1
  list(r0 = r0[k], r1 = r1[k])
})

# posterior mean of theta on (v0, v1] from dose-level counts (x, m patients, e events), target a
bsa_post_mean <- function(x, m, e, a, v0, v1, lo = 0, hi = 1) {
  R0 <- .bsa_grid$r0; R1 <- .bsa_grid$r1; w <- v1 - v0
  th <- v0 + w * (a - R0) / (R1 - R0)
  ll <- numeric(length(R0))
  for (i in seq_along(x)) {
    F <- R0 + (R1 - R0) * (x[i] - v0) / w
    if (e[i] > 0) ll <- ll + e[i] * log(F)
    if (m[i] - e[i] > 0) ll <- ll + (m[i] - e[i]) * log1p(-F)
  }
  ok <- th > lo & th < hi
  ll <- ll[ok]
  wt <- exp(ll - max(ll))
  sum(wt * th[ok]) / sum(wt)
}

.bsa_pava <- function(p, w) {
  # weighted pool-adjacent-violators, nondecreasing
  v <- p; ww <- w; len <- rep(1L, length(p))
  i <- 1L
  while (i < length(v)) {
    if (v[i] > v[i + 1] + 1e-12) {
      v[i] <- (v[i] * ww[i] + v[i + 1] * ww[i + 1]) / (ww[i] + ww[i + 1])
      ww[i] <- ww[i] + ww[i + 1]; len[i] <- len[i] + len[i + 1]
      v <- v[-(i + 1)]; ww <- ww[-(i + 1)]; len <- len[-(i + 1)]
      if (i > 1L) i <- i - 1L
    } else i <- i + 1L
  }
  rep(v, len)
}

bsa_opts <- function(cfg) {
  goal <- if (is.null(cfg$goal)) "common" else cfg$goal
  lev <- if (goal == "own") cfg$levels else cfg$grid
  K <- length(lev)
  list(goal = goal,
       levels = lev,
       a = if (goal == "own") cfg$alpha else cfg$p_goal,
       outcome = if (goal == "own") "tox" else "y",
       s = if (!is.null(cfg$bsa_s)) cfg$bsa_s else if (K <= 6) 3 else 5,
       m0 = if (!is.null(cfg$bsa_m0)) cfg$bsa_m0 else 12,
       z = qnorm(1 - (if (!is.null(cfg$bsa_xi)) cfg$bsa_xi else 0.05)),
       quick_zero = if (!is.null(cfg$bsa_quick_zero)) cfg$bsa_quick_zero else TRUE,
       quick_wald = if (!is.null(cfg$bsa_quick_wald)) cfg$bsa_quick_wald else TRUE,
       tox_stop = (goal == "own"),
       top_na = (goal != "own") && (if (!is.null(cfg$bsa_top_na)) cfg$bsa_top_na else TRUE),
       recommend_up = (goal != "own") && (if (!is.null(cfg$bsa_recommend_up)) cfg$bsa_recommend_up else TRUE))
}

.bsa_sub <- function(x, s) {
  j <- max(1, ceiling(x * s - 1e-9))
  c((j - 1) / s, j / s)
}

# one BSA decision from the current level index k and observed data; returns list(k, stop, etheta, action)
bsa_decide <- function(obs, k, op) {
  lev <- op$levels; K <- length(lev); a <- op$a
  if (is.null(obs) || nrow(obs) == 0)
    return(list(k = k, stop = FALSE, etheta = NA, action = "none"))
  idx <- match(round(obs$dose, 8), round(lev, 8))
  if (anyNA(idx)) idx[is.na(idx)] <- vapply(obs$dose[is.na(idx)], function(d) which.min(abs(lev - d)), 1L)
  yv <- obs[[op$outcome]]
  m <- tabulate(idx, K); e <- tabulate(idx[yv == 1], K)
  # 2a: no event at all so far
  if (op$quick_zero && sum(e) == 0)
    return(list(k = min(k + 1L, K), stop = FALSE, etheta = NA, action = "zero"))
  # 2b: Wald check at a well-sampled current dose
  if (op$quick_wald && m[k] >= op$m0) {
    tried <- which(m > 0)
    ph <- .bsa_pava(e[tried] / m[tried], m[tried])[match(k, tried)]
    h <- op$z / sqrt(m[k] * a * (1 - a))
    L <- plogis(qlogis(a) - h); U <- plogis(qlogis(a) + h)
    if (ph < L) {
      if (op$top_na && k == K) return(list(k = k, stop = TRUE, etheta = NA, action = "top_na"))
      return(list(k = min(k + 1L, K), stop = FALSE, etheta = NA, action = "wald_up"))
    }
    if (ph > U) {
      if (op$tox_stop && k == 1L) return(list(k = k, stop = TRUE, etheta = NA, action = "tox_stop"))
      return(list(k = max(k - 1L, 1L), stop = FALSE, etheta = NA, action = "wald_down"))
    }
  }
  # 2c: local Bayesian model on the subinterval containing the current dose
  vv <- .bsa_sub(lev[k], op$s)
  inb <- which(m > 0 & vapply(lev, function(d) all(.bsa_sub(d, op$s) == vv), TRUE))
  et <- bsa_post_mean(lev[inb], m[inb], e[inb], a, vv[1], vv[2])
  nb <- max(k - 1L, 1L):min(k + 1L, K)
  list(k = nb[which.min(abs(lev[nb] - et))], stop = FALSE, etheta = et, action = "bayes")
}

.bsa_cur <- function(state, cfg, op) {
  d <- state$cur
  if (!is.null(cfg$max_safe) && is.finite(cfg$max_safe)) d <- min(d, cfg$max_safe)
  k <- max(which(op$levels <= d + 1e-9), 1L)
  k
}

rule_A_bsa <- list(
  name = "bsa",
  when = "cohort",
  init = function(cfg) {
    op <- bsa_opts(cfg)
    st <- if (op$goal == "own" || is.null(cfg$start)) op$levels[1] else
      op$levels[which.min(abs(op$levels - cfg$start))]
    list(cur = st, stopped = FALSE, n_actions = c(zero = 0, wald = 0, bayes = 0))
  },
  next_dose = function(obs, state, n_next, cfg) {
    op <- bsa_opts(cfg)
    k <- .bsa_cur(state, cfg, op)
    if (!isTRUE(state$stopped) && !is.null(obs) && nrow(obs) > 0) {
      dz <- bsa_decide(obs, k, op)
      if (dz$stop) state$stopped <- TRUE else k <- dz$k
      key <- if (dz$action %in% c("wald_up", "wald_down")) "wald" else dz$action
      if (key %in% names(state$n_actions)) state$n_actions[key] <- state$n_actions[key] + 1
    }
    state$cur <- op$levels[k]
    list(dose = rep(op$levels[k], n_next), dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) {
    op <- bsa_opts(cfg)
    if (isTRUE(state$stopped)) return(list(dose = NA, dose2 = NA, state = state))
    k <- .bsa_cur(state, cfg, op)
    dz <- bsa_decide(obs, k, op)
    if (dz$stop) return(list(dose = NA, dose2 = NA, state = state))
    d <- op$levels[dz$k]
    if (op$recommend_up && is.finite(dz$etheta) && dz$etheta > d) {
      up <- op$levels[op$levels >= dz$etheta - 1e-12]
      if (length(up)) d <- min(up)
    }
    if (!is.null(cfg$max_safe) && is.finite(cfg$max_safe) && d > cfg$max_safe + 1e-9) d <- NA
    list(dose = d, dose2 = NA, state = state)
  }
)
