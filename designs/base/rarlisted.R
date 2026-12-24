# rarlisted.R -- response-adaptive randomization among a few pre-listed doses / packages
#
# Paper: Heath A, Yaskina M, Pechlivanoglou P, Rios J, Offringa M, Klassen TP, Poonai N, Pullenayegum E.
#   "A Bayesian response-adaptive dose finding and comparative effectiveness trial." arXiv:2006.06739v2 (2020).
#   Record R0700. Notes followed: the paper sections 3 (steps 0-4), 6, 7, 11.
#   Saved text: sources/outside/rev2/R0700_arXiv2006.06739.txt (line numbers below refer to it).
#
# What the paper does:
#   - fixed control share R0 = 0.4, never adapted;
#   - each patient is randomized (a) control vs active with probability R0 / 1 - R0 and (b), independently,
#     to one of 3 listed combinations with ratio r_ij;
#   - r_i1 = 1/3; at each interim r_ij = P(p_i = max_k p_k | data so far);
#   - pruning: r_ij <= gamma is set to 0 and the rest renormalised; gamma = 0.05;
#     a pruned combination can return later;
#   - interims after 150, 200, 250, 300, 350 patients, final at 410.
#
# Approximation (speed rule of ): the paper obtains P(best) from a multinomial log-logistic
#   dose-response model fitted by posterior simulation. That model is exactly saturated at the
#   3 combinations, and its coefficient priors are very wide, so the
#   arms share almost no information. It is replaced here by independent conjugate Beta(a0, b0) posteriors on
#   the success probability of each listed dose/package (a0 = b0 = 1 by default; option `prior`).
#   P(best) is computed by one-dimensional quadrature,
#     P(i best) = int dbeta(x; a_i, b_i) prod_{k != i} pbeta(x; a_k, b_k) dx,
#   not by posterior draws (option `n_draws` > 0 gives the Monte Carlo version used by the paper).
#   The acceptance test (accept_rarlisted.R) checks this against Table 3 of the paper.
#
# Tuning constants and their source:
#   gamma = 0.05 (Table 3, L261)
#   ctl_share = 0.4 (Set A only; in Set B the trial engine owns the control centers)
#   r_1 = (1/3, 1/3, 1/3)
#   prior Beta(1, 1)        our choice (see the approximation above); sensitivity in accept_rarlisted.R
#
# STATED CHANGES for the common goal of the simulation:
#   C1. Recommendation: the paper picks the combination with the largest posterior mean success
#       and then runs a non-inferiority test against control. Here recommend returns the
#       CHEAPEST listed dose/package whose posterior mean success is >= cfg$p_goal (NA if none).
#       Option rec_rule = "prob" uses P(p >= p_goal | data) >= rec_prob instead. Option rec_rule = "best"
#       gives the paper's own choice (largest posterior mean).
#   C2. Allocation is the paper's (P(best) with pruning) by default. Option alloc = "goal" re-weights by
#       P(dose i is the cheapest dose reaching p_goal) instead; it is NOT the paper's rule.
#   C3. Set A: the 3 listed doses are on [0, 1] (default 0.25, 0.50, 0.75, option `doses`) and the control
#       arm is dose cfg$control_dose (default 0, i.e. placebo). Listed doses above cfg$max_safe are given
#       ratio 0 (the shared safety rule); the remaining ratios are renormalised.
#   C4. Set B: decisions are made per centre, not per patient. Centers of a stage are split over the
#       listed packages in proportion to r (largest remainder rounding, random tie order; option
#       alloc_centres = "random" draws a multinomial). Default packages: lower + f (upper - lower) for
#       f = 0.25, 0.50, 0.75, visits rounded to whole numbers (option `packages`, a 3 x 2 matrix).
#       Package posteriors pool all patients of the centers given that package (centre effects ignored).
#       Observed centers are matched to the nearest listed package on the range-scaled scale, so noise in
#       the delivered package does not break the bookkeeping.
#   C5. The interim schedule is the trial engine's (cfg$n_stages); the paper's schedule is used in the
#       acceptance test only.

rar_beta_post <- function(s, n, prior = c(1, 1)) cbind(a = prior[1] + s, b = prior[2] + n - s)

# P(arm i has the largest success probability) for independent Beta posteriors
rar_pbest <- function(ab, n_draws = 0L) {
  K <- nrow(ab)
  if (K == 1L) return(1)
  if (n_draws > 0L) {
    dr <- vapply(seq_len(K), function(i) rbeta(n_draws, ab[i, 1], ab[i, 2]), numeric(n_draws))
    w <- tabulate(max.col(dr, ties.method = "random"), nbins = K)
    return(w / n_draws)
  }
  pb <- vapply(seq_len(K), function(i) {
    f <- function(x) {
      v <- dbeta(x, ab[i, 1], ab[i, 2])
      for (k in setdiff(seq_len(K), i)) v <- v * pbeta(x, ab[k, 1], ab[k, 2])
      v
    }
    out <- tryCatch(integrate(f, 0, 1, rel.tol = 1e-8, subdivisions = 500L)$value,
                    error = function(e) NA_real_)
    if (is.na(out)) {             # fallback: fine midpoint grid on the quantile scale
      x <- (seq_len(20000) - 0.5) / 20000
      out <- mean(f(x))
    }
    out
  }, numeric(1))
  pb / sum(pb)
}

# P(arm i is the cheapest arm with p >= p_goal); arms assumed sorted by cost (cheapest first)
rar_pgoal_cheapest <- function(ab, p_goal) {
  q <- pbeta(p_goal, ab[, 1], ab[, 2], lower.tail = FALSE)      # P(p_i >= goal), arms independent
  K <- length(q); w <- numeric(K); nonreach <- 1
  for (i in seq_len(K)) { w[i] <- nonreach * q[i]; nonreach <- nonreach * (1 - q[i]) }
  if (sum(w) <= 0) return(rep(1 / K, K))
  w / sum(w)
}

# Allocation ratios with pruning at gamma, restricted to the `active` arms
rar_weights <- function(s, n, active = rep(TRUE, length(s)), prior = c(1, 1), gamma = 0.05,
                        alloc = "best", p_goal = NA, n_draws = 0L) {
  K <- length(s); r <- numeric(K)
  if (!any(active)) return(r)
  ab <- rar_beta_post(s[active], n[active], prior)
  w <- if (alloc == "goal") rar_pgoal_cheapest(ab, p_goal) else rar_pbest(ab, n_draws)
  w[w <= gamma] <- 0                                 # paper: r_ij = 0 when r_ij <= gamma
  if (sum(w) <= 0) w <- rep(1, length(w))
  r[active] <- w / sum(w)
  r
}

# Recommendation among listed arms (sorted cheapest first)
rar_recommend_idx <- function(s, n, ok, prior, p_goal, rec_rule = "mean", rec_prob = 0.5) {
  ab <- rar_beta_post(s, n, prior)
  pm <- ab[, 1] / (ab[, 1] + ab[, 2])
  ok <- ok & n > 0
  if (rec_rule == "best") {
    if (!any(ok)) return(NA_integer_)
    return(which(ok)[which.max(pm[ok])])
  }
  hit <- if (rec_rule == "prob") pbeta(p_goal, ab[, 1], ab[, 2], lower.tail = FALSE) >= rec_prob
         else pm >= p_goal
  idx <- which(ok & hit)
  if (length(idx) == 0L) NA_integer_ else idx[1]
}

rar_opt <- function(cfg, name, default) if (!is.null(cfg[[name]])) cfg[[name]] else default

# ------------------------------------------------------------------------------------------------
# Set A rule (individual patients, one dose on [0, 1])
# Options read from cfg (all optional): doses, ctl_share, control_dose, gamma, prior, alloc,
#   rec_rule, rec_prob, n_draws.
# ------------------------------------------------------------------------------------------------
rule_A_rarlisted <- list(
  name = "rarlisted",
  when = "stage",
  init = function(cfg) {
    doses <- sort(rar_opt(cfg, "doses", c(0.25, 0.50, 0.75)))
    list(doses = doses, r = rep(1 / length(doses), length(doses)), history = list())
  },
  counts = function(obs, state, cfg) {
    ctl <- rar_opt(cfg, "control_dose", 0)
    K <- length(state$doses); s <- n <- numeric(K)
    if (!is.null(obs) && nrow(obs) > 0) {
      cand <- c(ctl, state$doses)
      j <- vapply(obs$dose, function(d) which.min(abs(cand - d)), integer(1)) - 1L
      keep <- j > 0
      if (any(keep)) {
        jk <- j[keep]; yk <- obs$y[keep]
        s <- vapply(seq_len(K), function(k) sum(yk[jk == k]), numeric(1))
        n <- as.numeric(tabulate(jk, K))
      }
    }
    list(s = s, n = n)
  },
  next_dose = function(obs, state, n_next, cfg) {
    gamma <- rar_opt(cfg, "gamma", 0.05); prior <- rar_opt(cfg, "prior", c(1, 1))
    ctl_share <- rar_opt(cfg, "ctl_share", 0.4); ctl <- rar_opt(cfg, "control_dose", 0)
    max_safe <- rar_opt(cfg, "max_safe", 1)
    cn <- rule_A_rarlisted$counts(obs, state, cfg)
    active <- state$doses <= max_safe + 1e-9
    if (!any(active)) active[1] <- TRUE              # trial engine clamps it; keeps the trial going
    r <- if (sum(cn$n) == 0) { a <- as.numeric(active); a / sum(a) } else
      rar_weights(cn$s, cn$n, active, prior, gamma, rar_opt(cfg, "alloc", "best"),
                  cfg$p_goal, rar_opt(cfg, "n_draws", 0L))
    is_active <- runif(n_next) >= ctl_share          # step (a): control vs active, fixed R0
    arm <- sample.int(length(r), n_next, replace = TRUE, prob = r)   # step (b): independent of (a)
    dose <- ifelse(is_active, state$doses[arm], ctl)
    state$r <- r
    state$history[[length(state$history) + 1L]] <- list(n_obs = sum(cn$n), r = r)
    list(dose = dose, dose2 = NA, state = state)
  },
  recommend = function(obs, state, cfg) {
    cn <- rule_A_rarlisted$counts(obs, state, cfg)
    ok <- state$doses <= rar_opt(cfg, "max_safe", 1) + 1e-9
    i <- rar_recommend_idx(cn$s, cn$n, ok, rar_opt(cfg, "prior", c(1, 1)), cfg$p_goal,
                           rar_opt(cfg, "rec_rule", "mean"), rar_opt(cfg, "rec_prob", 0.5))
    list(dose = if (is.na(i)) NA_real_ else state$doses[i], dose2 = NA, state = state)
  }
)

# ------------------------------------------------------------------------------------------------
# Set B rule (centers in stages, 2-component package)
# Options read from cfg: packages (3 x 2 matrix), gamma, prior, alloc, alloc_centres, rec_rule, rec_prob,
#   n_draws.
# ------------------------------------------------------------------------------------------------
rar_default_packages <- function(cfg) {
  f <- c(0.25, 0.50, 0.75)
  P <- cbind(cfg$lower[1] + f * (cfg$upper[1] - cfg$lower[1]),
             round(cfg$lower[2] + f * (cfg$upper[2] - cfg$lower[2])))
  P
}

rar_split_centres <- function(r, n_centres, how = "round") {
  K <- length(r)
  if (how == "random") return(as.vector(rmultinom(1, n_centres, r)))
  e <- n_centres * r; m <- floor(e); rem <- n_centres - sum(m)
  if (rem > 0) {
    fr <- e - m; ord <- order(-fr, runif(K))
    m[ord[seq_len(rem)]] <- m[ord[seq_len(rem)]] + 1
  }
  m
}

rule_B_rarlisted <- list(
  name = "rarlisted",
  when = "stage",
  init = function(cfg) {
    P <- rar_opt(cfg, "packages", rar_default_packages(cfg))
    P <- as.matrix(P); cost <- as.vector(P %*% cfg$cost)
    P <- P[order(cost), , drop = FALSE]
    list(packages = P, cost = sort(cost), r = rep(1 / nrow(P), nrow(P)), history = list())
  },
  counts = function(obs, state, cfg) {
    K <- nrow(state$packages); s <- n <- numeric(K)
    if (!is.null(obs) && nrow(obs) > 0) {
      o <- obs[is.na(obs$arm) | obs$arm != "ctl", , drop = FALSE]
      if (nrow(o) > 0) {
        sc <- cfg$upper - cfg$lower
        X <- cbind(o$x1, o$x2)
        d <- sapply(seq_len(K), function(k)
          ((X[, 1] - state$packages[k, 1]) / sc[1])^2 + ((X[, 2] - state$packages[k, 2]) / sc[2])^2)
        j <- max.col(-matrix(d, nrow = nrow(o)), ties.method = "first")
        s <- vapply(seq_len(K), function(k) sum(o$y[j == k]), numeric(1))
        n <- vapply(seq_len(K), function(k) sum(o$n[j == k]), numeric(1))
      }
    }
    list(s = s, n = n)
  },
  next_packages = function(obs, state, n_centres, cfg) {
    cn <- rule_B_rarlisted$counts(obs, state, cfg)
    K <- nrow(state$packages)
    r <- if (sum(cn$n) == 0) rep(1 / K, K) else
      rar_weights(cn$s, cn$n, rep(TRUE, K), rar_opt(cfg, "prior", c(1, 1)), rar_opt(cfg, "gamma", 0.05),
                  rar_opt(cfg, "alloc", "best"), cfg$p_goal, rar_opt(cfg, "n_draws", 0L))
    m <- rar_split_centres(r, n_centres, rar_opt(cfg, "alloc_centres", "round"))
    idx <- rep(seq_len(K), m)
    idx <- idx[sample.int(length(idx))]               # random order of centers
    x <- state$packages[idx, , drop = FALSE]
    state$r <- r
    state$history[[length(state$history) + 1L]] <- list(n_obs = sum(cn$n), r = r, m = m)
    list(x = x, state = state)
  },
  recommend = function(obs, state, cfg) {
    cn <- rule_B_rarlisted$counts(obs, state, cfg)
    i <- rar_recommend_idx(cn$s, cn$n, rep(TRUE, nrow(state$packages)), rar_opt(cfg, "prior", c(1, 1)),
                           cfg$p_goal, rar_opt(cfg, "rec_rule", "mean"), rar_opt(cfg, "rec_prob", 0.5))
    list(x = if (is.na(i)) NA else as.vector(state$packages[i, ]), state = state)
  }
)
