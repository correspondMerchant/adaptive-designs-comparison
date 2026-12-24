# cei.R -- constrained expected improvement (cEI) Bayesian optimization for dose combinations, Set A rule.
#
# Paper: Willard J, Golchi S, Moodie EEM (2026). "Bayesian optimization for identification of optimal
#   biological dose combinations in personalized dose-finding trials." Biometrics, DOI 10.1093/biomtc/ujag152.
#   Record R0031. Line numbers [Lnnn] refer to the saved text 10.1093_biomtc_ujag152.txt.
# Notes followed: the paper sections 2, 3 (steps 0-6), 6, 7, 8, 11, 13 and CHECK.md.
# Authors' code: not available (R/Stan, journal supplement not saved).
#
# What is implemented (paper's design):
#   - independent GPs for efficacy f and toxicity g on (dose_1..., dose_J[, z]); prior mean beta(d, z)
#     ("skeleton") plus nu^2 x anisotropic squared-exponential kernel (eq. 3), noise tau^2;
#   - responses normalized before modelling: y' = (y - mean(y)) / sd(y) over all observed data,
#     the prior mean and the threshold g_k^dagger are put on the same scale (our reading);
#   - hyperparameters theta = (l_d1..., l_dJ, l_z, nu, tau), independent inverse-gamma priors (eq. 10 / eq. 14)
#     , parametrized as IG(shape, scale) on l, nu and tau themselves (not squares). Check:
#     with this reading the tau prior means 545/574 = 0.95 (simulation study), 382/460 = 0.83 (OSA efficacy) and
#     325/448 = 0.73 (OSA toxicity) equal sigma_y / sd(y) of the generating models, as expected after
#     normalization by sd(y);
#   - per posterior draw s: GP posterior mean / sd (eq. 4); f*_k(s) = min over the admissible set of a posterior
#     function draw f(s) subject to g(s) <= g_k^dagger; cEI(s) (eq. 7) = [(f* - mu_f) Phi(u) +
#     sigma_f phi(u)] x Phi((g^dagger - mu_g) / sigma_g); integrated cEI = average over s (eq. 8);
#   - time-based escalation box A_{k,t} = [0, rho (t+1)]^J on the grid (eq. 5), rho = 0.5;
#   - next dose = argmax of the integrated cEI over A_{k,t}; whole cohort at that dose;
#   - posterior of the optimum p_k(d) = share of draws with d_opt(s) = d (eq. 9);
#   - entropy stop: H_k = -sum p log p < delta_k on J+1 consecutive time points (minus sign restored,
#      delta = -1 means no stop);
#   - final choice: posterior mode of p_k(d).
#
# APPROXIMATIONS (speed limit of 50 ms per decision; the paper samples theta by MCMC in Stan):
#   A1. theta posterior by a FIXED set of importance draws: S0 draws from the prior (accept setting 500, Set A
#       default 300, cfg$cei_S0), made once per trial from the rule's own seed, weighted by the exact GP marginal
#       likelihood (prior cancels); then S draws (accept 200, Set A default 100, cfg$cei_S) are taken by
#       systematic resampling of the weights (separately for f and g, which are independent
#       a posteriori). The effective sample size of the weights is kept in the state (ess_f, ess_g).
#   A2. Exact marginal likelihood and predictions computed on the unique design points (cell means with
#       noise tau^2 / n_i, plus the within-cell sum of squares); identical to the full n x n formulas.
#       Observed doses not on the candidate grid are snapped to the nearest grid point.
#   A3. f*(s) and d_opt(s) use one joint posterior function draw per theta draw (S function draws).
#   The acceptance test (accept_cei.R) checks that these approximations reproduce the paper's PCS.
#
# Points the paper leaves open, our choices:
#   O1. If no grid point of a function draw meets g(s) <= g^dagger, f*(s) = max of f(s) over the admissible
#       set (no improvement baseline; cEI then follows P(safe)) and d_opt(s) is missing (draw skipped in p_k).
#   O2. Ties broken by the first point in the order d1 then d2 ascending (lowest doses first).
#   O3. Kernel input z coded 0/1 (one binary covariate) as in the paper's examples.
#   O4. After a stratum stops, the other stratum continues with cohorts of 2 per time point until the total
#       sample size is used (accept setting only).
#
# STATED CHANGES for Set A:
#   C1. Efficacy f = -y (y binary response, treated as a Gaussian outcome by the GP, as the paper's continuous
#       model; minimizing f = maximizing response); toxicity g = tox (binary) with g^dagger = cfg$tox_limit.
#   C2. No skeleton is available for Set A truths. Prior mean (cfg$cei_mean): "linear" (default) = least-squares
#       plane in (dose, dose2) refitted to the outcomes so far (a data-based skeleton; terms the design cannot
#       estimate are set to 0); "constant" = observed mean. A constant mean pulls untried pairs towards the mean
#       of the tried ones and so over-states the response at low untried doses (probe_cei_setA.R).
#       Hyperparameter priors: the paper's simulation-study priors (eq. 10), l_d1 / l_d2 rows; no z.
#   C3. Recommendation for the COMMON GOAL (cfg$cei_recommend = "goal", default): the cheapest grid pair
#       (cost = dose + dose2, ties: lower dose first) with posterior mean response >= cfg$p_goal and
#       P(g <= tox_limit) >= cfg$cei_psafe (default 0.8, our constant; the paper's toxicity-stop level gamma_k is
#       not given); NA if none. cfg$cei_recommend = "paper" gives the posterior mode of p(d_opt).
#   C4. Start: the first cohort gets cfg$start for both drugs (common trial: start at the guess);
#       the escalation box is [0, max(rho * k, start)]^J at decision k. cfg$cei_start = "paper" starts at (0, 0).
#   C5. Candidate grid: cfg$cei_levels per drug (default 0, 0.25..., 1 as in the paper) instead of
#       the 0.05 Set A grid (441 pairs would make the joint function draws too slow). Points above cfg$max_safe
#       (drug 1) or cfg$max_safe2 (drug 2, if given) are removed from the candidate set.
#   C6. Decision time index k = number of next_dose calls; until at least 2 outcomes are observed (delay), the
#       previous dose is repeated. Entropy stop (cfg$cei_delta, default -1 = off, as in the paper's simulation
#       study) sets state$stopped and next_dose returns stop = TRUE; the dose is then the posterior
#       mode, so a fixed-N trial engine can continue.
#   C7. sd floor for normalizing binary outcomes (cfg$cei_sd_floor, default 0.25) so that all-0 data at the
#       start do not give a zero scale.
#
# Tuning constants and sources: rho = 0.5; cohort size from cfg$cohort (paper: 2 per stratum
#   and time point); J + 1 = 3 consecutive time points; S0 = 500, S = 200 (ours; S not stated in the paper,
#    Set A uses S0 = 300, S = 100 for the 50 ms speed rule); psafe 0.8 (ours, C3); priors eq. 10 and eq. 14.

`%||%` <- function(a, b) if (is.null(a)) b else a

## ---------------------------------------------------------------- priors (IG(shape, scale)) ---------------
cei_priors <- list(
  sim = list(  # eq. 10: rows l_d1, l_d2, l_z1, nu, tau
    f = rbind(l_d1 = c(11.8, 15.2), l_d2 = c(21, 13.9), l_z = c(0.945, 4.47), nu = c(38.8, 16.5), tau = c(575, 545)),
    g = rbind(l_d1 = c(19.5, 16.4), l_d2 = c(18.9, 15.7), l_z = c(0.945, 4.47), nu = c(34.6, 16.2), tau = c(575, 545))),
  osa = list(  # eq. 14
    f = rbind(l_d1 = c(28.0, 25.3), l_d2 = c(30.7, 23.5), l_z = c(0.945, 4.47), nu = c(53.8, 44.1), tau = c(461, 382)),
    g = rbind(l_d1 = c(26.4, 18.8), l_d2 = c(17.7, 17.8), l_z = c(0.945, 4.47), nu = c(49.5, 63.3), tau = c(449, 325))))

# draws: matrix S0 x (J length-scales [, l_z], nu, tau)
cei_prior_draws <- function(pri, J, use_z, S0) {
  rows <- c(paste0("l_d", seq_len(J)), if (use_z) "l_z", "nu", "tau")
  if (J > 2) rows <- c(rep("l_d2", J), if (use_z) "l_z", "nu", "tau")  # not used in this work
  sapply(rows, function(r) 1 / rgamma(S0, shape = pri[r, 1], rate = pri[r, 2]))
}

cei_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

## ---------------------------------------------------------------- GP pieces --------------------------------
# All inputs are rows of a fixed point set P (the dose grid, times the strata). Per-dimension squared distances
# are computed once (cei_dist), so a kernel for any theta draw is exp(-sum_j D_j / (2 l_j^2)) on indices.
cei_dist <- function(P) lapply(seq_len(ncol(P)), function(j) outer(P[, j], P[, j], "-")^2)

cei_kidx <- function(D, l, i, j) {
  E <- D[[1]][i, j, drop = FALSE] / (2 * l[1]^2)
  if (length(D) > 1) for (q in 2:length(D)) E <- E + D[[q]][i, j, drop = FALSE] / (2 * l[q]^2)
  exp(-E)
}

cei_chol <- function(M) {
  out <- tryCatch(chol(M), error = function(e) NULL)
  jit <- 1e-10 * mean(diag(M))
  while (is.null(out)) { jit <- jit * 10; out <- tryCatch(chol(M + diag(jit, nrow(M))), error = function(e) NULL) }
  out
}

# Fit: idx = point index (in P) of each observation, y outcomes (original scale), beta_P prior mean at every
# point of P (original scale), draws (prior draws of theta), D = cei_dist(P).
cei_fit <- function(idx, y, beta_P, draws, D, sd_floor = 0) {
  cen <- mean(y); sc <- max(if (length(y) > 1) sd(y) else 0, sd_floor, 1e-8)
  yn <- (y - cen) / sc
  ui <- sort(unique(idx)); g <- match(idx, ui)
  nu_ <- tabulate(g, length(ui)); ybar <- as.vector(rowsum(yn, g, reorder = TRUE)) / nu_
  bu <- (beta_P[ui] - cen) / sc
  W <- sum((yn - ybar[g])^2); n <- length(y); m <- length(ui)
  r <- ybar - bu
  p <- length(D); S0 <- nrow(draws)
  Du <- lapply(D, function(M) M[ui, ui, drop = FALSE])
  ll <- numeric(S0)
  for (s in seq_len(S0)) {
    th <- draws[s, ]; ta <- th[p + 2]
    Ku <- th[p + 1]^2 * cei_kidx(Du, th[1:p], seq_len(m), seq_len(m)) + diag(ta^2 / nu_, m)
    L <- cei_chol(Ku)
    v <- backsolve(L, r, transpose = TRUE)
    ll[s] <- -sum(log(diag(L))) - 0.5 * sum(v^2) - (n - m) * log(ta) - W / (2 * ta^2)
  }
  w <- exp(ll - max(ll)); w <- w / sum(w)
  list(ui = ui, nu = nu_, r = r, cen = cen, sc = sc, draws = draws, w = w, ess = 1 / sum(w^2), p = p,
       D = D, beta_P = beta_P)
}

cei_sysres <- function(w, S) {  # systematic resampling indices
  u <- (runif(1) + 0:(S - 1)) / S
  findInterval(u, cumsum(w), left.open = TRUE) + 1L
}

# posterior (normalized scale) at candidate points cand (indices in P) for theta draw s
cei_post <- function(fit, s, cand) {
  p <- fit$p; th <- fit$draws[s, ]; l <- th[1:p]; nv <- th[p + 1]; ta <- th[p + 2]
  m <- length(fit$ui)
  L <- cei_chol(nv^2 * cei_kidx(fit$D, l, fit$ui, fit$ui) + diag(ta^2 / fit$nu, m))
  Ks <- nv^2 * cei_kidx(fit$D, l, cand, fit$ui)
  a <- backsolve(L, backsolve(L, fit$r, transpose = TRUE))
  V <- backsolve(L, t(Ks), transpose = TRUE)
  mu <- (fit$beta_P[cand] - fit$cen) / fit$sc + as.vector(Ks %*% a)
  C <- nv^2 * cei_kidx(fit$D, l, cand, cand) - crossprod(V)
  list(mu = mu, C = C, sd = sqrt(pmax(diag(C), 1e-12)))
}

# One step on the candidate set cand (indices in P; the admissible set of one stratum):
# integrated cEI (eq. 7-8), p(d_opt) (eq. 9), and theta-averaged posterior summaries (original scale).
cei_step <- function(fitf, fitg, cand, gdag, S = 200) {
  nc <- length(cand)
  idf <- cei_sysres(fitf$w, S); idg <- cei_sysres(fitg$w, S)
  gdn <- (gdag - fitg$cen) / fitg$sc
  prep <- function(fit, ids) {
    u <- unique(ids)
    L <- lapply(u, function(s) { q <- cei_post(fit, s, cand); q$R <- cei_chol(q$C + diag(1e-8, nc)); q })
    L[match(ids, u)]
  }
  QF <- prep(fitf, idf); QG <- prep(fitg, idg)
  Zf <- matrix(rnorm(nc * S), nc); Zg <- matrix(rnorm(nc * S), nc)
  cei <- numeric(nc); mu_f <- numeric(nc); mu_g <- numeric(nc); psafe <- numeric(nc); dopt <- integer(S)
  for (s in seq_len(S)) {
    qf <- QF[[s]]; qg <- QG[[s]]
    fdraw <- qf$mu + as.vector(crossprod(qf$R, Zf[, s]))
    gdraw <- qg$mu + as.vector(crossprod(qg$R, Zg[, s]))
    feas <- gdraw <= gdn
    if (any(feas)) {
      fstar <- min(fdraw[feas]); dopt[s] <- which(feas)[which.min(fdraw[feas])]
    } else { fstar <- max(fdraw); dopt[s] <- NA_integer_ }
    u <- (fstar - qf$mu) / qf$sd
    ps <- pnorm((gdn - qg$mu) / qg$sd)
    cei <- cei + ((fstar - qf$mu) * pnorm(u) + qf$sd * dnorm(u)) * ps
    mu_f <- mu_f + qf$mu; mu_g <- mu_g + qg$mu; psafe <- psafe + ps
  }
  popt <- tabulate(dopt[!is.na(dopt)], nc); popt <- if (sum(popt) > 0) popt / sum(popt) else popt
  H <- if (sum(popt) > 0) -sum(popt[popt > 0] * log(popt[popt > 0])) else NA_real_
  list(cei = cei / S, popt = popt, H = H, mode = if (sum(popt) > 0) which.max(popt) else NA_integer_,
       mu_f = fitf$cen + fitf$sc * mu_f / S, mu_g = fitg$cen + fitg$sc * mu_g / S, psafe = psafe / S, n_feasible = sum(!is.na(dopt)),
       ess_f = fitf$ess, ess_g = fitg$ess)
}

cei_grid <- function(levels, J) {
  G <- as.matrix(expand.grid(rep(list(levels), J)))
  G <- G[do.call(order, as.data.frame(G)), , drop = FALSE]   # d1, then d2 ascending (O2)
  colnames(G) <- paste0("d", seq_len(J)); rownames(G) <- NULL
  G
}

## ---------------------------------------------------------------- Set A rule (one group) -------------------
rule_A_cei <- list(
  when = "cohort",
  init = function(cfg) {
    J <- cfg$cei_J %||% 2
    seed <- cfg$cei_seed %||% 31L
    lev <- cfg$cei_levels %||% seq(0, 1, by = 0.25)
    pri <- cei_priors[[cfg$cei_prior %||% "sim"]]
    S0 <- cfg$cei_S0 %||% 300
    dr <- cei_with_seed(seed, list(f = cei_prior_draws(pri$f, J, FALSE, S0), g = cei_prior_draws(pri$g, J, FALSE, S0)))
    G <- cei_grid(lev, J)
    list(k = 0L, J = J, seed = seed, grid = G, D = cei_dist(G), draws = dr, last = NULL, Hrun = 0L,
         stopped = FALSE, H = numeric(0), ess = NULL)
  },
  next_dose = function(obs, state, n_next, cfg) {
    J <- state$J; G <- state$grid; rho <- cfg$cei_rho %||% 0.5
    k <- state$k; state$k <- k + 1L
    st0 <- if (identical(cfg$cei_start, "paper")) 0 else (cfg$start %||% 0)
    st0 <- rep_len(st0, J)
    ok <- cei_cand_ok(G, cfg)
    if (k == 0L || is.null(obs) || sum(!is.na(obs$y)) < 2) {
      d <- if (is.null(state$last)) st0 else state$last
    } else {
      up <- max(rho * k, max(st0))
      A <- which(ok & apply(G <= up + 1e-9, 1, all))
      if (length(A) == 0) A <- which.min(rowSums(G))
      sp <- cei_A_fit_step(obs, state, cfg, A)
      state$H <- c(state$H, sp$H); state$ess <- c(f = sp$ess_f, g = sp$ess_g)
      delta <- cfg$cei_delta %||% -1
      state$Hrun <- if (!is.na(sp$H) && sp$H < delta) state$Hrun + 1L else 0L
      if (state$Hrun >= J + 1) state$stopped <- TRUE
      j <- if (state$stopped && !is.na(sp$mode)) sp$mode else which.max(sp$cei)
      d <- G[A[j], ]
    }
    d <- as.numeric(d); state$last <- d
    list(dose = rep(d[1], n_next), dose2 = if (J >= 2) rep(d[2], n_next) else NA,
         state = state, stop = state$stopped)
  },
  recommend = function(obs, state, cfg) {
    J <- state$J; G <- state$grid
    ok <- which(cei_cand_ok(G, cfg))
    if (is.null(obs) || sum(!is.na(obs$y)) < 2 || length(ok) == 0)
      return(list(dose = NA, dose2 = NA, state = state))
    sp <- cei_A_fit_step(obs, state, cfg, ok, seed_add = 777L)
    if (identical(cfg$cei_recommend, "paper")) {
      j <- sp$mode
    } else {
      resp <- -sp$mu_f
      good <- which(resp >= cfg$p_goal & sp$psafe >= (cfg$cei_psafe %||% 0.8))
      j <- if (length(good) == 0) NA else {
        cost <- as.vector(G[ok[good], , drop = FALSE] %*% rep_len(cfg$cei_cost %||% 1, J))
        good[order(round(cost, 9), G[ok[good], 1])[1]]
      }
    }
    if (is.na(j)) return(list(dose = NA, dose2 = NA, state = state))
    d <- as.numeric(G[ok[j], ])
    list(dose = d[1], dose2 = if (J >= 2) d[2] else NA, state = state)
  }
)

# C2: prior mean for Set A at every grid point: "constant" = observed mean; "linear" = least-squares plane in
# the doses fitted to the observed outcomes (terms that the design cannot estimate are dropped, so with one
# dose pair it is the observed mean).
cei_prior_mean <- function(G, idx, y, type = "linear") {
  if (type == "constant") return(rep(mean(y), nrow(G)))
  X <- G[idx, , drop = FALSE]
  fit <- lm.fit(cbind(1, X), y)
  b <- fit$coefficients; b[is.na(b)] <- 0
  as.vector(cbind(1, G) %*% b)
}

cei_cand_ok <- function(G, cfg) {
  ok <- G[, 1] <= (cfg$max_safe %||% 1) + 1e-9
  if (ncol(G) >= 2) ok <- ok & G[, 2] <= (cfg$max_safe2 %||% 1) + 1e-9
  ok
}

cei_A_fit_step <- function(obs, state, cfg, A, seed_add = 0L) {
  o <- obs[!is.na(obs$y) & !is.na(obs$tox), , drop = FALSE]
  G <- state$grid
  key <- if (state$J >= 2) paste(round(o$dose, 6), round(o$dose2, 6)) else as.character(round(o$dose, 6))
  gk <- if (state$J >= 2) paste(round(G[, 1], 6), round(G[, 2], 6)) else as.character(round(G[, 1], 6))
  idx <- match(key, gk)
  if (anyNA(idx)) {  # doses off the candidate grid (trial engine clamping): snap to the nearest grid point
    X <- if (state$J >= 2) cbind(o$dose, o$dose2) else cbind(o$dose)
    for (i in which(is.na(idx))) idx[i] <- which.min(colSums((t(G) - X[i, ])^2))
  }
  fl <- cfg$cei_sd_floor %||% 0.25
  mt <- cfg$cei_mean %||% "linear"
  ff <- cei_fit(idx, -o$y, cei_prior_mean(G, idx, -o$y, mt), state$draws$f, state$D, fl)   # C1, C2
  fg <- cei_fit(idx, o$tox, cei_prior_mean(G, idx, o$tox, mt), state$draws$g, state$D, fl)
  cei_with_seed(state$seed + 1000L * state$k + seed_add,
                cei_step(ff, fg, A, cfg$tox_limit %||% 0.30, S = cfg$cei_S %||% 100))
}

## ---------------------------------------------------------------- paper's own setting (stratified) --------
# OSA example (Section 4): truths, prior means Figure 3 C/D (rows d2 = 1.75.5.25, 0;
# columns d1 = 0.25.5.75, 1), thresholds g0 = 1.5, g1 = 2, sigma_f = 7.68, sigma_g = 1.29 (Table 1).
cei_osa <- local({
  phi0 <- c(-1.38, -4.08, -0.48, -4.23, 2.45, -7.51, -1.56)
  phi1 <- c(1.05, -11.28, -8.32, -17.02, 8.17, 2.34, 4.61)
  psi <- c(-0.59, 1.83, 2.26, -4.05, 1.79, 0.47, 2.91)
  q <- function(b, d1, d2) b[1] + b[2] * d1 + b[3] * d2 + b[4] * d1 * d2 + b[5] * d1^2 + b[6] * d2^2 + b[7] * d1^2 * d2^2
  # grid order of cei_grid: d1 slow, d2 fast; figure grids are printed with rows d2 = 1 (top) .. 0, columns d1
  tog <- function(v) { M <- matrix(v, 5, 5, byrow = TRUE)[5:1, ]; as.vector(M) }   # column-major: d2 fast within d1
  bf0 <- tog(c(-9.4, -11.5, -13.3, -14.6, -17.1, -5.8, -7.3, -8.9, -10.3, -11.7, -3.5, -5, -6.6, -7.1, -8,
               -1.6, -2.9, -4.1, -4.6, -4.9, -1.3, -2.4, -2.7, -2.9, -3.4))
  bf1 <- tog(c(-4.6, -11.2, -16, -19, -20.5, -3.7, -9.2, -13, -16.1, -17, -2.3, -6.9, -10.1, -12.2, -12.7,
               -0.9, -4.2, -6.6, -8, -8, 1, -1, -3.1, -2.5, -1.7))
  bg0 <- tog(c(2.1, 1.9, 2.2, 3.1, 4.6, 1.3, 1.2, 1.6, 2.4, 3.7, 0.7, 0.7, 1.2, 2, 3, 0, 0.3, 1, 1.8, 2.8,
               -0.6, 0, 0.8, 1.8, 3))
  bg1 <- tog(c(2.2, 1.9, 2.2, 3.1, 4.6, 1.4, 1.2, 1.7, 2.4, 3.6, 0.7, 0.8, 1.2, 1.9, 3, 0, 0.3, 0.9, 1.8, 2.8,
               -0.6, 0, 0.8, 1.8, 3))
  G <- cei_grid(seq(0, 1, 0.25), 2)
  list(G = G,
       f = function(d1, d2, z) if (z == 0) q(phi0, d1, d2) else q(phi1, d1, d2),
       g = function(d1, d2, z) q(psi, d1, d2),
       bf = list(bf0, bf1), bg = list(bg0, bg1), gdag = c(1.5, 2), sf = c(7.68, 7.68), sg = c(1.29, 1.29),
       prior = "osa")
})

# Simulation study (Section 3): h_e, h_t grids of Figure 1; Table 1 scenarios.
cei_sim_truth <- local({
  tog <- function(v) { M <- matrix(v, 5, 5, byrow = TRUE)[5:1, ]; as.vector(M) }
  he1 <- tog(c(-8, -8.5, -9.5, -10.5, -11.5, -6, -6.5, -7.5, -8.5, -9.5, -4, -4.5, -5.5, -6.5, -7.5,
               -2, -2.5, -3.5, -4.5, -5.5, 0, -1, -2, -3, -4))
  ht1 <- tog(c(4, 4.5, 5.5, 6.5, 7.5, 3, 3.5, 4.5, 5.5, 6.5, 2, 2.5, 3.5, 4.5, 5.5, 1, 1.5, 2.5, 3.5, 4.5,
               0, 1, 2, 3, 4))
  list(G = cei_grid(seq(0, 1, 0.25), 2), he = list(he1, he1 - 2, he1 - 4), ht = list(ht1, ht1 + 1, ht1 + 2))
})

cei_true_opt <- function(fv, gv, gdag, G) {
  feas <- which(gv <= gdag + 1e-9); j <- feas[which.min(fv[feas])]
  list(j = j, d = G[j, ], f = fv[j], g = gv[j])
}

# One trial of the paper's stratified design in the OSA setting (two strata, r = 2 per stratum per time point).
cei_paper_trial <- function(seed, setting = cei_osa, N = 120, r = 2, rho = 0.5, delta = -1, S0 = 500, S = 200) {
  set.seed(seed)
  G <- setting$G; nc <- nrow(G); K <- 2
  dr <- list(f = cei_prior_draws(cei_priors[[setting$prior]]$f, 2, TRUE, S0),
             g = cei_prior_draws(cei_priors[[setting$prior]]$g, 2, TRUE, S0))
  Xall <- rbind(cbind(G, z = 0), cbind(G, z = 1))
  bf_all <- c(setting$bf[[1]], setting$bf[[2]]); bg_all <- c(setting$bg[[1]], setting$bg[[2]])
  Dall <- cei_dist(Xall)
  dat <- NULL; dcur <- list(c(0, 0), c(0, 0)); active <- c(TRUE, TRUE); run <- c(0L, 0L)
  nk <- c(0L, 0L); t <- 0L; last <- vector("list", K)
  repeat {
    for (k in which(active)) {   # treat r patients per active stratum at time t
      nn <- min(r, N - sum(nk)); if (nn <= 0) break
      d <- dcur[[k]]; z <- k - 1
      yf <- setting$f(d[1], d[2], z) + rnorm(nn, 0, setting$sf[k])
      yg <- setting$g(d[1], d[2], z) + rnorm(nn, 0, setting$sg[k])
      dat <- rbind(dat, cbind(d1 = d[1], d2 = d[2], z = z, yf = yf, yg = yg)); nk[k] <- nk[k] + nn
    }
    key <- (dat[, "z"]) * nc + match(paste(dat[, 1], dat[, 2]), paste(G[, 1], G[, 2]))
    ff <- cei_fit(key, dat[, "yf"], bf_all, dr$f, Dall); fg <- cei_fit(key, dat[, "yg"], bg_all, dr$g, Dall)
    up <- rho * (t + 1)
    A <- which(apply(G <= up + 1e-9, 1, all))
    for (k in 1:K) {
      idx <- (k - 1) * nc + A
      sp <- cei_step(ff, fg, idx, setting$gdag[k], S)
      last[[k]] <- list(A = A, sp = sp)
      if (active[k]) {
        run[k] <- if (!is.na(sp$H) && sp$H < delta) run[k] + 1L else 0L
        if (run[k] >= 3) active[k] <- FALSE
        dcur[[k]] <- as.numeric(G[A[which.max(sp$cei)], ])
      }
    }
    t <- t + 1L
    if (sum(nk) >= N || !any(active)) break
  }
  rec <- sapply(1:K, function(k) { s <- last[[k]]; if (is.na(s$sp$mode)) NA else s$A[s$sp$mode] })
  list(rec = rec, n = nk, t = t, ess = c(ff$ess, fg$ess))
}
