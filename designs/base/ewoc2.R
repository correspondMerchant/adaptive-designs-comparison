## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## ewoc2.R -- rule_A_ewoc2 (Set A, two drugs on [0,1]^2)
##
## Paper: Jimenez JL, Tighiouart M (2022). Combining cytotoxic agents with continuous dose levels in seamless
##   phase I-II clinical trials. JRSS-C, doi 10.1111/rssc.12598. See the paper,
##   sections 2, 3, 6, 7, 11 followed. Where text and code differ, the authors' code decides (
##   risk 6): the authors' repository Phase-I-II-design-combining-two-cytotoxics-main/{trial_simulation.R,
##   parameters_declaration.R, stage_one.bug.txt, marginal_models.bug.txt}.
##
## Model: P(DLT) = Phi(a0 + a1 x + a2 y + a3 x y), a0 = qnorm(rho00),
##   a1 = qnorm(rho10) - a0, a2 = qnorm(rho01) - a0; rho01, rho10 ~ U(0,1), rho00 = temp * min(rho01, rho10),
##   temp ~ U(0,1), a3 ~ Gamma(0.1, rate 0.1). P(resp) = Phi(b0 + b1 x + b2 y + b3 x y + b4 x^2 + b5 y^2),
##   b0, b4, b5 ~ N(0, sd 10); b1, b2, b3 ~ Gamma(0.1, 0.1). Independent Bernoulli likelihoods.
##
## Design:
##   Stage I (N1 patients, pairs): patients 1-2 at the start dose. Pair 2: patient 3 = (X2, Qy|x=X2),
##     patient 4 = (Qx|y=Y1, Y1) (trial_simulation.R L54-L69). Pair c >= 3, p = 2c-3, q = 2c-2: if X[p] == X[p-2]
##     then (Qx|y=Y[p], Y[p]) and (X[q], Qy|x=X[q]); else (X[p], Qy|x=X[p]) and (Qx|y=Y[q], Y[q]) (L105-L136).
##     Q = alpha-th percentile of the posterior of the conditional MTD, after dropping draws at or below the 0 mg
##     dose (lbx = -10/15, lby = -1; parameters_declaration.R L34-L35), clipped to [0,1], and capped at the dose of
##     the reference patient (p for x1/y1, q for x2/y2) + delta1 (L57-L64, L105-L127). alpha index = pair - 1.
##   Stage II (cohorts of 5): marginal posterior medians of all parameters; x drawn by rejection
##     sampling (uniform proposal, envelope = max over the 101-point x grid) from piE(x, y(x)), y(x) = plug-in MTD
##     curve clipped to [0,1]; the dose pair is (x, clipped y(x)) (trial_simulation.R L194-L229). Refit after every
##     cohort on all data of both stages.
##   Paper recommendation: argmax over the 101-point x grid, points with y(x) in [0,1], of
##     P(piE(x, y(x)) > theta_E | D) (trial_simulation.R L272-L357).
##
## Tuning constants (source): theta_Z = 1/3 (parameters_declaration.R L5; paper 0.33); theta_E = 0.15 (L8;
##   N1 = N2 = 30, m2 = 5 (L11-L13); pairs in stage I; delta1 = 0.2 (L16, not in the paper
##   text); alpha = 0.40, 0.45, then 0.50 (L41-L48; the paper text says 0.25 rising by 0.05 to 0.5; option
##   alpha_text = TRUE gives 0.25, 0.30..., 0.50); start (0,0); x grid of 101 points (L37-L38); delta_Z1 =
##   0.5, delta_Z2 = 0.7, delta_E0 = 0.1 (L21-L23): the stopping probabilities are computed and kept in
##   the state, but, as in the authors' simulation code, they never stop accrual (trial_simulation.R L50, L257, L292).
##
## Approximations (speed limit of 50 ms per decision; replaces JAGS with 1 chain, 5000 adaptation, 2500 kept draws):
##   P1. Toxicity posterior: self-normalized importance sampling over a FIXED set of M_tox = 100000 prior draws
##       (seed 48301); the per-draw log-likelihood is updated incrementally as outcomes arrive; draws with weight
##       below 1e-7 of the largest are dropped. Weighted quantiles and weighted medians replace JAGS sample
##       quantiles and medians. If the effective sample size (ESS) falls below ess_min = 2000, the posterior is
##       recomputed from M_adapt = 40000 draws of a multivariate t(5) fitted to the weighted draws in
##       (qnorm rho01, qnorm rho10, qlogis temp, log a3), scale x1.5, weighted against prior x likelihood (seed 48302).
##   P2. Efficacy posterior: b1..b3 written as qgamma(pnorm(z), 0.1, 0.1) with z ~ N(0,1) (same prior); posterior
##       mode by BFGS, then adaptive multiple importance sampling: 4 rounds of K_eff = 2000 multivariate t(5) draws
##       (first round centred at the mode, scale 1.5 x inverse Hessian; later rounds refitted to the weighted draws),
##       deterministic-mixture weights, fixed seeds 48304-48307.
##   Checks: ewoc2_check_jags.R / ewoc2_check_refs.R (stage I doses vs long importance sampling and long nimble
##   MCMC on 3 fixed data sets), ewoc2_check_saved.R (all stage I pairs of 200 saved JAGS trials), ewoc2_check_eff.R.
##
## Stated changes for the Set A head-to-head (mode "common"; mode "paper" keeps the paper's version):
##   C1. theta_Z = cfg$tox_limit (0.30) instead of 1/3, so the MTD curve is the shared safety limit's curve.
##   C2. Start dose = cfg$start (scalar = both drugs) instead of (0,0).
##   C3. recommend: common goal = lowest cost (dose + dose2, option cost) point of cfg$grid x cfg$grid with
##       plug-in P(resp) (coefficient posterior medians, as the paper's allocation uses) >= cfg$p_goal and plug-in
##       P(DLT) <= theta_Z; NA if none. Option rec_stat = "mean" uses the posterior mean P(resp) instead (smoke test:
##       0.10 reaching the goal against 0.30 for the plug-in). The paper's argmax rule is kept as recommend_paper
##       and as the field $paper in recommend's state.
##   C4. N1 = round(cfg$N / 2) (paper 30 of 60). The rule accepts any n_next: stage I doses are produced pair by pair
##       (a pair is computed when its first patient is requested; an unfinished pair is completed at the next call),
##       stage II draws n_next points on the current curve. Preferred cohort sizes: 2 then 5 ($cohort_size).
##   C5. Doses are clipped to cfg$max_safe when it is numeric (length 1: both drugs; length 2: per drug).
##   C6. Only outcomes observed at the decision time are used (delay); the alternation and the +delta1 cap use the
##       doses already assigned (kept in the state).
##   C7. Stage II random draws use a private seed (opts$seed, assigned count), so the caller's RNG is untouched.

.ewoc2_env <- new.env()

ewoc2_opts <- function(...) {
  o <- list(mode = "common", theta_Z = 1/3, theta_E = 0.15, m1 = 2, m2 = 5, delta1 = 0.2, lbx = -10/15, lby = -1,
            alpha_text = FALSE, x_grid = seq(0, 1, length.out = 101), M_tox = 100000, tox_seed = 48301, prune = 1e-7,
            ess_min = 2000, M_adapt = 40000, adapt_seed = 48302, K_eff = 2000, eff_iter = 4, eff_scale = 1.5,
            eff_seed = 48303, rec_stat = "plugin",
            cost = c(1, 1), start = c(0, 0), N1 = 30, seed = 1, delta_Z1 = 0.5, delta_Z2 = 0.7, delta_E0 = 0.1)
  a <- list(...)
  o[names(a)] <- a
  o
}

ewoc2_alpha <- function(i, opts) {                 # i = pair number - 1 (alpha[c1 - 1] in trial_simulation.R)
  if (isTRUE(opts$alpha_text)) return(min(0.25 + 0.05 * (i - 1), 0.5))
  c(0.4, 0.45, 0.5)[min(i, 3)]
}

with_private_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

wquantile <- function(v, w, p) {
  o <- order(v); v <- v[o]; cw <- cumsum(w[o]) / sum(w)
  i <- which(cw >= p)[1]
  if (is.na(i)) return(v[length(v)])
  if (i == 1) return(v[1])
  ## linear interpolation between neighbors on the cumulative weight scale
  v[i - 1] + (v[i] - v[i - 1]) * (p - cw[i - 1]) / (cw[i] - cw[i - 1])
}

## ---------------- toxicity posterior ----------------
tox_derive <- function(d) {
  d$rho00 <- d$temp * pmin(d$rho01, d$rho10)
  d$a0 <- qnorm(d$rho00)
  d$a0[!is.finite(d$a0)] <- -38
  d$a1 <- qnorm(d$rho10) - d$a0
  d$a2 <- qnorm(d$rho01) - d$a0
  d
}

tox_prior_draws <- function(M, seed) {
  key <- paste0("tox_", M, "_", seed)
  if (!is.null(.ewoc2_env[[key]])) return(.ewoc2_env[[key]])
  d <- with_private_seed(seed, list(rho01 = runif(M), rho10 = runif(M), temp = runif(M), a3 = rgamma(M, 0.1, 0.1)))
  d <- tox_derive(d)
  .ewoc2_env[[key]] <- d
  d
}

tox_ll <- function(d, x, y, z, ll = 0) {
  for (i in seq_along(x)) {
    eta <- d$a0 + d$a1 * x[i] + d$a2 * y[i] + d$a3 * x[i] * y[i]
    ll <- ll + pnorm(eta, lower.tail = (z[i] == 1), log.p = TRUE)
  }
  ll
}

tox_u <- function(d) cbind(qnorm(d$rho01), qnorm(d$rho10), qlogis(d$temp), log(d$a3))
tox_from_u <- function(u) tox_derive(list(rho01 = pnorm(u[, 1]), rho10 = pnorm(u[, 2]), temp = plogis(u[, 3]),
                                          a3 = exp(u[, 4])))
tox_logprior_u <- function(u) dnorm(u[, 1], log = TRUE) + dnorm(u[, 2], log = TRUE) + dlogis(u[, 3], log = TRUE) +
  dgamma(exp(u[, 4]), 0.1, 0.1, log = TRUE) + u[, 4]

rmvt_fixed <- function(K, mu, S, df, seed) {
  with_private_seed(seed, {
    R <- chol(S)
    zz <- matrix(rnorm(K * length(mu)), K) %*% R
    zz / sqrt(rchisq(K, df) / df) + matrix(mu, K, length(mu), byrow = TRUE)
  })
}
dmvt_log <- function(u, mu, S, df) {
  p <- length(mu); R <- chol(S)
  zz <- (u - matrix(mu, nrow(u), p, byrow = TRUE)) %*% backsolve(R, diag(p))   # rows: R^-T (u - mu)
  q <- rowSums(zz^2)
  lgamma((df + p) / 2) - lgamma(df / 2) - p / 2 * log(df * pi) - sum(log(diag(R))) - (df + p) / 2 * log1p(q / df)
}

wsel <- function(d, w, keep) {
  out <- lapply(d[c("rho00", "rho01", "rho10", "temp", "a3", "a0", "a1", "a2")], `[`, keep)
  out$w <- w[keep] / sum(w[keep])
  out
}

## obs columns used: id, dose, dose2, tox. cache = list(ids, ll) for the fixed prior set.
tox_posterior <- function(obs, opts, cache = NULL) {
  d <- tox_prior_draws(opts$M_tox, opts$tox_seed)
  ids <- if (nrow(obs)) obs$id else integer(0)
  if (is.null(cache) || !all(cache$ids %in% ids)) cache <- list(ids = integer(0), ll = numeric(opts$M_tox))
  new <- which(!(ids %in% cache$ids))
  if (length(new)) {
    cache$ll <- tox_ll(d, obs$dose[new], obs$dose2[new], obs$tox[new], cache$ll)
    cache$ids <- c(cache$ids, ids[new])
  }
  w <- exp(cache$ll - max(cache$ll))
  ess <- sum(w)^2 / sum(w^2)
  keep <- which(w > opts$prune * max(w))
  post <- wsel(d, w, keep); post$ess <- ess; post$adapted <- FALSE
  if (ess < opts$ess_min && nrow(obs) > 0) {
    u <- tox_u(post)
    mu <- colSums(u * post$w)
    S <- crossprod(sqrt(post$w) * (u - matrix(mu, nrow(u), 4, byrow = TRUE))) + diag(1e-6, 4)
    S <- S * 1.5^2
    un <- rmvt_fixed(opts$M_adapt, mu, S, 5, opts$adapt_seed)
    dn <- tox_from_u(un)
    lw <- tox_logprior_u(un) + tox_ll(dn, obs$dose, obs$dose2, obs$tox) - dmvt_log(un, mu, S, 5)
    lw[!is.finite(lw)] <- -Inf
    w2 <- exp(lw - max(lw))
    ess2 <- sum(w2)^2 / sum(w2^2)
    if (ess2 > ess) {
      post <- wsel(dn, w2, which(w2 > 1e-10 * max(w2))); post$ess <- ess2; post$adapted <- TRUE
    }
  }
  list(post = post, cache = cache)
}

## conditional MTD draws: X given Y = yv, and Y given X = xv
mtd_x_given_y <- function(post, yv, thZ) (qnorm(thZ) - post$a0 - post$a2 * yv) / (post$a1 + post$a3 * yv)
mtd_y_given_x <- function(post, xv, thZ) (qnorm(thZ) - post$a0 - post$a1 * xv) / (post$a2 + post$a3 * xv)

ewoc_q <- function(v, w, lb, alpha, prev, delta1) {
  k <- v > lb
  q <- if (any(k)) wquantile(v[k], w[k], alpha) else 0
  q <- min(max(0, q), 1)
  if (q - prev > delta1) q <- prev + delta1
  q
}

tox_medians <- function(post) {
  sapply(post[c("rho00", "rho01", "rho10", "a3")], function(v) wquantile(v, post$w, 0.5))
}

mtd_curve <- function(med, thZ, x) {
  a0 <- qnorm(med[["rho00"]]); a1 <- qnorm(med[["rho10"]]) - a0; a2 <- qnorm(med[["rho01"]]) - a0
  (qnorm(thZ) - a0 - a1 * x) / (a2 + med[["a3"]] * x)
}
pdlt_med <- function(med, x, y) {
  a0 <- qnorm(med[["rho00"]]); a1 <- qnorm(med[["rho10"]]) - a0; a2 <- qnorm(med[["rho01"]]) - a0
  pnorm(a0 + a1 * x + a2 * y + med[["a3"]] * x * y)
}

## small dense product A (n x p) %*% t(B) (B: K x p) by p outer products; avoids the threaded-BLAS start-up cost
## that dominated these small products (27 ms for 40 x 6 x 2000 with OpenBLAS-OpenMP)
mm_t <- function(A, B) {
  n <- nrow(A); K <- nrow(B)
  out <- matrix(A[, 1], n, K) * rep(B[, 1], each = n)
  for (j in 2:ncol(A)) out <- out + matrix(A[, j], n, K) * rep(B[, j], each = n)
  out
}

## ---------------- efficacy posterior ----------------
## parameterisation th = (b0, z1, z2, z3, b4, b5), b_j = qgamma(pnorm(z_j), 0.1, 0.1): z_j ~ N(0,1) a priori, so
## the heavy mass of the Gamma(0.1, 0.1) prior near 0 does not create a long tail for the importance proposal.
eff_design <- function(x, y) cbind(1, x, y, x * y, x^2, y^2)
zb <- function(z) qgamma(pnorm(z, log.p = TRUE), 0.1, 0.1, log.p = TRUE)
eff_b <- function(th) c(th[1], zb(th[2:4]), th[5:6])
eff_lpost <- function(th, Xd, e) {
  b <- eff_b(th)
  eta <- drop(Xd %*% b)
  sum(pnorm(eta, lower.tail = TRUE, log.p = TRUE)[e == 1]) + sum(pnorm(eta, lower.tail = FALSE, log.p = TRUE)[e == 0]) +
    sum(dnorm(th[c(1, 5, 6)], 0, 10, log = TRUE)) + sum(dnorm(th[2:4], log = TRUE))
}
eff_posterior <- function(obs, opts, start = NULL) {
  Xd <- eff_design(obs$dose, obs$dose2); e <- obs$y
  th0 <- if (is.null(start)) c(qnorm(if (length(e)) max(0.02, min(0.98, mean(e))) else 0.2), 0, 0, 0, 0, 0) else start
  f <- function(th) -eff_lpost(th, Xd, e)
  fit <- optim(th0, f, method = "BFGS", control = list(maxit = 300, reltol = 1e-10))
  H <- optimHess(fit$par, f)
  S <- tryCatch(solve(H), error = function(err) NULL)
  if (is.null(S) || any(!is.finite(S)) || any(eigen(S, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    ev <- eigen(H, symmetric = TRUE); ev$values <- pmax(ev$values, 1e-3)
    S <- ev$vectors %*% diag(1 / ev$values) %*% t(ev$vectors)
  }
  S <- (S + t(S)) / 2 * opts$eff_scale^2
  ## adaptive multiple importance sampling (deterministic-mixture weights over all proposals so far)
  ltarget <- function(u) {
    B <- cbind(u[, 1], zb(u[, 2]), zb(u[, 3]), zb(u[, 4]), u[, 5:6])
    eta <- mm_t(Xd, B)
    ll <- colSums(pnorm(eta * (2 * e - 1), log.p = TRUE))
    lp <- dnorm(u[, 1], 0, 10, log = TRUE) + dnorm(u[, 5], 0, 10, log = TRUE) + dnorm(u[, 6], 0, 10, log = TRUE) +
      rowSums(dnorm(u[, 2:4], log = TRUE))
    ll + lp
  }
  K <- opts$K_eff; J <- opts$eff_iter
  U <- NULL; LT <- NULL; props <- list(); mu <- fit$par; LQ <- NULL
  for (j in 1:J) {
    props[[j]] <- list(mu = mu, S = S)
    uj <- rmvt_fixed(K, mu, S, 5, opts$eff_seed + j)
    ## log proposal densities: old draws under the new proposal, new draws under all proposals
    if (j > 1) LQ <- cbind(LQ, dmvt_log(U, mu, S, 5))
    U <- rbind(U, uj); LT <- c(LT, ltarget(uj))
    LQ <- rbind(LQ, matrix(sapply(props, function(p) dmvt_log(uj, p$mu, p$S, 5)), nrow = K))
    lq <- LQ
    mx <- apply(lq, 1, max); lmix <- mx + log(rowMeans(exp(lq - mx)))
    lw <- LT - lmix; lw[!is.finite(lw)] <- -Inf
    w <- exp(lw - max(lw)); w <- w / sum(w)
    if (j < J) {
      mu <- colSums(U * w)
      Cm <- crossprod(sqrt(w) * (U - matrix(mu, nrow(U), 6, byrow = TRUE)))
      S <- (Cm + t(Cm)) / 2 * 1.2^2 + diag(1e-4, 6)
    }
  }
  r <- list(B = cbind(U[, 1], zb(U[, 2]), zb(U[, 3]), zb(U[, 4]), U[, 5:6]), w = w, ess = 1 / sum(w^2), mode = fit$par)
  keep <- which(r$w > 1e-10 * max(r$w)); r$B <- r$B[keep, , drop = FALSE]; r$w <- r$w[keep] / sum(r$w[keep])
  r$med <- apply(r$B, 2, function(v) wquantile(v, r$w, 0.5))
  r
}
peff_b <- function(b, x, y) pnorm(b[1] + b[2] * x + b[3] * y + b[4] * x * y + b[5] * x^2 + b[6] * y^2)

## P(piE(x, y) > theta_E | D) for each point (x, y)
post_prob_eff <- function(ep, x, y, thE) {
  eta <- mm_t(eff_design(x, y), ep$B)
  drop((eta > qnorm(thE)) %*% ep$w)
}

## ---------------- rule ----------------
ewoc2_clip <- function(d, d2, cfg) {
  ms <- cfg$max_safe
  if (is.numeric(ms) && length(ms) >= 1 && all(is.finite(ms))) {
    ms <- rep(ms, length.out = 2); d <- pmin(d, ms[1]); d2 <- pmin(d2, ms[2])
  }
  list(d = d, d2 = d2)
}

ewoc2_init <- function(cfg) {
  o <- cfg$ewoc2
  if (is.null(o)) o <- list()
  opts <- do.call(ewoc2_opts, o)
  if (opts$mode == "common") {
    if (is.null(o$theta_Z) && !is.null(cfg$tox_limit)) opts$theta_Z <- cfg$tox_limit
    if (is.null(o$start) && !is.null(cfg$start)) opts$start <- rep(cfg$start, length.out = 2)
    if (is.null(o$N1) && !is.null(cfg$N)) opts$N1 <- round(cfg$N / 2)
  }
  if (!is.null(cfg$seed) && is.null(o$seed)) opts$seed <- cfg$seed
  opts$N1 <- 2 * ceiling(opts$N1 / 2)
  list(opts = opts, X = numeric(0), Y = numeric(0), pending = NULL, tcache = NULL, eff_start = NULL,
       log = list(), n_decisions = 0)
}

## computes the next pair of stage I doses from the current toxicity posterior
ewoc2_pair <- function(state, post) {
  o <- state$opts; X <- state$X; Y <- state$Y; k <- length(X)    # k even: patients assigned so far
  if (k == 0) return(cbind(o$start, o$start))
  al <- ewoc2_alpha(k / 2, o)
  ## the next dose of one drug for the patient after patient i, with the other drug kept at the dose of patient i
  move_x <- function(i) c(ewoc_q(mtd_x_given_y(post, Y[i], o$theta_Z), post$w, o$lbx, al, X[i], o$delta1), Y[i])
  move_y <- function(i) c(X[i], ewoc_q(mtd_y_given_x(post, X[i], o$theta_Z), post$w, o$lby, al, Y[i], o$delta1))
  if (k == 2) return(rbind(move_y(2), move_x(1)))
  if (X[k - 1] == X[k - 3]) rbind(move_x(k - 1), move_y(k)) else rbind(move_y(k - 1), move_x(k))
}

ewoc2_stage2_draw <- function(state, obs, n_next) {
  o <- state$opts
  tp <- tox_posterior(obs, o, state$tcache); state$tcache <- tp$cache
  med <- tox_medians(tp$post)
  ep <- eff_posterior(obs, o, state$eff_start); state$eff_start <- ep$mode
  ycl <- function(x) pmin(pmax(mtd_curve(med, o$theta_Z, x), 0), 1)
  tf <- function(x) peff_b(ep$med, x, ycl(x))
  cc <- max(tf(o$x_grid))
  xs <- with_private_seed((o$seed * 7919 + length(state$X)) %% 2147483647, {
    ## rejection sampling as in trial_simulation.R L214-L226, vectorised in batches of proposals
    acc <- numeric(0); tries <- 0
    while (length(acc) < n_next && tries < 1e6) {
      sx <- runif(500); U <- runif(500); tries <- tries + 500
      acc <- c(acc, sx[U <= tf(sx) / cc])
    }
    if (length(acc) < n_next) acc <- c(acc, runif(n_next - length(acc)))
    acc[seq_len(n_next)]
  })
  ## stopping quantities as in the authors' code (reported only)
  ndlt <- sum(obs$tox); nn <- nrow(obs)
  state$log[[length(state$log) + 1]] <- list(n_obs = nn, ess_tox = tp$post$ess, ess_eff = ep$ess, med_tox = med,
    med_eff = ep$med, p_safety2 = pbeta(o$theta_Z + 0.1, 0.5 + ndlt, 0.5 + nn - ndlt, lower.tail = FALSE))
  list(d = xs, d2 = ycl(xs), state = state)
}

ewoc2_next_dose <- function(obs, state, n_next, cfg) {
  o <- state$opts
  if (is.null(obs)) obs <- data.frame(id = integer(0), dose = numeric(0), dose2 = numeric(0), y = integer(0), tox = integer(0))
  out_d <- numeric(0); out_d2 <- numeric(0)
  post <- NULL
  while (length(out_d) < n_next) {
    k <- length(state$X)
    if (!is.null(state$pending)) {
      nd <- state$pending; state$pending <- NULL
    } else if (k < o$N1) {
      if (is.null(post) && k > 0) {
        tp <- tox_posterior(obs, o, state$tcache); state$tcache <- tp$cache; post <- tp$post
        state$log[[length(state$log) + 1]] <- list(n_obs = nrow(obs), ess_tox = post$ess, adapted = post$adapted,
          p_safety1 = sum(post$w[pnorm(post$a0) > o$theta_Z + 0.1]))
      }
      pr <- ewoc2_pair(state, post)
      nd <- pr[1, ]; state$pending <- pr[2, ]
    } else {
      need <- n_next - length(out_d)
      s2 <- ewoc2_stage2_draw(state, obs, need); state <- s2$state
      state$X <- c(state$X, s2$d); state$Y <- c(state$Y, s2$d2)
      out_d <- c(out_d, s2$d); out_d2 <- c(out_d2, s2$d2)
      next
    }
    state$X <- c(state$X, nd[1]); state$Y <- c(state$Y, nd[2])
    out_d <- c(out_d, nd[1]); out_d2 <- c(out_d2, nd[2])
  }
  state$n_decisions <- state$n_decisions + 1
  cl <- ewoc2_clip(out_d, out_d2, cfg)
  list(dose = cl$d, dose2 = cl$d2, state = state)
}

## paper's rule (6): argmax over the plug-in curve of P(piE > theta_E | D)
ewoc2_recommend_paper <- function(obs, state) {
  o <- state$opts
  tp <- tox_posterior(obs, o, state$tcache); med <- tox_medians(tp$post)
  ep <- eff_posterior(obs, o, state$eff_start)
  xg <- o$x_grid; yg <- mtd_curve(med, o$theta_Z, xg)
  ycl <- pmin(pmax(yg, 0), 1)
  pp <- post_prob_eff(ep, xg, ycl, o$theta_E)               # authors: computed with clipped y, max over all x
  ok <- yg >= 0 & yg <= 1
  i <- if (any(ok)) which(ok)[which.max(pp[ok])] else NA
  list(dose = if (is.na(i)) NA else xg[i], dose2 = if (is.na(i)) NA else yg[i], max_pp = max(pp),
       med_tox = med, med_eff = ep$med, ess_tox = tp$post$ess, ess_eff = ep$ess)
}

ewoc2_recommend <- function(obs, state, cfg) {
  o <- state$opts
  pap <- ewoc2_recommend_paper(obs, state)
  state$paper <- pap
  if (o$mode == "paper") return(list(dose = pap$dose, dose2 = pap$dose2, state = state))
  g <- if (!is.null(cfg$grid)) cfg$grid else seq(0, 1, by = 0.05)
  G <- expand.grid(x = g, y = g)
  pe <- if (identical(o$rec_stat, "mean")) {
    ep <- eff_posterior(obs, o, state$eff_start)
    drop(pnorm(mm_t(eff_design(G$x, G$y), ep$B)) %*% ep$w)
  } else peff_b(pap$med_eff, G$x, G$y)
  pt <- pdlt_med(pap$med_tox, G$x, G$y)
  ok <- pe >= cfg$p_goal & pt <= o$theta_Z
  if (!any(ok)) return(list(dose = NA, dose2 = NA, state = state))
  cost <- o$cost[1] * G$x + o$cost[2] * G$y
  i <- which(ok)[order(cost[ok], -pe[ok])[1]]
  list(dose = G$x[i], dose2 = G$y[i], state = state)
}

rule_A_ewoc2 <- list(
  name = "ewoc2", when = "cohort", two_drug = TRUE,
  cohort_size = function(state, cfg) if (length(state$X) < state$opts$N1) state$opts$m1 else state$opts$m2,
  init = ewoc2_init, next_dose = ewoc2_next_dose, recommend = ewoc2_recommend,
  recommend_paper = ewoc2_recommend_paper)
