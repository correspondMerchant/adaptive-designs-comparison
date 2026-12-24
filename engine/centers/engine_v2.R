# engine_v2.R -- Set B V2 trial engine.
# run_trial_v2(rule, truth, cfg, seed) simulates one trial:
#  * Centers: cfg$n_int intervention + cfg$n_ctl control centers over cfg$n_stages stages; main 24 + 8 over 3,
#    large 48 + 16. Intervention centers split equally over stages (truth$stage1_frac: stage 1 gets that share,
#    the rest split equally); control centers in EVERY stage, split in proportion to the intervention centers
#    by largest remainder (at least 1 per stage). Main design: 8 + 3, 8 + 3, 8 + 2 (1 in 4 overall).
#  * Cluster size (enrolled) n_j = max(5, round(Gamma(shape 1/CV^2, scale mean CV^2))), mean 100, CV 0.6.
#    Dropout: each enrolled patient's outcome is missing with probability 0.10 (column n = observed patients).
#  * z_j drawn from the 36 BetterBirth site values; u_j ~ N(0, sd_u^2); drift truth$drift_total * (k-1)/(K-1)
#    in stage k for every center (control centers included).
#  * Delivered levels: BS9 (truth$fidelity) a_r = x_r * U_r, U_r ~ U(0.6, 0.9) per center and component (not
#    clamped to the lower bound: the center delivers less than assigned). Otherwise as V1: a_r = clamp(x_r +
#    sd_r * e_r, bounds), sd = 10% of each range = (0.4 days, 3.9 visits).
#  * The rule is called once per stage: next_packages(obs, state, n_int_in_stage, cfg), cfg$next_z = z of the
#    next intervention centers, cfg$stage_now = k. obs columns: centre, stage, arm ("int"/"ctl"), x1, x2
#    (DELIVERED; 0 for controls), rec1, rec2 (ASSIGNED), n (observed patients), n_enrolled, y, z, observed (TRUE).
#  * Common random numbers: the skeleton (z, u, n, delivery noise, fidelity factors, patient uniforms for outcome
#    and dropout) is drawn from set.seed(seed) before any rule call; the rule's own randomness uses seed + 7919.
#  * END-OF-TRIAL ANALYSIS (trial engine): logistic y ~ int + factor(stage) + z over all centers
#    (z = the center's birth volume, a pre-specified center covariate; cfg$test_adjust_z = FALSE drops it), CR2
#    (Bell-McCaffrey) cluster-robust variance by center with a Satterthwaite t (clubSandwich), ONE-SIDED p for
#    int > ctl. Go = (p_1s < cfg$alpha_1s = 0.025) AND the rule recommends a package. Without z the test was
#    liberal under BS0 (0.031-0.047; diag_test_v2.R, diag_test2_v2.R): the skewed center covariate (one
#    BetterBirth site has 7.5 vs mean 1.75) makes the t statistic skewed with 8-16 control centers. The
#    unadjusted test is still computed (test_sig_noz).
#  * Estimated p at the recommended package: logistic y ~ x1 + x2 + z + factor(stage) (delivered levels, controls
#    at 0) at z_bar and stage 1 (the truth's calendar reference), Wald 95% CI on the logit scale with CR2 variance.
#  * Scoring (truth on the V2 scale, truth_v2.R): no-go; go-correct = go AND p_true(rec) in [p_goal, p_goal +
#    0.05] AND cost(rec) <= 1.10 x true cheapest cost; go-too-costly = go AND p_true(rec) >= p_goal AND not
#    correct; go-short = go AND p_true(rec) < p_goal; false go = go in a scenario where no package reaches the goal
#    (BS0, BS7, BSc0); cost ratio = cost(rec) / true cheapest (go trials, reachable scenarios).
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
suppressMessages({ library(sandwich); library(clubSandwich) })
if (!exists("scenarios_B_v2")) source("engine/centers/truth_v2.R")

default_cfg_B_v2 <- function(...) {
  cfg <- list(lower = B_LOWER, upper = B_UPPER, cost = B_COST, p_goal = P_GOAL, p_window = 0.05, cost_tol = 0.10,
              n_stages = 3, n_int = 24, n_ctl = 8, n_mean = 100, n_cv = 0.6, n_min = 5, dropout = 0.10,
              start = c(3, 5), deliv_sd = c(0.4, 3.9), fid_range = FID_RANGE, alpha_1s = 0.025,
              z_bar = Z_BAR, grid_step = c(0.1, 1), test_adjust_z = TRUE, tune = list())
  mod <- list(...)
  cfg[names(mod)] <- mod
  cfg
}

clamp <- function(v, lo, hi) pmin(pmax(v, lo), hi)
pkg_cost <- function(x, cfg) sum(cfg$cost * x)

lr_split <- function(total, w) {        # largest remainder split of an integer total in proportion to w
  q <- total * w / sum(w); m <- floor(q)
  r <- total - sum(m)
  if (r > 0) m[order(-(q - m), seq_along(q))[seq_len(r)]] <- m[order(-(q - m), seq_along(q))[seq_len(r)]] + 1
  m
}

stage_layout <- function(cfg, stage1_frac = NA) {
  K <- cfg$n_stages
  int <- if (!is.na(stage1_frac)) {
    s1 <- round(cfg$n_int * stage1_frac); c(s1, lr_split(cfg$n_int - s1, rep(1, K - 1)))
  } else lr_split(cfg$n_int, rep(1, K))
  ctl <- lr_split(cfg$n_ctl, int)
  while (any(ctl == 0) && cfg$n_ctl >= K) { i <- which.max(ctl); ctl[i] <- ctl[i] - 1; ctl[which(ctl == 0)[1]] <- 1 }
  list(int = int, ctl = ctl)
}

draw_skeleton_v2 <- function(truth, cfg, seed) {
  set.seed(seed)
  L <- stage_layout(cfg, truth$stage1_frac); K <- cfg$n_stages
  stage <- c(rep(seq_len(K), L$int), rep(seq_len(K), L$ctl))
  arm <- c(rep("int", sum(L$int)), rep("ctl", sum(L$ctl)))
  J <- length(stage)
  shp <- 1 / cfg$n_cv^2
  sk <- data.frame(centre = seq_len(J), stage = stage, arm = arm,
                   z = sample(truth$z_pool, J, replace = TRUE),
                   u = rnorm(J, 0, truth$sd_u),
                   n = pmax(cfg$n_min, round(rgamma(J, shape = shp, scale = cfg$n_mean / shp))),
                   e1 = rnorm(J), e2 = rnorm(J),
                   f1 = runif(J, cfg$fid_range[1], cfg$fid_range[2]),
                   f2 = runif(J, cfg$fid_range[1], cfg$fid_range[2]), stringsAsFactors = FALSE)
  sk$uy <- lapply(sk$n, runif)
  sk$ud <- lapply(sk$n, runif)
  sk
}

draw_y <- function(sk, idx, p, dropout) {
  t(vapply(seq_along(idx), function(m) {
    keep <- sk$ud[[idx[m]]] >= dropout
    c(sum(keep), sum(keep & sk$uy[[idx[m]]] < p[m]))
  }, c(0, 0)))
}

# ---- shared fits (also used by the fixed rules) ----
fit_pkg_v2 <- function(obs, period = TRUE) {
  d <- obs; d$stage_f <- factor(d$stage)
  per <- period && nlevels(d$stage_f) > 1
  fo <- if (per) cbind(y, n - y) ~ x1 + x2 + z + stage_f else cbind(y, n - y) ~ x1 + x2 + z
  f <- suppressWarnings(glm(fo, family = binomial, data = d))
  if (!f$converged || any(abs(coef(f)) > 50, na.rm = TRUE)) {
    st <- c(qlogis(clamp(sum(d$y) / sum(d$n), 0.01, 0.99)), rep(0, length(coef(f)) - 1))
    f <- suppressWarnings(glm(fo, family = binomial, data = d, start = st, control = glm.control(maxit = 100)))
  }
  f$fit_ok <- f$converged && all(is.finite(coef(f))) && all(abs(coef(f)) <= 50)
  f$dat <- d
  f
}

# linear predictor at package(s) X (matrix n x 2), z = z_bar, stage 1
eta_at <- function(b, X, z) b[["(Intercept)"]] + b[["x1"]] * X[, 1] + b[["x2"]] * X[, 2] + b[["z"]] * z

cheapest_fit_v2 <- function(f, cfg, step = cfg$grid_step) {
  b <- coef(f)
  if (!isTRUE(f$fit_ok) || any(!is.finite(b[c("(Intercept)", "x1", "x2", "z")]))) return(c(NA_real_, NA_real_))
  G <- as.matrix(expand.grid(x1 = seq(cfg$lower[1], cfg$upper[1], by = step[1]),
                             x2 = seq(cfg$lower[2], cfg$upper[2], by = step[2])))
  ok <- eta_at(b, G, cfg$z_bar) >= qlogis(cfg$p_goal)
  if (!any(ok)) return(c(NA_real_, NA_real_))
  cc <- as.vector(G %*% cfg$cost); cc[!ok] <- Inf
  G[which.min(cc), ]
}

p_at_v2 <- function(f, x, cfg) plogis(eta_at(coef(f), matrix(x, 1), cfg$z_bar))

# ---- end-of-trial analysis ----
end_analysis_v2 <- function(obs, cfg, rec) {
  out <- list(est_ivc = NA_real_, se_ivc = NA_real_, df_ivc = NA_real_, p_ivc_1s = NA_real_, p_ivc_1s_noz = NA_real_,
              p_hat = NA_real_, p_lo = NA_real_, p_hi = NA_real_, fit_ok = NA)
  d <- obs; d$int <- as.numeric(d$arm == "int"); d$stage_f <- factor(d$stage)
  st <- nlevels(d$stage_f) > 1
  one_sided_cr2 <- function(fo) {
    fa <- suppressWarnings(glm(fo, family = binomial, data = d))
    ct <- tryCatch(coef_test(fa, vcov = vcovCR(fa, cluster = d$centre, type = "CR2"), test = "Satterthwaite"),
                   error = function(e) NULL)
    if (is.null(ct)) return(NULL)
    k <- which(ct$Coef == "int")
    list(b = ct$beta[k], se = ct$SE[k], df = ct$df_Satt[k], p = pt(ct$beta[k] / ct$SE[k], ct$df_Satt[k], lower.tail = FALSE))
  }
  fo_z <- if (st) cbind(y, n - y) ~ int + stage_f + z else cbind(y, n - y) ~ int + z
  fo_0 <- if (st) cbind(y, n - y) ~ int + stage_f else cbind(y, n - y) ~ int
  r <- if (isTRUE(cfg$test_adjust_z)) one_sided_cr2(fo_z) else one_sided_cr2(fo_0)
  if (!is.null(r)) { out$est_ivc <- r$b; out$se_ivc <- r$se; out$df_ivc <- r$df; out$p_ivc_1s <- r$p }
  if (isTRUE(cfg$test_adjust_z)) { r0 <- one_sided_cr2(fo_0); if (!is.null(r0)) out$p_ivc_1s_noz <- r0$p }
  else out$p_ivc_1s_noz <- out$p_ivc_1s
  if (!any(is.na(rec))) {
    f <- fit_pkg_v2(obs, period = TRUE)
    out$fit_ok <- f$fit_ok
    if (f$fit_ok) {
      b <- coef(f)
      v <- numeric(length(b)); names(v) <- names(b)
      v[c("(Intercept)", "x1", "x2", "z")] <- c(1, rec[1], rec[2], cfg$z_bar)
      Vc <- tryCatch(as.matrix(vcovCR(f, cluster = f$dat$centre, type = "CR2")), error = function(e) vcov(f))
      eta <- sum(v * b); se <- sqrt(as.numeric(t(v) %*% Vc %*% v))
      out$p_hat <- plogis(eta); out$p_lo <- plogis(eta - 1.96 * se); out$p_hi <- plogis(eta + 1.96 * se)
    }
  }
  out
}

score_trial_v2 <- function(go, rec, truth, cfg) {
  p_t <- if (is.na(rec[1])) NA_real_ else truth$p_true(rec[1], rec[2])
  cr <- if (is.na(rec[1]) || !truth$reachable) NA_real_ else pkg_cost(rec, cfg) / truth$opt_cost
  short <- go && !is.na(p_t) && p_t < truth$p_goal
  correct <- go && truth$reachable && !is.na(p_t) && p_t >= truth$p_goal && p_t <= truth$p_goal + cfg$p_window &&
    cr <= 1 + cfg$cost_tol
  costly <- go && !is.na(p_t) && p_t >= truth$p_goal && !correct
  list(p_true_rec = p_t, cost_ratio = cr, nogo = !go, go = go, go_correct = correct, go_costly = costly,
       go_short = short, false_go = go && !truth$reachable,
       right_decision = if (truth$reachable) correct else !go)
}

run_trial_v2 <- function(rule, truth, cfg, seed) {
  if (!is.null(truth$start)) cfg$start <- truth$start
  # V2.3: a rule may declare its stage-1 share of intervention centers (rarlisted); a scenario
  # with its own stage-1 share (BS6) keeps the scenario's
  if (!is.null(rule$stage1_frac) && (is.null(truth$stage1_frac) || is.na(truth$stage1_frac)))
    truth$stage1_frac <- rule$stage1_frac
  sk <- draw_skeleton_v2(truth, cfg, seed)
  set.seed(seed + 7919)
  K <- cfg$n_stages
  state <- rule$init(cfg)
  obs <- data.frame(centre = integer(0), stage = integer(0), arm = character(0), x1 = numeric(0),
                    x2 = numeric(0), rec1 = numeric(0), rec2 = numeric(0), n = integer(0),
                    n_enrolled = integer(0), y = integer(0), z = numeric(0), observed = logical(0),
                    stringsAsFactors = FALSE)
  t_dec <- 0
  p_centre <- rep(NA_real_, nrow(sk))
  for (k in seq_len(K)) {
    ii <- which(sk$stage == k & sk$arm == "int"); jj <- which(sk$stage == k & sk$arm == "ctl")
    cfg$next_z <- sk$z[ii]; cfg$stage_now <- k
    t0 <- proc.time()[["elapsed"]]
    res <- rule$next_packages(obs, state, length(ii), cfg)
    t_dec <- t_dec + proc.time()[["elapsed"]] - t0
    state <- res$state
    X <- matrix(res$x, ncol = 2)
    X[, 1] <- clamp(X[, 1], cfg$lower[1], cfg$upper[1]); X[, 2] <- clamp(X[, 2], cfg$lower[2], cfg$upper[2])
    if (isTRUE(truth$fidelity)) { a1 <- X[, 1] * sk$f1[ii]; a2 <- X[, 2] * sk$f2[ii] }
    else {
      a1 <- clamp(X[, 1] + cfg$deliv_sd[1] * sk$e1[ii], cfg$lower[1], cfg$upper[1])
      a2 <- clamp(X[, 2] + cfg$deliv_sd[2] * sk$e2[ii], cfg$lower[2], cfg$upper[2])
    }
    frac <- if (K > 1) (k - 1) / (K - 1) else 0
    p <- plogis(truth$eta(a1, a2, sk$z[ii], frac) + sk$u[ii]); p_centre[ii] <- p
    Y <- draw_y(sk, ii, p, cfg$dropout)
    new <- data.frame(centre = sk$centre[ii], stage = k, arm = "int", x1 = a1, x2 = a2, rec1 = X[, 1],
                      rec2 = X[, 2], n = Y[, 1], n_enrolled = sk$n[ii], y = Y[, 2], z = sk$z[ii],
                      observed = TRUE, stringsAsFactors = FALSE)
    if (length(jj)) {
      pc <- plogis(truth$eta(0, 0, sk$z[jj], frac) + sk$u[jj]); p_centre[jj] <- pc
      Yc <- draw_y(sk, jj, pc, cfg$dropout)
      new <- rbind(new, data.frame(centre = sk$centre[jj], stage = k, arm = "ctl", x1 = 0, x2 = 0, rec1 = 0,
                                   rec2 = 0, n = Yc[, 1], n_enrolled = sk$n[jj], y = Yc[, 2], z = sk$z[jj],
                                   observed = TRUE, stringsAsFactors = FALSE))
    }
    obs <- rbind(obs, new)
  }
  t0 <- proc.time()[["elapsed"]]
  rr <- rule$recommend(obs, state, cfg)
  t_dec <- t_dec + proc.time()[["elapsed"]] - t0
  rec <- if (is.null(rr$x) || any(is.na(rr$x))) c(NA_real_, NA_real_) else as.numeric(rr$x)[1:2]
  ea <- end_analysis_v2(obs, cfg, rec)
  test_sig <- isTRUE(ea$p_ivc_1s < cfg$alpha_1s)
  go <- test_sig && !is.na(rec[1])
  sc <- score_trial_v2(go, rec, truth, cfg)
  I <- obs$arm == "int"; fin <- I & obs$stage == K
  pt_rec <- sc$p_true_rec
  c(list(rec1 = rec[1], rec2 = rec[2], rec_na = is.na(rec[1]), test_sig = test_sig, p_ivc_1s = ea$p_ivc_1s,
         test_sig_noz = isTRUE(ea$p_ivc_1s_noz < cfg$alpha_1s), est_ivc = ea$est_ivc, df_ivc = ea$df_ivc),
    sc,
    list(cost_rec = if (is.na(rec[1])) NA_real_ else pkg_cost(rec, cfg),
         final_obs = sum(obs$y[fin]) / sum(obs$n[fin]),
         final_true = sum(p_centre[sk$stage == K & sk$arm == "int"] * obs$n[fin]) / sum(obs$n[fin]),
         p_hat = ea$p_hat, bias_p = if (go) ea$p_hat - pt_rec else NA_real_,
         cover_p = if (go && !is.na(ea$p_hat)) (ea$p_lo <= pt_rec & pt_rec <= ea$p_hi) else NA,
         bias_p_rec = ea$p_hat - pt_rec,
         cover_p_rec = if (is.na(ea$p_hat)) NA else (ea$p_lo <= pt_rec & pt_rec <= ea$p_hi),
         fit_ok = ea$fit_ok,
         n_obs_total = sum(obs$n), n_enrolled_total = sum(obs$n_enrolled),
         mean_cost_given = mean(cfg$cost[1] * obs$rec1[I] + cfg$cost[2] * obs$rec2[I]),
         n_packages = nrow(unique(round(obs[I, c("rec1", "rec2")], 6))),
         n_meetings = K - 1, t_decision = t_dec, seed = seed,
         rule_info = if (is.null(rr$info)) NA_character_ else as.character(rr$info)[1]))   # V2.3: optional rule note
}
