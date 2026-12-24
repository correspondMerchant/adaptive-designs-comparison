# lago_test.R -- common END-OF-TRIAL LAGO analysis for every Set B rule.
#
# Source: [B] Nevo, Lok, Spiegelman (2021), Annals of Statistics, doi 10.1214/20-aos1978, section 2.3.
#   * Pooled logistic fit of all stages and arms (2.3): logit p = b0 + b1 x1 + b2 x2 + bz z,
#     control centers at x = (0, 0). Model-based variance vcov(glm); option
#     vcov = "cluster" gives the CR0 cluster-robust sandwich by center (sandwich::vcovCL, type HC0),
#     which the Set B trial engine may need when the truth has an ICC (not part of [B], whose model has no
#     center effect).
#   * (i) Wald test of H0: b1 = b2 = 0, 2 df; plus the score (Rao) test of the same H0 from the
#     fit without the components (model-based only; with vcov = "cluster" the Wald test is the one
#     to use).
#   * (ii) 1-df test intervention vs control pooled over stages: two-sample z with unpooled variance,
#     reject when |Z| > 1.96. With vcov = "cluster" the per-arm variance is
#     replaced by the between-center variance of center proportions weighted by size (ratio estimator).
#   * Per-component 95% Wald CIs.
#   * Estimated optimum on the pooled fit by the greedy linear-cost optimizer
#     (continuous) and on the confidence-set grid (cheapest grid point with p_hat >= p_goal).
#   * Confidence set for x_opt on a grid: CS = {x: p_goal in expit(eta_hat(x) +- 1.96 se(x))};
#     Scheffe band check with sqrt(qchisq(.95, p)) reported at x_opt.
#   * Estimated p at a given package (the rule's recommendation) with its 95% CI on the logit scale.
#
# Call: lago_end_test(obs, cfg, rec_x = NULL, z_ref = NULL, vcov = "model", grid_step = NULL,
#                     want_set = TRUE, x_true = NULL)
#   x_true (optional): the true optimum; set_covers_true = (x_true in the confidence set).
#   obs: Set B obs data.frame(centre, stage, x1, x2, n, y, arm, z); cfg: Set B cfg.
#   Returns a list of scalars (flat, so the trial engine can rbind it) plus $set (logical grid membership).
# Grid default: x1 from lower to upper by 0.5 and x2 by 1 (for BetterBirth bounds this is the 9 x 40
# = 360-point grid of); else 20 steps per component.


lago_end_test <- function(obs, cfg, rec_x = NULL, z_ref = NULL, vcov = c("model", "cluster"),
                          grid_step = NULL, want_set = TRUE, alpha = 0.05, x_true = NULL) {
  vcov <- match.arg(vcov)
  ctl <- obs$arm == "ctl"
  d <- data.frame(centre = obs$centre, y = obs$y, n = obs$n,
                  x1 = ifelse(ctl, 0, obs$x1), x2 = ifelse(ctl, 0, obs$x2),
                  z = if (is.null(obs$z)) 0 else obs$z, ctl = ctl)
  use_z <- isTRUE(stats::sd(d$z) > 1e-10)
  if (is.null(z_ref)) z_ref <- if (!is.null(cfg$z_ref)) cfg$z_ref else mean(d$z)
  f1 <- if (use_z) cbind(y, n - y) ~ x1 + x2 + z else cbind(y, n - y) ~ x1 + x2
  f0 <- if (use_z) cbind(y, n - y) ~ z else cbind(y, n - y) ~ 1
  fit <- suppressWarnings(stats::glm(f1, family = stats::binomial(), data = d))
  b <- stats::coef(fit)
  V <- if (vcov == "model") stats::vcov(fit) else
    sandwich::vcovCL(fit, cluster = d$centre, type = "HC0", cadjust = FALSE)
  ok <- fit$converged && all(is.finite(b)) && all(is.finite(V))
  zc <- stats::qnorm(1 - alpha / 2)
  # (i) Wald 2 df
  ix <- c("x1", "x2")
  bw <- b[ix]; Vw <- V[ix, ix]
  wald <- tryCatch(as.numeric(t(bw) %*% solve(Vw, bw)), error = function(e) NA_real_)
  p_wald <- stats::pchisq(wald, 2, lower.tail = FALSE)
  # score test (model-based)
  fit0 <- suppressWarnings(stats::glm(f0, family = stats::binomial(), data = d))
  sc <- tryCatch(stats::anova(fit0, fit, test = "Rao"), error = function(e) NULL)
  score <- if (is.null(sc)) NA_real_ else sc$Rao[2]
  p_score <- if (is.null(sc)) NA_real_ else sc[["Pr(>Chi)"]][2]
  # (ii) 1 df intervention vs control
  N1 <- sum(d$n[!ctl]); N0 <- sum(d$n[ctl])
  if (N0 > 0 && N1 > 0) {
    p1 <- sum(d$y[!ctl]) / N1; p0 <- sum(d$y[ctl]) / N0
    if (vcov == "model") {
      se <- sqrt(p1 * (1 - p1) / N1 + p0 * (1 - p0) / N0)
    } else {
      rv <- function(k, p) { m <- d$n[k]; r <- d$y[k] - p * m; J <- sum(k)
        if (J < 2) return(NA_real_); J / (J - 1) * sum(r^2) / sum(m)^2 }
      se <- sqrt(rv(!ctl, p1) + rv(ctl, p0))
    }
    z1 <- (p1 - p0) / se; p_1df <- 2 * stats::pnorm(-abs(z1))
  } else { p1 <- p0 <- z1 <- p_1df <- NA_real_ }
  # per-component CIs
  se_b <- sqrt(diag(V))[ix]
  # optimum (continuous greedy) and grid
  lo <- cfg$lower; up <- cfg$upper; cost <- cfg$cost; goal <- cfg$p_goal
  eta0 <- b[1] + (if (use_z) b["z"] * z_ref else 0)
  x <- lo; tgt <- log(goal / (1 - goal)); eta <- eta0 + sum(bw * x)
  for (r in order(-(bw / cost))) { if (eta >= tgt) break; if (bw[r] <= 0) next
    x[r] <- min(up[r], lo[r] + (tgt - eta) / bw[r]); eta <- eta0 + sum(bw * x) }
  reach <- eta >= tgt - 1e-9
  if (is.null(grid_step)) grid_step <- if (isTRUE(all.equal(c(lo, up), c(1, 1, 5, 40)))) c(0.5, 1) else (up - lo) / 20
  g <- expand.grid(x1 = seq(lo[1], up[1], by = grid_step[1]), x2 = seq(lo[2], up[2], by = grid_step[2]))
  Xg <- cbind(1, g$x1, g$x2, if (use_z) z_ref)
  etag <- as.numeric(Xg %*% b); seg <- sqrt(rowSums((Xg %*% V) * Xg))
  pg <- stats::plogis(etag); cg <- g$x1 * cost[1] + g$x2 * cost[2]
  inset <- (stats::plogis(etag - zc * seg) <= goal) & (stats::plogis(etag + zc * seg) >= goal)
  okg <- which(pg >= goal)
  ig <- if (length(okg)) okg[which.min(cg[okg])] else NA
  # estimate at a given package
  pr <- function(xx) { if (is.null(xx) || any(is.na(xx))) return(c(NA, NA, NA))
    v <- c(1, xx, if (use_z) z_ref); e <- sum(v * b); s <- sqrt(sum((v %*% V) * v))
    stats::plogis(c(e, e - zc * s, e + zc * s)) }
  prec <- pr(rec_x)
  # set coverage of the TRUE optimum (SetCP95 of [B] Table 3): x_true in CS <=> p_goal in CI(x_true)
  ptr <- pr(x_true)
  set_cov <- if (is.null(x_true) || any(is.na(x_true)) || !reach) NA else (ptr[2] <= goal && ptr[3] >= goal)
  set_all <- if (is.null(x_true) || any(is.na(x_true))) NA else (ptr[2] <= goal && ptr[3] >= goal)   # also when no package reaches the goal
  sch <- sqrt(stats::qchisq(1 - alpha, length(b)))
  band <- if (reach) { v <- c(1, x, if (use_z) z_ref); s <- sqrt(sum((v %*% V) * v))
    stats::plogis(sum(v * b) + c(-1, 1) * sch * s) } else c(NA, NA)
  out <- list(ok = ok, vcov = vcov,
       b0 = unname(b[1]), b1 = unname(bw[1]), b2 = unname(bw[2]), bz = if (use_z) unname(b["z"]) else NA,
       se_b1 = unname(se_b[1]), se_b2 = unname(se_b[2]),
       wald2 = wald, p_wald2 = p_wald, score2 = score, p_score2 = p_score,
       p_int = p1, p_ctl = p0, z_1df = z1, p_1df = p_1df,
       xopt1 = if (reach) unname(x[1]) else NA, xopt2 = if (reach) unname(x[2]) else NA,
       xopt_cost = if (reach) sum(x * cost) else NA,
       gopt1 = if (is.na(ig)) NA else g$x1[ig], gopt2 = if (is.na(ig)) NA else g$x2[ig],
       gopt_cost = if (is.na(ig)) NA else cg[ig],
       set_n = if (reach) sum(inset) else NA, grid_n = nrow(g), set_covers_true = set_cov, set_covers_true_all = set_all,
       band_lo = band[1], band_hi = band[2],
       p_rec = prec[1], p_rec_lo = prec[2], p_rec_hi = prec[3])
  if (want_set) attr(out, "set") <- if (reach) inset else rep(NA, nrow(g))
  attr(out, "grid") <- g
  out
}
