# setB_stats_v3.R -- Set B (centers) rule objects for V3.
# The V2.3 objects (engine/centers/rules_fixed_v2.R, designs/base/lago_v2.R, designs/base/rarlisted_v2.R and
# rule_B_rarlisted_start in engine/centers/lib_v2_1.R) are used UNCHANGED for allocation (init, next_packages). No
# V2 file is edited. This file makes a copy of each object and adds one function, v3_stats(obs, state, cfg), that
# returns what is needed to re-apply the object's FINAL SELECTION RULE for any value of its final selection
# cut-off c, without rerunning the trial:
#   B1  rule_B_fixed      c = margin m in [0, 0.30]: select the start package iff its fitted p >= p_goal + m
#                         (fit y ~ int + z (+ stage), as recommend). stats: ph = fitted p at the start (NA if the
#                         fit failed).
#   B2  rule_B_factorial  c = margin m in [0, 0.30]: cheapest package on the 0.1-day x 1-visit grid with fitted
#   B2m rule_B_most       p >= p_goal + m (final pooled package fit, delivered levels, stage factor; as
#                         rec_cheapest). stats: the RECORD packages of the grid in cost order (packages whose
#                         fitted logit is above that of every cheaper package): the selection at m is the first
#                         record with logit >= qlogis(min(0.999, p_goal + m)). The stage-1 margin of B2m (which
#                         package is rolled out after the 2x2 stage) is a LEARNING constant (cfg$tune$margin).
#   B3, B3-2, B3t (LAGO)  c = rec_conf in [0.5, 0.99999]: the cheapest package on the greedy path whose Wald bound
#                         eta - qnorm(rec_conf) se reaches logit(p_goal) (as recommend in lago_v2.R; rec_conf
#                         <= 0.5 = the paper's point-estimate rule). Options of the same final rule that need no
#                         rerun (they do not change next_packages): vcov {model, robust}; B3t also ref1 {FALSE,
#                         TRUE} (stage-1 period reference). stats per option: the greedy-path candidates that are
#                         records in (eta - logit(goal) + 1e-9) / se, with eta, se and the package.
#   B5, B5s (listed) c = q in [0.5, 0.99999]: cheapest listed package with observed centers and
#                         P(p >= p_goal | data) >= q (Beta(1, 1) priors, rarlisted_v2.R rec_rule "prob"). The paper's
#                         posterior-mean rule is kept for the reproduction check. stats: successes and observed
#                         patients per listed package.
if (!exists("rule_B_rarlisted_start")) source("engine/centers/lib_v2_1.R")
`%||%` <- function(a, b) if (is.null(a)) b else a

v3_records <- function(v) {          # positions (in the given order) of values above every earlier value
  if (!length(v)) return(integer(0))
  v[is.nan(v)] <- Inf
  pm <- c(-Inf, cummax(v)[-length(v)])
  which(v > pm)
}

v3_stats_B1 <- function(obs, state, cfg) {
  d <- obs; d$int <- as.numeric(d$arm == "int"); d$stage_f <- factor(d$stage)
  fo <- if (nlevels(d$stage_f) > 1) cbind(y, n - y) ~ int + z + stage_f else cbind(y, n - y) ~ int + z
  f <- suppressWarnings(glm(fo, family = binomial, data = d))
  b <- coef(f)
  ph <- if (!f$converged || any(!is.finite(b[c("(Intercept)", "int", "z")]))) NA_real_ else
    plogis(b[["(Intercept)"]] + b[["int"]] + b[["z"]] * cfg$z_bar)
  list(ph = ph, x = cfg$start)
}

.V3G <- NULL
v3_grid <- function(cfg) {
  G <- as.matrix(expand.grid(x1 = seq(cfg$lower[1], cfg$upper[1], by = cfg$grid_step[1]),
                             x2 = seq(cfg$lower[2], cfg$upper[2], by = cfg$grid_step[2])))
  cc <- as.vector(G %*% cfg$cost)
  list(G = G, o = order(cc, seq_along(cc)))      # cost order; ties keep the grid order (as which.min)
}
v3_stats_fit <- function(obs, state, cfg) {
  f <- fit_pkg_v2(obs, period = TRUE)
  b <- coef(f)
  if (!isTRUE(f$fit_ok) || any(!is.finite(b[c("(Intercept)", "x1", "x2", "z")]))) return(list(R = NULL))
  if (is.null(.V3G)) .V3G <<- v3_grid(cfg)
  eta <- eta_at(b, .V3G$G, cfg$z_bar)[.V3G$o]
  k <- v3_records(eta)
  list(R = cbind(v = eta[k], .V3G$G[.V3G$o[k], , drop = FALSE]))
}

v3_stats_lago_for <- function(rule) {
  force(rule)
  function(obs, state, cfg) {
    p <- lago_v2_par(rule$defaults, cfg)
    d <- lago_v2_B_data(obs)
    z_ref <- cfg$z_ref %||% cfg$z_bar %||% mean(d$z)
    tg <- stats::qlogis(cfg$p_goal)
    out <- list()
    for (vc in c("model", "robust")) {
      fl <- lago_v2_B_fit(d, p$period, z_ref, vc)
      for (r1 in if (isTRUE(p$period)) c(FALSE, TRUE) else FALSE) {
        key <- paste0(vc, if (r1) "_ref1" else "")
        if (!isTRUE(fl$ok)) { out[[key]] <- list(ok = FALSE); next }
        f2 <- fl
        if (r1 && length(f2$r0) > f2$np) { f2$r0[-seq_len(f2$np)] <- 0; f2$eta0 <- sum(f2$r0 * f2$b) }
        g <- lago_greedy(f2$eta0, f2$bx, cfg$cost, cfg$lower, cfg$upper, cfg$p_goal)
        if (!g$reached) { out[[key]] <- list(ok = TRUE, reached = FALSE); next }
        X <- list(g$x)
        for (gg in seq(cfg$p_goal, 0.999, by = 0.0025)[-1]) {
          h <- lago_greedy(f2$eta0, f2$bx, cfg$cost, cfg$lower, cfg$upper, gg)
          if (!h$reached) break
          X[[length(X) + 1]] <- h$x
        }
        X[[length(X) + 1]] <- ifelse(f2$bx > 0, cfg$upper, cfg$lower)
        X <- do.call(rbind, X)
        E <- t(apply(X, 1, function(x) { r <- f2$r0; r[2:3] <- x
          c(sum(r * f2$b), sqrt(max(0, drop(t(r) %*% f2$V %*% r)))) }))
        z <- (E[, 1] - (tg - 1e-9)) / E[, 2]
        k <- v3_records(z)
        out[[key]] <- list(ok = TRUE, reached = TRUE, gx = g$x, vtype = fl$vtype,
                           R = cbind(eta = E[k, 1], se = E[k, 2], z = z[k], x1 = X[k, 1], x2 = X[k, 2]))
      }
    }
    out
  }
}

v3_stats_listed <- function(obs, state, cfg) {
  cn <- rar2_counts_B(obs, state, cfg)
  list(s = cn$s, n = cn$n, P = state$packages)
}

rule_B_fixed_v3 <- rule_B_fixed; rule_B_fixed_v3$v3_stats <- v3_stats_B1
rule_B_factorial_v3 <- rule_B_factorial; rule_B_factorial_v3$v3_stats <- v3_stats_fit
rule_B_most_v3 <- rule_B_most; rule_B_most_v3$v3_stats <- v3_stats_fit
rule_B_lago_v3 <- rule_B_lago; rule_B_lago_v3$v3_stats <- v3_stats_lago_for(rule_B_lago)
rule_B_lago2_v3 <- rule_B_lago2; rule_B_lago2_v3$v3_stats <- v3_stats_lago_for(rule_B_lago2)
rule_B_lago_t_v3 <- rule_B_lago_t; rule_B_lago_t_v3$v3_stats <- v3_stats_lago_for(rule_B_lago_t)
rule_B_rarlisted_v3 <- rule_B_rarlisted; rule_B_rarlisted_v3$v3_stats <- v3_stats_listed
rule_B_rarlisted_start_v3 <- rule_B_rarlisted_start; rule_B_rarlisted_start_v3$v3_stats <- v3_stats_listed

# ---- re-application of the final rule at cut-off c (option opt) from the stats ----
v3_select <- function(kind, st, opt, c, goal) {
  na <- c(NA_real_, NA_real_)
  if (kind == "B1") {
    if (is.na(st$ph)) return(na)
    return(if (st$ph >= goal + c) as.numeric(st$x) else na)
  }
  if (kind == "fit") {
    if (is.null(st$R)) return(na)
    k <- which(st$R[, "v"] >= stats::qlogis(min(0.999, goal + c)))[1]
    return(if (is.na(k)) na else as.numeric(st$R[k, c("x1", "x2")]))
  }
  if (kind == "lago") {
    o <- st[[opt]]
    if (!isTRUE(o$ok) || !isTRUE(o$reached)) return(na)
    if (c <= 0.5) return(as.numeric(o$gx))
    R <- o$R
    k <- which(R[, "eta"] - stats::qnorm(c) * R[, "se"] >= stats::qlogis(goal) - 1e-9)[1]
    return(if (is.na(k)) na else as.numeric(R[k, c("x1", "x2")]))
  }
  if (kind == "listed") {
    a <- 1 + st$s; b <- 1 + st$n - st$s
    hit <- if (opt == "mean") a / (a + b) >= goal else stats::pbeta(goal, a, b, lower.tail = FALSE) >= c
    k <- which(hit & st$n > 0)[1]
    return(if (is.na(k)) na else as.numeric(st$P[k, ]))
  }
  stop("unknown kind ", kind)
}
# largest value of the cut-off at which the trial still selects (selection iff c <= cstar; monotone rules);
# used for the bisection on the null set (c on the cut-off's own scale)
v3_cstar <- function(kind, st, opt, goal) {
  if (kind == "B1") return(if (is.na(st$ph)) -Inf else st$ph - goal)
  if (kind == "fit") return(if (is.null(st$R)) -Inf else stats::plogis(max(st$R[, "v"])) - goal)
  if (kind == "lago") { o <- st[[opt]]
    if (!isTRUE(o$ok) || !isTRUE(o$reached)) return(-Inf)
    return(max(0.5, stats::pnorm(max(o$R[, "z"])))) }
  if (kind == "listed") { a <- 1 + st$s; b <- 1 + st$n - st$s
    pr <- stats::pbeta(goal, a, b, lower.tail = FALSE)[st$n > 0]
    return(if (length(pr)) max(pr) else -Inf) }
  stop("unknown kind ", kind)
}
