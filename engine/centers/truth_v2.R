# truth_v2.R -- Set B V2 scenarios.
# Data-generating model for center j in stage k (z_j = monthly births / 100 drawn from the 36 BetterBirth sites,
# u_j ~ N(0, sd_u^2) from the ICC on the latent scale):
#   logit P(Y = 1) = b0 + f1(a1) + f2(a2) + g(a1, a2) + bz * z_j + u_j + drift * (k - 1) / (K - 1)
# a1 = delivered launch days, a2 = delivered coaching visits; control centers have a = (0, 0).
# Pilot effects: the BetterBirth refit of [B] Table 4 (fit_truth.R, truth_setB.json): 1.0245 per launch day,
#   0.07541 per 3 visits (0.02514 per visit), birth volume 0.6645. MAIN = half the pilot log ORs (0.5122 per day,
#   0.01257 per visit); OPTIMISTIC (BS1o) = the pilot values. bz is the pilot value in every scenario.
# CONTROL RATE AND GOAL (stated choice): b0 is solved per ICC so that the population-averaged control rate at
#   z_bar is P_CTL = 0.25; the goal is P_GOAL = 0.60. Under the main effects the true cheapest package is then
#   (3.15 days, 1 visit), cost 2690, at ICC 0.10 (2.96 days at ICC 0.02, 3.92 at 0.362). With a linear logit and a linear cost the cheapest package is always on an
#   edge of the box (a vertex of the feasible set), so "interior" is taken to mean: the binding component lies
#   strictly inside its range, at least 20% of the range away from both bounds, and the package is not a corner
#   of the box. The second component sits at its lower bound (1 visit) because launch days are 8.7 times more
#   cost-efficient (0.512/800 vs 0.0126/170 log-odds per dollar). This matches the structure of
#   ((2.78, 1) under the pilot fit).
# TRUTH SCALE (as V1): the target p(x) is the population-averaged probability of a new center with average z,
#   E_u[expit(eta(x, z_bar) + u)], at stage 1 calendar time (drift excluded). BS9 (fidelity): the target is the
#   roll-out value under the same fidelity, E_{U1,U2}[p(U1 x1, U2 x2)], U ~ U(0.6, 0.9) independently (5 x 5
#   Gauss-Legendre); the true cheapest package is computed on that scale too.
# True cheapest: minimum of 800 x1 + 170 x2 over x1 in [1, 5] by 0.01, x2 in [1, 40] by 0.1 with p(x) >= P_GOAL.
suppressMessages(library(jsonlite))

SETB_DIR <- "engine/centers"
TRUTH_FIT <- fromJSON(file.path(SETB_DIR, "truth_setB.json"))
# yearly births (in 100) of the 36 facilities of the BetterBirth data, read from the public package LAGOtrials
TRUTH_FIT$site_z <- with(LAGOtrials::BB_data, signif(as.numeric(tapply(birth_volume_100, site_name, function(v) v[1])), 11))

P_GOAL <- 0.60
P_CTL <- 0.25
ICC_MAIN <- 0.10
ICC_SENS <- c(0.02, round(TRUTH_FIT$glmm$icc, 3))   # 0.362 = BetterBirth random-intercept fit
B_LOWER <- c(1, 1); B_UPPER <- c(5, 40); B_COST <- c(800, 170)
FID_RANGE <- c(0.6, 0.9)

PILOT <- c(launch = TRUTH_FIT$glm$coef[["launch_duration"]], visit = TRUTH_FIT$glm$coef[["coach3"]] / 3)
HALF <- PILOT / 2
BZ <- TRUTH_FIT$glm$coef[["birth_volume_100"]]
Z_BAR <- TRUTH_FIT$z_mean

gh_nodes <- function(k = 40) {             # Gauss-Hermite for E[g(u)], u ~ N(0, 1)
  i <- seq_len(k - 1); b <- sqrt(i / 2)
  J <- matrix(0, k, k); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values * sqrt(2), w = e$vectors[1, ]^2)
}
gl_nodes <- function(k, a, b) {            # Gauss-Legendre on [a, b], weights sum to 1
  i <- seq_len(k - 1); be <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, k, k); J[cbind(i, i + 1)] <- be; J[cbind(i + 1, i)] <- be
  e <- eigen(J, symmetric = TRUE)
  list(x = a + (b - a) * (e$values + 1) / 2, w = e$vectors[1, ]^2)
}
GH <- gh_nodes(40)
GLF <- gl_nodes(5, FID_RANGE[1], FID_RANGE[2])

icc_to_sd <- function(icc) sqrt(icc / (1 - icc) * pi^2 / 3)

# population-averaged p as a fast function of eta (exact GH on a fine table, linear interpolation)
make_pmarg <- function(sd_u) {
  if (sd_u == 0) return(plogis)
  ue <- seq(-20, 20, length.out = 8001)
  pe <- vapply(ue, function(e) sum(GH$w * plogis(e + sd_u * GH$x)), 0)
  approxfun(ue, pe, rule = 2)
}

solve_b0 <- function(pm, p_ctl = P_CTL, bz = BZ, z = Z_BAR)
  uniroot(function(b) pm(b + bz * z) - p_ctl, c(-10, 10), tol = 1e-10)$root

lin <- function(b) { force(b); function(a) b * a }
zero2 <- function(a1, a2) 0 * a1

make_truth_v2 <- function(name, f1, f2, g = zero2, drift_total = 0, icc = ICC_MAIN, start = c(3, 5),
                          fidelity = FALSE, stage1_frac = NA, p_ctl = P_CTL, p_goal = P_GOAL, note = "",
                          kind = "report") {
  sd_u <- icc_to_sd(icc); pm <- make_pmarg(sd_u); b0 <- solve_b0(pm, p_ctl)
  tr <- list(name = name, b0 = b0, bz = BZ, f1 = f1, f2 = f2, g = g, drift_total = drift_total, icc = icc,
             sd_u = sd_u, z_bar = Z_BAR, z_pool = TRUTH_FIT$site_z, start = start, fidelity = fidelity,
             stage1_frac = stage1_frac, p_ctl = p_ctl, p_goal = p_goal, note = note, kind = kind, pmarg = pm)
  tr$eta <- function(a1, a2, z, stage_frac = 0) b0 + f1(a1) + f2(a2) + g(a1, a2) + BZ * z + drift_total * stage_frac
  tr$p_nominal <- function(x1, x2) pm(tr$eta(x1, x2, Z_BAR))
  tr$p_true <- if (!fidelity) tr$p_nominal else function(x1, x2) {
    s <- 0
    for (i in seq_along(GLF$x)) for (j in seq_along(GLF$x))
      s <- s + GLF$w[i] * GLF$w[j] * pm(tr$eta(GLF$x[i] * x1, GLF$x[j] * x2, Z_BAR))
    s
  }
  add_optimum_v2(tr)
}

add_optimum_v2 <- function(tr, lower = B_LOWER, upper = B_UPPER, cost = B_COST) {
  g1 <- seq(lower[1], upper[1], by = 0.01); g2 <- seq(lower[2], upper[2], by = 0.1)
  G <- expand.grid(x1 = g1, x2 = g2)
  G$p <- tr$p_true(G$x1, G$x2)
  G$cost <- cost[1] * G$x1 + cost[2] * G$x2
  ok <- G$p >= tr$p_goal
  tr$p_max <- max(G$p)
  if (!any(ok)) { tr$opt <- c(NA_real_, NA_real_); tr$opt_cost <- NA_real_; tr$reachable <- FALSE }
  else {
    H <- G[ok, ]; k <- which.min(H$cost)
    tr$opt <- c(H$x1[k], H$x2[k]); tr$opt_cost <- H$cost[k]; tr$reachable <- TRUE
  }
  tr$p_start <- tr$p_true(tr$start[1], tr$start[2])
  tr
}

# Interior check: binding component strictly inside its range by >= 20% of the range; not a box corner.
is_interior <- function(tr, lower = B_LOWER, upper = B_UPPER, margin = 0.2) {
  if (!tr$reachable) return(NA)
  s <- (tr$opt - lower) / (upper - lower)
  inside <- s >= margin & s <= 1 - margin
  any(inside)
}

# scaled interaction for BS8: -0.3 per unit of both components scaled to [0, 1] by x / upper (0 for controls)
inter <- function(c) { force(c); function(a1, a2) c * (a1 / B_UPPER[1]) * (a2 / B_UPPER[2]) }

scenarios_B_v2 <- function(icc = ICC_MAIN, include_calibration = TRUE) {
  S <- list()
  hl <- lin(HALF[["launch"]]); hv <- lin(HALF[["visit"]])
  S$BS0 <- make_truth_v2("BS0", lin(0), lin(0), icc = icc, note = "no effect of either component")
  S$BS1 <- make_truth_v2("BS1", hl, hv, icc = icc, note = "main: half the pilot log ORs; start (3, 5)")
  S$BS1o <- make_truth_v2("BS1o", lin(PILOT[["launch"]]), lin(PILOT[["visit"]]), icc = icc,
                          note = "optimistic: pilot log ORs")
  S$BS2 <- make_truth_v2("BS2", hl, hv, icc = icc, start = c(1, 1), note = "main effects; start far below (1, 1)")
  S$BS3 <- make_truth_v2("BS3", lin(0), lin(0.06), icc = icc,
                         note = "launch days no effect; coaching 0.06 per visit (half-pilot coaching alone cannot reach the goal)")
  harm <- function(a) HALF[["launch"]] * pmin(a, 2.5) - HALF[["launch"]] * pmax(a - 2.5, 0)
  S$BS4 <- make_truth_v2("BS4", harm, hv, icc = icc, note = "launch helps to 2.5 days, harms above by the same slope")
  S$BS5 <- make_truth_v2("BS5", hl, hv, drift_total = 0.3, icc = icc,
                         note = "main effects + calendar drift +0.3 log-odds from first to last stage (all centres)")
  S$BS6 <- make_truth_v2("BS6", hl, hv, icc = icc, stage1_frac = 1 / 6,
                         note = "main effects; stage 1 has 1/6 of the intervention centres (4 of 24)")
  S$BS7 <- make_truth_v2("BS7", lin(0.15), lin(0.005), icc = icc, note = "weak effects: goal not reachable")
  S$BS8 <- make_truth_v2("BS8", hl, hv, g = inter(-0.3), icc = icc,
                         note = "main effects + interaction -0.3 x (x1/5) x (x2/40)")
  S$BS9 <- make_truth_v2("BS9", hl, hv, icc = icc, fidelity = TRUE,
                         note = "main effects; delivered = assigned x U(0.6, 0.9) per centre and component")
  if (include_calibration) {
    # BSc0: half-pilot shape scaled so that the best package (5, 40) is 0.05 below the goal
    sd_u <- icc_to_sd(icc); pm <- make_pmarg(sd_u); b0 <- solve_b0(pm)
    tgt <- uniroot(function(e) pm(e) - (P_GOAL - 0.05), c(-10, 10), tol = 1e-10)$root
    cfac <- (tgt - b0 - BZ * Z_BAR) / (HALF[["launch"]] * 5 + HALF[["visit"]] * 40)
    S$BSc0 <- make_truth_v2("BSc0", lin(cfac * HALF[["launch"]]), lin(cfac * HALF[["visit"]]), icc = icc,
                            kind = "calibration", note = sprintf("half-pilot shape x %.3f: max p = goal - 0.05", cfac))
    S$BSc1 <- make_truth_v2("BSc1", lin(0.40), lin(HALF[["visit"]]), icc = icc, kind = "calibration",
                            note = "launch 0.40 per day: optimum at more launch days")
    S$BSc2 <- make_truth_v2("BSc2", lin(0.15), lin(0.05), icc = icc, kind = "calibration",
                            note = "coaching more cost-efficient (0.05 per visit, launch 0.15): optimum in visits")
  }
  S
}

truth_table_B_v2 <- function(S) {
  do.call(rbind, lapply(S, function(t) data.frame(
    scen = t$name, kind = t$kind, icc = round(t$icc, 3), b0 = round(t$b0, 3), p_ctl = round(t$pmarg(t$eta(0, 0, Z_BAR)), 3),
    p_start = round(t$p_start, 3), p_max = round(t$p_max, 3), reachable = t$reachable,
    opt_x1 = t$opt[1], opt_x2 = t$opt[2], opt_cost = t$opt_cost, interior = is_interior(t),
    p_1_1 = round(t$p_true(1, 1), 3), p_3_5 = round(t$p_true(3, 5), 3), p_5_40 = round(t$p_true(5, 40), 3),
    note = t$note)))
}

if (sys.nframe() == 0) {
  for (ic in c(ICC_MAIN, ICC_SENS)) {
    tt <- truth_table_B_v2(scenarios_B_v2(icc = ic))
    cat("\nICC =", ic, "\n"); print(tt[, setdiff(names(tt), c("note", "kind"))], row.names = FALSE)
    write.csv(tt, file.path(SETB_DIR, sprintf("truth_table_B_v2_icc%.3f.csv", ic)), row.names = FALSE)
  }
}
