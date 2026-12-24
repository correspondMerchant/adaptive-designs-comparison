## truth_2d_v3.R -- two-drug truths added in V3.
## Source after engine/drugs/truth_v2.R and engine/drugs/truth2d_calib_v2_1.R. get_truth_2d_v3(name) returns the V3 truths below
## and, for any other name, get_truth_2d_v2_1(name) (S0_2d-S6_2d, C0_2d-C2_2d unchanged).
## Grid: rows d1 = 0.2, 0.4, 0.6, 0.8, 1.0; columns d2 = 0.2..., 1.0. Placebo (0, 0) response 0.30, goal 0.50,
## toxicity limit 0.30, start (0.6, 0.6). Response tables are given at the 25 grid pairs (the 3 x 3 grid {0.2, 0.6,
## 1.0}^2 is a subset); a pair off the 5 x 5 grid is an error. Toxicity logit t = a + b1 d1 + b2 d2 (continuous).
##   T7 drug 1 only (drug 2 adds toxicity only): rows 0.34 | 0.39 | 0.45 | 0.55 | 0.60 (constant along d2);
##      toxicity a -3.2, b1 1.0, b2 2.0. Goal (0.8, 0.2).
##   T8 synergy (single-drug edges <= 0.40): table of item 23; toxicity a -3.4, b1 1.3, b2 1.3 (only (1, 1) unsafe).
##      Goal (0.4, 0.6). The start pair (0.6, 0.6) has 0.63, above the correct window (item 23, main version).
##   T9 antagonism at high doses of both: table of item 24; toxicity as T8. Goal (0.8, 0.2).
##   T10 synergy shape, maximum 0.46, null (item 25): T8 scaled towards placebo, p = 0.30 + (T8 - 0.30) x 0.16 / 0.49,
##      so the maximum (at (1, 1), the only unsafe pair) is 0.46; toxicity as T8. No safe pair reaches 0.50.
##   C0s_2d tuning near-miss null with an interaction shape other than T10:
##      p = 0.30 + E s^2, s = (0.3 d1 + 0.7 d2 + d1 d2) / 2 (drug 2 stronger, synergy, s(1, 1) = 1), E set so that the
##      largest response over the SAFE 5 x 5 pairs is 0.46; toxicity as T8 (so (1, 1), the top of the surface, is
##      unsafe). No safe pair reaches 0.50.
##   The two-drug tuning null set is {C0_2d (V2.1/V2.3, max safe 0.407), C0s_2d}. Held-out nulls: S0_2d, S6_2d, T10.
## Random surfaces random_truth2(seed) (one per seed; RNG seeded with seed, state restored):
##   placebo p0 U(0.15, 0.35); effect E U(0, 0.45); ED50 U(0.1, 1); Emax or sigmoid (Hill U(1, 4)) 50/50, applied to a
##   combined dose s(d1, d2) in [0, 1]: s = (a1 d1 + a2 d2 + g d1 d2) / max corner value, clipped at 0, with the kind
##   drawn as: 40% both drugs active (a1, a2 U(0.3, 1), g = 0); 20% one drug only (a = (1, 0) or (0, 1)); 20% synergy
##   (a1, a2 U(0.1, 0.5), g U(0.5, 2)); 20% antagonism (a1, a2 U(0.5, 1), g = -U(0.5, 1.5) min(a1, a2): the response
##   may fall when both doses are high). p = p0 + E f(s), f(s) = s^h / (ED50^h + s^h) x (ED50^h + 1) (f(1) = 1).
##   Toxicity: logit t = logit(0.05) + b tau, tau = (k1 d1 + k2 d2) / (k1 + k2), k1, k2 U(0.25, 1), reaching 0.30 at
##   tau = c, c U(0.6, 1.5) (as the one-drug curves).
## Tuning surfaces: random_truth2(BASE_RC3 + k + 8e6), the first 1000 k with a goal on the 5 x 5 grid; reporting
##   surfaces: random_truth2(BASE_RC3 + k + 9e6), k = 1..5000 (all; the primary score uses those with a 5 x 5 goal).
`%||%` <- function(a, b) if (is.null(a)) b else a

BASE_RC3_2D <- 20261206 + 5e6
SETA3_T_2D <- c("T7", "T8", "T9", "T10")
SETA3_NULLSET_2D <- c("C0_2d", "C0s_2d")
SETA3_REPORT_2D <- c(paste0("S", 0:6, "_2d"), SETA3_T_2D)
SETA3_HELDOUT_NULL_2D <- c("S0_2d", "S6_2d", "T10")
SETA3_GRIDV <- c(0.2, 0.4, 0.6, 0.8, 1.0)

T7_R <- rbind(rep(0.34, 5), rep(0.39, 5), rep(0.45, 5), rep(0.55, 5), rep(0.60, 5))
T8_R <- rbind(c(0.32, 0.34, 0.36, 0.38, 0.40),
              c(0.34, 0.42, 0.55, 0.58, 0.60),
              c(0.36, 0.45, 0.63, 0.67, 0.70),
              c(0.38, 0.50, 0.66, 0.71, 0.75),
              c(0.40, 0.55, 0.70, 0.75, 0.79))
T9_R <- rbind(c(0.36, 0.39, 0.42, 0.44, 0.46),
              c(0.42, 0.44, 0.44, 0.43, 0.42),
              c(0.46, 0.46, 0.44, 0.41, 0.38),
              c(0.55, 0.50, 0.45, 0.40, 0.35),
              c(0.60, 0.54, 0.46, 0.39, 0.33))
T10_R <- 0.30 + (T8_R - 0.30) * 0.16 / (max(T8_R) - 0.30)

tox_lin2 <- function(a, b1, b2) function(d1, d2) plogis(a + b1 * d1 + b2 * d2)
table_resp2 <- function(R, p_pl = 0.30) function(d1, d2) {
  n <- max(length(d1), length(d2)); d1 <- rep_len(d1, n); d2 <- rep_len(d2, n)
  out <- numeric(n)
  for (k in seq_len(n)) {
    if (abs(d1[k]) < 1e-9 && abs(d2[k]) < 1e-9) { out[k] <- p_pl; next }
    i <- which(abs(SETA3_GRIDV - d1[k]) < 1e-9); j <- which(abs(SETA3_GRIDV - d2[k]) < 1e-9)
    if (length(i) != 1 || length(j) != 1) stop(sprintf("pair (%g, %g) is not on the 5 x 5 grid", d1[k], d2[k]))
    out[k] <- R[i, j]
  }
  out
}

C0s_shape <- function(d1, d2) ((0.3 * d1 + 0.7 * d2 + d1 * d2) / 2)^2
C0s_tox <- tox_lin2(-3.4, 1.3, 1.3)
C0s_E <- local({
  G <- as.matrix(expand.grid(d1 = SETA3_GRIDV, d2 = SETA3_GRIDV))
  safe <- C0s_tox(G[, 1], G[, 2]) <= 0.30 + 1e-12
  0.16 / max(C0s_shape(G[safe, 1], G[safe, 2]))
})

SETA3_SCEN_2D <- list(
  T7 = list(desc = "drug 1 only (drug 2 adds toxicity only), goal (0.8, 0.2)", R = T7_R, tox = tox_lin2(-3.2, 1.0, 2.0)),
  T8 = list(desc = "synergy, goal (0.4, 0.6)", R = T8_R, tox = tox_lin2(-3.4, 1.3, 1.3)),
  T9 = list(desc = "antagonism at high doses of both, goal (0.8, 0.2)", R = T9_R, tox = tox_lin2(-3.4, 1.3, 1.3)),
  T10 = list(desc = "synergy shape, maximum 0.46 (null)", R = T10_R, tox = tox_lin2(-3.4, 1.3, 1.3)))

get_truth_2d_v3 <- function(name) {
  if (name %in% names(SETA3_SCEN_2D)) {
    sc <- SETA3_SCEN_2D[[name]]
    return(list(name = name, key = name, two = TRUE, desc = sc$desc, p_pl = 0.30, p_resp = table_resp2(sc$R),
                p_tox = sc$tox, rho_rt = 0))
  }
  if (name == "C0s_2d")
    return(list(name = name, key = name, two = TRUE,
                desc = "tuning near-miss null, interaction shape, drug 2 stronger, max safe 0.46", p_pl = 0.30,
                p_resp = function(d1, d2) 0.30 + C0s_E * C0s_shape(d1, d2), p_tox = C0s_tox, rho_rt = 0))
  get_truth_2d_v2_1(name)
}

random_truth2 <- function(seed) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  u <- runif(16)
  p0 <- 0.15 + 0.20 * u[1]; E <- 0.45 * u[2]; ed50 <- 0.1 + 0.9 * u[3]
  sig <- u[4] < 0.5; h <- if (sig) 1 + 3 * u[5] else 1
  kind <- if (u[6] < 0.4) "both" else if (u[6] < 0.6) "one" else if (u[6] < 0.8) "synergy" else "antagonism"
  a1 <- a2 <- g <- 0
  if (kind == "both") { a1 <- 0.3 + 0.7 * u[7]; a2 <- 0.3 + 0.7 * u[8] }
  if (kind == "one") { if (u[7] < 0.5) a1 <- 1 else a2 <- 1 }
  if (kind == "synergy") { a1 <- 0.1 + 0.4 * u[7]; a2 <- 0.1 + 0.4 * u[8]; g <- 0.5 + 1.5 * u[9] }
  if (kind == "antagonism") { a1 <- 0.5 + 0.5 * u[7]; a2 <- 0.5 + 0.5 * u[8]; g <- -(0.5 + u[9]) * min(a1, a2) }
  mx <- max(a1, a2, a1 + a2 + g)
  k1 <- 0.25 + 0.75 * u[10]; k2 <- 0.25 + 0.75 * u[11]; cross <- 0.6 + 0.9 * u[12]
  b <- (qlogis(0.30) - qlogis(0.05)) / cross
  sfun <- function(d1, d2) pmax(0, (a1 * d1 + a2 * d2 + g * d1 * d2) / mx)
  f <- function(s) (s^h / (ed50^h + s^h)) * (ed50^h + 1)
  list(name = sprintf("R2_%d", seed), key = "random2", two = TRUE,
       desc = sprintf("%s %s p0=%.3f E=%.3f ED50=%.3f h=%.2f a=(%.2f,%.2f) g=%.2f tox30=%.3f k=(%.2f,%.2f)",
                      kind, if (sig) "sigEmax" else "Emax", p0, E, ed50, h, a1, a2, g, cross, k1, k2),
       p_pl = p0, p_resp = function(d1, d2) p0 + E * f(sfun(d1, d2)),
       p_tox = function(d1, d2) plogis(qlogis(0.05) + b * (k1 * d1 + k2 * d2) / (k1 + k2)), rho_rt = 0,
       kind = kind, par = c(p0 = p0, E = E, ed50 = ed50, h = h, a1 = a1, a2 = a2, g = g, tox30 = cross, k1 = k1, k2 = k2))
}

## tuning surfaces: the first n k (k = 1, 2...) whose surface random_truth2(BASE_RC3_2D + k + 8e6) has a goal on the
## 5 x 5 grid
tuning_surfaces_2d <- function(n = 1000) {
  L <- levels2_grid(5); ks <- integer(0); k <- 0L
  while (length(ks) < n) {
    k <- k + 1L
    if (!is.na(truth_info(random_truth2(BASE_RC3_2D + k + 8e6), L)$goal_i)) ks <- c(ks, k)
  }
  ks
}
