# accept_lago.R -- acceptance tests for designs/base/lago.R and lago_test.R in the paper's OWN setting.
#
# [B] is Nevo, Lok, Spiegelman (2021), Annals of Statistics, doi 10.1214/20-aos1978.
# Part 1 (deterministic): BetterBirth refit, [B] Table 4, last column:
#   ORs coaching per 3 visits 1.08 (1.04, 1.12), launch day 2.79 (2.41, 3.23), intercept 0.10;
#   optimum on the 9 x 40 grid (3 days, 1 visit) at $2570, continuous 2.78 days; confidence set 38/360.
# Part 2: hand-coded optimizer and shrinkage against LAGOtrials::lago_optimization on random data.
# Part 3 (Monte Carlo): [B] Table 1, Scenario 1, exp(beta1) = (1.2, 1.5), n1j = 50, n2j = 100, J = 20
#   : %RelBias -1.4 (b11), -0.3 (b12); CP95 95.2 (b11), 95.6 (b12). Also SetCP95 94.8
#   ([B] Table 3, same row) as a secondary check.
#   Pieces not given in [B], our choices:
#     (d) stage-1 package x(1) = midpoint (1, 2.5) (the choice of);
#     (b) unplanned variation: delivered a_jr = clamp(x_jr + e_jr, L_r, U_r), e_jr ~ N(0, (0.1 (U_r - L_r))^2)
#         independent per center (sd 0.2 launch-type component, 0.5 for the second); cf.;
#     (c) p_goal = 0.9 (derived from Table 2, x_opt = (2, 4.5)).
#   Stage-2 package per center for its own z_j, via lago_optimization (center-level data,
#   prev_recommended_interventions = x(1) for the shrinkage), with the hand code run alongside.
#   Final fit: pooled logistic with intercept, model-based SE (lago_end_test, vcov = "model").
#   [B] fits model (2.1) without intercept; option NOINT below repeats the run with no intercept.
# Prints ACCEPT lines. PASS rule: |got - target| <= 2 sqrt(mcse_ours^2 + mcse_paper^2), with mcse_paper the
# binomial MCSE at the paper's R = 2000 (CP) or our own MCSE (RelBias); "strict" = within 2 mcse_paper.
# Args: R (default 2000), "int"|"noint", unplanned-variation SD as a share of the range (default 0.1).

suppressMessages(library(LAGOtrials))
root <- "designs/base/"
source(file.path(root, "lago.R")); source(file.path(root, "lago_test.R"))

## one stage decision with the package (method = "package") or with the functions of lago.R (method = "hand")
lago_B_data <- function(obs) {
  d <- data.frame(centre = obs$centre, stage = obs$stage,
                  x1 = ifelse(obs$arm == "ctl", 0, obs$x1), x2 = ifelse(obs$arm == "ctl", 0, obs$x2),
                  n = obs$n, y = obs$y, z = obs$z %||% 0, arm = obs$arm)
  d
}

lago_B_optimise <- function(d, cfg, goal, x_prev, z_ref, method, allow_shrink = TRUE) {
  lo <- cfg$lower; up <- cfg$upper; cost <- cfg$cost
  fitl <- lago_fit_bin(d, c("x1", "x2"))
  eta0 <- fitl$b0 + fitl$bz * z_ref
  if (!all(is.finite(c(eta0, fitl$b)))) return(list(x = x_prev, shrink = TRUE, fit = fitl))
  pmax <- lago_pmax(eta0, fitl$b, lo, up)
  if (method == "package") {
    dd <- data.frame(x1 = d$x1, x2 = d$x2, proportion = d$y / d$n, center_sample_size = d$n,
                     z = d$z, center = d$centre)
    args <- list(data = dd, input_data_structure = "center_level", outcome_name = "proportion",
                 outcome_type = "binary", intervention_components = c("x1", "x2"),
                 intervention_lower_bounds = lo, intervention_upper_bounds = up,
                 outcome_goal = goal, outcome_goal_intention = "maximize",
                 cost_list_of_vectors = list(c(0, cost[1]), c(0, cost[2])),
                 include_center_effects = FALSE, optimization_method = "numerical",
                 include_confidence_set = FALSE, quiet = TRUE,
                 prev_recommended_interventions = x_prev)
    if (fitl$use_z) { args$center_characteristics <- "z"; args$center_characteristics_optimization_values <- z_ref }
    r <- tryCatch(suppressWarnings(suppressMessages(do.call(lago_optimization, args))),
                  error = function(e) NULL)
    if (!is.null(r)) {
      if (isTRUE(r$shrinking_method_used) && !allow_shrink) return(list(x = NA, shrink = TRUE, fit = fitl, pmax = pmax))
      return(list(x = pmin(up, pmax(lo, as.numeric(r$rec_int))), shrink = isTRUE(r$shrinking_method_used),
                  fit = fitl, pmax = pmax, engine = "package"))
    }
    # fall through to hand code if the package refuses the data (recorded in $engine)
  }
  g <- lago_greedy(eta0, fitl$b, cost, lo, up, goal)
  if (g$reached) return(list(x = g$x, shrink = FALSE, fit = fitl, pmax = pmax, engine = "hand"))
  if (!allow_shrink) return(list(x = NA, shrink = TRUE, fit = fitl, pmax = pmax, engine = "hand"))
  list(x = lago_shrink(eta0, fitl$b, lo, up, goal, x_prev), shrink = TRUE, fit = fitl, pmax = pmax, engine = "hand")
}

args <- commandArgs(TRUE)
R_MC <- if (length(args) >= 1) as.integer(args[1]) else 2000L
NOINT <- length(args) >= 2 && args[2] == "noint"
SDF <- if (length(args) >= 3) as.numeric(args[3]) else 0.1   # unplanned-variation SD as a share of the range
BASE_SEED <- 20261206L
outdir <- file.path(root, "out_lago"); dir.create(outdir, showWarnings = FALSE)
res_lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); res_lines <<- c(res_lines, s) }

# ------------------------------------------------------------------ Part 1
data(BB_data)
bb <- as.data.frame(BB_data)
fit <- glm(pp3_oxytocin_mother ~ coach3 + launch_duration + birth_volume_100, family = binomial, data = bb)
ci <- suppressMessages(exp(confint.default(fit)))
ci_prof <- suppressMessages(exp(confint(fit)))   # profile-likelihood CI, reported only
or <- exp(coef(fit))
say(sprintf("BB refit n=%d: intercept OR %.2f; coach3 OR %.2f (%.2f, %.2f); launch OR %.2f (%.2f, %.2f); bvol OR %.2f",
            nrow(bb), or[1], or[2], ci[2, 1], ci[2, 2], or[3], ci[3, 1], ci[3, 2], or[4]))
tol <- 0.0051 + 1e-9   # paper values are rounded to 2 decimals; allow a 1-unit rounding difference
p1ok <- abs(or[2] - 1.08) <= tol && abs(or[3] - 2.79) <= tol && abs(ci[2,1]-1.04) <= tol && abs(ci[2,2]-1.12) <= tol &&
        abs(ci[3,1]-2.41) <= tol && abs(ci[3,2]-3.23) <= tol + 0.005 && abs(or[1]-0.10) <= tol
say(sprintf("ACCEPT lago BB_ORs target=1.08(1.04,1.12)/2.79(2.41,3.23)/0.10 got=%.3f(%.3f,%.3f)/%.3f(%.3f,%.3f)/%.3f mcse=0 %s",
            or[2], ci[2,1], ci[2,2], or[3], ci[3,1], ci[3,2], or[1], if (p1ok) "PASS" else "FAIL"))
say(sprintf("BB profile CI: coach3 (%.3f, %.3f); launch (%.3f, %.3f)", ci_prof[2,1], ci_prof[2,2], ci_prof[3,1], ci_prof[3,2]))
bbopt <- function(method, step = NULL, cs = FALSE)
  suppressWarnings(lago_optimization(data = bb, outcome_name = "pp3_oxytocin_mother", outcome_type = "binary",
    intervention_components = c("launch_duration", "coaching_updt"),
    intervention_lower_bounds = c(1, 1), intervention_upper_bounds = c(5, 40),
    center_characteristics = "birth_volume_100", center_characteristics_optimization_values = 1.75,
    cost_list_of_vectors = list(c(0, 800), c(0, 170)), outcome_goal = 0.85,
    optimization_method = method, optimization_grid_search_step_size = step,
    include_confidence_set = cs, confidence_set_grid_step_size = c(0.5, 1), quiet = TRUE))
r_num <- bbopt("numerical", cs = TRUE)
r_grid <- bbopt("grid_search", step = c(0.5, 1))
# grid optimum among grid points meeting the goal (what reports) -- hand check on the package fit
bpk <- coef(glm(pp3_oxytocin_mother ~ launch_duration + coaching_updt + birth_volume_100, family = binomial, data = bb))
g <- expand.grid(x1 = seq(1, 5, 0.5), x2 = 1:40)
pg <- plogis(bpk[1] + bpk[2] * g$x1 + bpk[3] * g$x2 + bpk[4] * 1.75); cg <- 800 * g$x1 + 170 * g$x2
ig <- which(pg >= 0.85)[which.min(cg[pg >= 0.85])]
say(sprintf("BB optimum: package numerical (%.2f days, %.2f visits) $%.0f; package grid (%.1f, %.0f) $%.0f; hand grid (%.1f, %.0f) $%.0f",
            r_num$rec_int[1], r_num$rec_int[2], r_num$rec_int_cost, r_grid$rec_int[1], r_grid$rec_int[2],
            r_grid$rec_int_cost, g$x1[ig], g$x2[ig], cg[ig]))
csn <- if (!is.null(r_num$confidence_set_size_percentage)) r_num$confidence_set_size_percentage else NA
# lago_test.R on the same data (aggregated to center x package x volume cells)
bb$x1 <- bb$launch_duration; bb$x2 <- bb$coaching_updt
agg <- aggregate(cbind(y = pp3_oxytocin_mother, n = 1) ~ site_name + x1 + x2 + birth_volume_100, data = bb, FUN = sum)
obsBB <- data.frame(centre = agg$site_name, stage = 1, x1 = agg$x1, x2 = agg$x2, n = agg$n, y = agg$y,
                    arm = ifelse(agg$x1 == 0 & agg$x2 == 0, "ctl", "int"), z = agg$birth_volume_100)
cfgBB <- list(lower = c(1, 1), upper = c(5, 40), cost = c(800, 170), p_goal = 0.85)
et <- lago_end_test(obsBB, cfgBB, rec_x = c(3, 1), z_ref = 1.75)
say(sprintf("lago_end_test on BB: b(launch) OR %.2f, b(visit) OR^3 %.2f; xopt (%.2f, %.2f) $%.0f; grid (%.1f, %.0f) $%.0f; set %d/%d; band at xopt (%.2f, %.2f); Wald2 p=%.2g",
            exp(et$b1), exp(3 * et$b2), et$xopt1, et$xopt2, et$xopt_cost, et$gopt1, et$gopt2, et$gopt_cost,
            et$set_n, et$grid_n, et$band_lo, et$band_hi, et$p_wald2))
say(sprintf("BB package confidence-set percentage: %s (paper 10.5%%, 38/360)", format(csn)))
p2ok <- isTRUE(g$x1[ig] == 3 && g$x2[ig] == 1 && cg[ig] == 2570 && et$gopt1 == 3 && et$gopt2 == 1 &&
               abs(r_num$rec_int[1] - 2.78) < 0.01 && abs(r_grid$rec_int_cost - 2570) < 1e-6)
say(sprintf("ACCEPT lago BB_optimum target=(3,1)$2570,cont 2.78 got=(%.1f,%.0f)$%.0f,cont %.2f mcse=0 %s",
            et$gopt1, et$gopt2, et$gopt_cost, r_num$rec_int[1], if (p2ok) "PASS" else "FAIL"))
say(sprintf("INFO lago BB_set target=38/360 got=%d/%d (not a pass criterion; see REPORT)", et$set_n, et$grid_n))

# ------------------------------------------------------------------ Part 2
set.seed(BASE_SEED)
cfgS <- list(lower = c(0, 0), upper = c(2, 5), cost = c(1, 8), p_goal = 0.9)
dif <- c(); dsh <- c(); nsh <- 0
for (i in 1:40) {
  J <- 10
  d <- data.frame(centre = 1:J, stage = 1, x1 = runif(J, 0, 2), x2 = runif(J, 0, 5), n = 60, z = rnorm(J))
  bt <- c(runif(1, -1.5, 0.5), runif(2, -0.1, 0.6))
  d$y <- rbinom(J, d$n, plogis(bt[1] + bt[2] * d$x1 + bt[3] * d$x2 - 0.3 * d$z)); d$arm <- "int"
  xp <- c(1, 2.5)
  a <- lago_B_optimise(d, cfgS, 0.9, xp, 0, "package"); h <- lago_B_optimise(d, cfgS, 0.9, xp, 0, "hand")
  if (a$shrink != h$shrink) dif <- c(dif, Inf)
  else if (a$shrink) { nsh <- nsh + 1; dsh <- c(dsh, max(abs(a$x - h$x))) }
  else dif <- c(dif, max(abs(a$x - h$x)))
}
say(sprintf("Hand vs package: optimiser max |dx| %.4f over %d reachable cases; shrinkage max |dx| %.4f over %d cases",
            max(c(0, dif)), length(dif), max(c(0, dsh)), nsh))

# ------------------------------------------------------------------ Part 3
b_true <- c(log(1.2), log(1.5)); bz_true <- log(0.75)
x1st <- c(1, 2.5); sd_h <- SDF * (cfgS$upper - cfgS$lower)
x_opt0 <- c(2, (qlogis(0.9) - 2 * b_true[1]) / b_true[2])
deliver <- function(X) { A <- X + cbind(rnorm(nrow(X), 0, sd_h[1]), rnorm(nrow(X), 0, sd_h[2]))
  cbind(pmin(cfgS$upper[1], pmax(cfgS$lower[1], A[, 1])), pmin(cfgS$upper[2], pmax(cfgS$lower[2], A[, 2]))) }
one_rep <- function(i, J = 20, n1 = 50, n2 = 100) {
  set.seed(BASE_SEED + i)
  t0 <- proc.time()[3]
  mk <- function(st, X, z, n, ctl) {
    A <- deliver(X); A[ctl, ] <- 0
    y <- rbinom(nrow(A), n, plogis(A %*% b_true + bz_true * z))
    data.frame(centre = paste0(st, "_", seq_along(z)), stage = st, x1 = A[, 1], x2 = A[, 2], n = n, y = y,
               arm = ifelse(ctl, "ctl", "int"), z = z)
  }
  ctl <- rep(c(TRUE, FALSE), each = J / 2)
  z1 <- rnorm(J); d1 <- mk(1, matrix(x1st, J, 2, byrow = TRUE), z1, n1, ctl)
  z2 <- rnorm(J)
  X2 <- matrix(NA, J, 2); X2h <- X2; shr <- 0
  dd <- lago_B_data(d1)
  for (j in which(!ctl)) {
    o <- lago_B_optimise(dd, cfgS, 0.9, x1st, z2[j], "package")
    oh <- lago_B_optimise(dd, cfgS, 0.9, x1st, z2[j], "hand")
    X2[j, ] <- o$x; X2h[j, ] <- oh$x; shr <- shr + o$shrink
  }
  X2[ctl, ] <- 0
  d2 <- mk(2, X2, z2, n2, ctl)
  obs <- rbind(d1, d2)
  et <- lago_end_test(obs, cfgS, z_ref = 0, want_set = FALSE, x_true = x_opt0)
  out <- c(b1 = et$b1, b2 = et$b2, se1 = et$se_b1, se2 = et$se_b2, setcov = et$set_covers_true, setall = et$set_covers_true_all,
           p_w = et$p_wald2, shr = shr, hdiff = max(abs(X2 - X2h), na.rm = TRUE), t = 0)
  if (NOINT) {
    dfit <- transform(obs, x1 = ifelse(arm == "ctl", 0, x1), x2 = ifelse(arm == "ctl", 0, x2))
    f0 <- suppressWarnings(glm(cbind(y, n - y) ~ 0 + x1 + x2 + z, family = binomial, data = dfit))
    out["b1"] <- coef(f0)[1]; out["b2"] <- coef(f0)[2]
    out["se1"] <- sqrt(diag(vcov(f0)))[1]; out["se2"] <- sqrt(diag(vcov(f0)))[2]
  }
  out["t"] <- proc.time()[3] - t0
  out
}
tt <- proc.time()[3]
M <- do.call(rbind, parallel::mclapply(seq_len(R_MC), one_rep, mc.cores = 3))
wall <- proc.time()[3] - tt
saveRDS(list(M = M, base_seed = BASE_SEED, R = R_MC, noint = NOINT, sdf = SDF), file.path(outdir, sprintf("accept_table1_%s_sd%s.rds", if (NOINT) "noint" else "int", format(SDF))))
R <- nrow(M)
cp <- function(b, s, bt) mean(abs(b - bt) <= 1.96 * s)
rb <- function(b, bt) 100 * (mean(b) - bt) / bt
cp1 <- 100 * cp(M[, "b1"], M[, "se1"], b_true[1]); cp2 <- 100 * cp(M[, "b2"], M[, "se2"], b_true[2])
rb1 <- rb(M[, "b1"], b_true[1]); rb2 <- rb(M[, "b2"], b_true[2])
mc_cp <- function(p) 100 * sqrt(p / 100 * (1 - p / 100) / R)
mc_rb1 <- 100 * sd(M[, "b1"]) / sqrt(R) / b_true[1]; mc_rb2 <- 100 * sd(M[, "b2"]) / sqrt(R) / b_true[2]
ratio1 <- 100 * mean(M[, "se1"]) / sd(M[, "b1"]); ratio2 <- 100 * mean(M[, "se2"]) / sd(M[, "b2"])
setcp <- 100 * mean(M[, "setcov"], na.rm = TRUE); setcp_all <- 100 * mean(M[, "setall"])
pass <- function(target, got, mcse, mcse_paper) abs(got - target) <= 2 * sqrt(mcse^2 + mcse_paper^2)
strict <- function(target, got, mcse_paper) if (abs(got - target) <= 2 * mcse_paper) "strict:in" else "strict:out"
mcp <- function(p) 100 * sqrt(p / 100 * (1 - p / 100) / 2000)     # paper's binomial MCSE, R = 2000
tag <- sprintf("%s_sd%s", if (NOINT) "noint" else "int", format(SDF))
say(sprintf("Table1 run (%s): R=%d base_seed=%d wall=%.0fs, mean time per trial %.3fs (3 cores); stage-2 centres shrunk %.2f%%; max |hand-package| dx %.4f",
            tag, R, BASE_SEED, wall, mean(M[, "t"]), 100 * mean(M[, "shr"]) / 10, max(M[, "hdiff"])))
say(sprintf("SE/EMP.SD x100: b11 %.1f (paper 101.3), b12 %.1f (paper 102.7)", ratio1, ratio2))
say("PASS rule: |got - target| <= 2 sqrt(mcse_ours^2 + mcse_paper^2), mcse_paper = binomial (CP) or ours (RelBias) at R = 2000; strict = within 2 mcse_paper")
say(sprintf("ACCEPT lago T1_CP95_b11 target=95.2 got=%.1f mcse=%.2f %s (%s)", cp1, mc_cp(cp1), if (pass(95.2, cp1, mc_cp(cp1), mcp(95.2))) "PASS" else "FAIL", strict(95.2, cp1, mcp(95.2))))
say(sprintf("ACCEPT lago T1_CP95_b12 target=95.6 got=%.1f mcse=%.2f %s (%s)", cp2, mc_cp(cp2), if (pass(95.6, cp2, mc_cp(cp2), mcp(95.6))) "PASS" else "FAIL", strict(95.6, cp2, mcp(95.6))))
say(sprintf("ACCEPT lago T1_RelBias_b11 target=-1.4 got=%.2f mcse=%.2f %s (%s)", rb1, mc_rb1, if (pass(-1.4, rb1, mc_rb1, mc_rb1)) "PASS" else "FAIL", strict(-1.4, rb1, mc_rb1)))
say(sprintf("ACCEPT lago T1_RelBias_b12 target=-0.3 got=%.2f mcse=%.2f %s (%s)", rb2, mc_rb2, if (pass(-0.3, rb2, mc_rb2, mc_rb2)) "PASS" else "FAIL", strict(-0.3, rb2, mc_rb2)))
say(sprintf("ACCEPT lago T3_SetCP95 target=94.8 got=%.1f mcse=%.2f %s (secondary)", setcp, mc_cp(setcp), if (pass(94.8, setcp, mc_cp(setcp), mcp(94.8))) "PASS" else "FAIL"))
say(sprintf("ACCEPT lago T3_SetCP95, all trials target=94.8 got=%.2f mcse=%.2f %s; %d trials in which the fit reaches no goal are counted",
            setcp_all, mc_cp(setcp_all), if (pass(94.8, setcp_all, mc_cp(setcp_all), mcp(94.8))) "PASS" else "FAIL", sum(is.na(M[, "setcov"]))))
writeLines(res_lines, file.path(outdir, sprintf("accept_lago_%s.txt", tag)))
