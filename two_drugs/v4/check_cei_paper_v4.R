# check_cei_paper_v4.R (V4 item T5; a copy of designs/base/accept_cei.R with the output path and the core count
#   as arguments; the trial code is designs/base/cei.R, unchanged) -- acceptance test of cei.R in the paper's OWN setting (stratified, paper's own goal).
# Part 1: Table 1 true optima of the OSA example: z1 = 0 at (2.5, 75) mg, f = -7.68, g = 1.29;
#   z1 = 1 at (5, 75) mg, f = -13.20, g = 1.63 (aroxybutynin standardized by 10 mg, atomoxetine by 100 mg;
#    Also the simulation-study optima of Table 1 from the Figure 1 grids.
# Part 2 (PRIMARY target fixed before running): OSA design, delta = -1 (no early stopping), N = 120, r = 2 per
#   stratum per time point, rho = 0.5, g0 = 1.5, g1 = 2, OSA priors (eq. 14) and prior means (Figure 3 C/D):
#   PCS in the severe stratum z1 = 1 = 0.77. The paper's MCSE is the binomial one from 1000
#   replicates. PASS if |got - 0.77| <= 2 * sqrt(mcse_paper^2 + mcse_got^2). Secondary: PCS z1 = 0 (0.48),
#   joint PCS (0.40), PTS <= 0.20 (the paper's numbers are rounded to whole percent).
# Usage: Rscript --no-init-file two_drugs/v4/check_cei_paper_v4.R [R] [S0] [cores]   (V4: 1000 2000 4)
library(parallel)
source("designs/base/cei.R")
args <- commandArgs(TRUE); R <- if (length(args)) as.integer(args[1]) else 1000L
S0 <- if (length(args) > 1) as.integer(args[2]) else 500L   # importance draws (sensitivity: 2000)
tag <- if (S0 == 500L) "" else paste0("_S0_", S0)
base_seed <- 20260131L
G <- cei_osa$G
cat("Part 1: true optima (OSA, Table 1)\n")
opt <- list()
for (k in 1:2) {
  fv <- cei_osa$f(G[, 1], G[, 2], k - 1); gv <- cei_osa$g(G[, 1], G[, 2], k - 1)
  o <- cei_true_opt(fv, gv, cei_osa$gdag[k], G); opt[[k]] <- o
  cat(sprintf("  z1=%d: d_opt=(%.1f mg, %.0f mg) f=%.2f g=%.2f  toxic cells=%d\n", k - 1, 10 * o$d[1], 100 * o$d[2],
              o$f, o$g, sum(gv > cei_osa$gdag[k])))
}
p1 <- abs(round(opt[[1]]$f, 2) - (-7.68)) < 0.006 && abs(round(opt[[2]]$f, 2) - (-13.20)) < 0.011 &&
  all(opt[[1]]$d == c(0.25, 0.75)) && all(opt[[2]]$d == c(0.5, 0.75))
cat(sprintf("ACCEPT cei_optima target=-7.68/-13.20 got=%.2f/%.2f %s\n", opt[[1]]$f, opt[[2]]$f, if (p1) "PASS" else "FAIL"))
cat("  simulation-study optima (Table 1): z1 = 1 by (h_e, h_t); z1 = 0 always h_e(1), h_t(1)\n")
for (e in 1:3) for (tt in 1:3) {
  o <- cei_true_opt(cei_sim_truth$he[[e]], cei_sim_truth$ht[[tt]], 6, cei_sim_truth$G)
  cat(sprintf("    he(%d) ht(%d): (%.2f, %.2f) f=%.1f g=%.1f\n", e, tt, o$d[1], o$d[2], o$f, o$g))
}

cat(sprintf("Part 2: OSA design, delta=-1, R=%d replicates, S0=%d, base_seed=%d\n", R, S0, base_seed))
t0 <- proc.time()[3]
sims <- mclapply(seq_len(R), function(r) {
  tt <- proc.time()[3]
  o <- cei_paper_trial(base_seed + r, S0 = S0)
  c(rec0 = o$rec[1], rec1 = o$rec[2], n0 = o$n[1], n1 = o$n[2], essf = o$ess[1], essg = o$ess[2],
    sec = unname(proc.time()[3] - tt))
}, mc.cores = if (length(args) > 2) as.integer(args[3]) else 3L)
sims <- do.call(rbind, sims)
el <- proc.time()[3] - t0
gv <- list(cei_osa$g(G[, 1], G[, 2], 0), cei_osa$g(G[, 1], G[, 2], 1))
cs0 <- sims[, "rec0"] == opt[[1]]$j; cs1 <- sims[, "rec1"] == opt[[2]]$j
ts0 <- gv[[1]][sims[, "rec0"]] > 1.5; ts1 <- gv[[2]][sims[, "rec1"]] > 2
se <- function(x) sd(x) / sqrt(length(x))
res <- data.frame(measure = c("PCS z1=1", "PCS z1=0", "PCS joint", "PTS z1=1", "PTS z1=0"),
                  paper = c(0.77, 0.48, 0.40, NA, NA),
                  got = c(mean(cs1), mean(cs0), mean(cs0 & cs1), mean(ts1), mean(ts0)),
                  mcse = c(se(cs1), se(cs0), se(cs0 & cs1), se(ts1), se(ts0)))
res$mcse_paper <- sqrt(res$paper * (1 - res$paper) / 1000)
res$z <- (res$got - res$paper) / sqrt(res$mcse^2 + res$mcse_paper^2)
print(format(res, digits = 3), row.names = FALSE)
cat("  selection table z1=1 (share by grid cell, d1 mg x d2 mg):\n")
tab <- table(factor(sims[, "rec1"], levels = 1:25)) / R
print(round(matrix(tab, 5, 5, dimnames = list(d2 = 100 * unique(G[, 2]), d1 = 10 * unique(G[, 1]))), 3))
cat("  selection table z1=0:\n")
tab <- table(factor(sims[, "rec0"], levels = 1:25)) / R
print(round(matrix(tab, 5, 5, dimnames = list(d2 = 100 * unique(G[, 2]), d1 = 10 * unique(G[, 1]))), 3))
cat(sprintf("  mean n per stratum %.1f / %.1f; final ESS f %.0f g %.0f (of %d); sec/trial %.2f; wall %.0f s\n",
            mean(sims[, "n0"]), mean(sims[, "n1"]), mean(sims[, "essf"]), mean(sims[, "essg"]), S0,
            mean(sims[, "sec"]), el))
saveRDS(list(sims = sims, res = res, base_seed = base_seed, R = R, S0 = S0), paste0("two_drugs/v4/out/check_cei_paper_v4", tag, "_R", R, ".rds"))
p <- res[1, ]
cat(sprintf("ACCEPT cei target=%.2f (PCS severe z1=1, OSA delta=-1, paper 1000 reps, mcse %.4f) got=%.4f (R=%d) mcse=%.4f |z|=%.2f %s\n",
            p$paper, p$mcse_paper, p$got, R, p$mcse, abs(p$z), if (abs(p$z) <= 2) "PASS" else "FAIL"))
