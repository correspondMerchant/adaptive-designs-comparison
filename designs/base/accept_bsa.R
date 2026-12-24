# accept_bsa.R -- acceptance of rule_A_bsa in the paper's OWN setting (Xu, Zhang, Mu 2022).
# (1) Deterministic unit test, worked example: alpha = 0.2, s = 3, doses 0.015 ... 0.96; after cohort 6
#     the local data on (2/3, 1] are 0.75 (0/3) and 0.96 (1/3); paper E(theta | D6) = 0.729, then 0.776, 0.760,
#     0.791, 0.814 after cohorts 7-10 (outcomes 0, 1, 0, 0 events at 0.75). Also checks the quadrature against an
#     exact 1-D integration of Xu et al. (2020) eq. (16), and that the decision path stays at dose 5.
# (2) Fixed scenarios 11-20 (Yan et al. 2017 Table, alpha = 0.3), doses 0.1, 0.3, 0.5, 0.7, 0.9, s = 3, N = 30 in
#     cohorts of 3, start d1: average PCS, paper 62.5% with 10,000 replicates.
# Usage: Rscript --no-init-file designs/base/accept_bsa.R [nrep] [base_seed]
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args) >= 1) as.integer(args[1]) else 2000L
base_seed <- if (length(args) >= 2) as.integer(args[2]) else 20221006L
source("designs/base/bsa.R")
suppressMessages(library(parallel))
t_start <- Sys.time()

## ---- (1) unit test ----
eq16_mean <- function(x, y, a, v0, v1, lo = 0, hi = 1) {
  s <- 1 / (v1 - v0); th0 <- (1 - a) * v0 + a * v1
  dens <- function(th) vapply(th, function(t) {
    e <- if (t <= th0) (1 - a) / (s * (v1 - t)) else a / (s * (t - v0))
    aa <- 1 - y + (2 * y - 1) * a; bb <- s * (2 * y - 1) * (x - t)
    d <- 1
    for (i in seq_along(aa)) d <- c(d * aa[i], 0) + c(0, d * bb[i])
    r <- seq_along(d) - 1
    sum(d * e^(r + 2) / (r + 2))
  }, 0)
  br <- sort(unique(c(lo, hi, th0[th0 > lo & th0 < hi])))
  num <- den <- 0
  for (j in seq_len(length(br) - 1)) {
    num <- num + integrate(function(t) t * dens(t), br[j], br[j + 1], rel.tol = 1e-10)$value
    den <- den + integrate(dens, br[j], br[j + 1], rel.tol = 1e-10)$value
  }
  num / den
}
ex_lev <- c(0.015, 0.20, 0.405, 0.54, 0.75, 0.96)
cfg_ex <- list(goal = "own", alpha = 0.2, levels = ex_lev, bsa_s = 3)
op_ex <- bsa_opts(cfg_ex)
paper <- c(0.729, 0.776, 0.760, 0.791, 0.814)
mk_obs <- function(n75, e75) {
  d <- c(rep(ex_lev[1:4], each = 3), rep(0.75, n75), rep(0.96, 3))
  tox <- c(rep(0, 12), rep(1, e75), rep(0, n75 - e75), 1, 0, 0)
  data.frame(id = seq_along(d), dose = d, dose2 = NA, y = NA, tox = tox, stage = 1)
}
Z <- list(c(3, 0), c(6, 0), c(9, 1), c(12, 1), c(15, 1))
k_now <- c(6, 5, 5, 5, 5)  # current dose index when the posterior is computed (path 1..6,5,5,5,5)
got <- exact <- numeric(5); nxt <- integer(5)
for (j in 1:5) {
  ob <- mk_obs(Z[[j]][1], Z[[j]][2])
  dz <- bsa_decide(ob, k_now[j], op_ex)
  nxt[j] <- dz$k
  inb <- ob$dose > 2/3
  # posterior mean computed directly (after cohort 10 the Wald check, m_5 = 15 >= 12, pre-empts the Bayes step)
  got[j] <- bsa_post_mean(c(0.75, 0.96), c(sum(ob$dose == 0.75), 3), c(sum(ob$tox[ob$dose == 0.75]), 1),
                          0.2, 2/3, 1)
  exact[j] <- eq16_mean(ob$dose[inb], ob$tox[inb], 0.2, 2/3, 1)
}
cat("Unit test, worked example (alpha 0.2, theta truncated to (0,1)):\n")
cat(sprintf("  cohort %2d: paper %.3f  quadrature %.4f  exact eq16 %.4f  next dose level %d\n",
            6:10, paper, got, exact, nxt), sep = "")
quad_ok <- max(abs(got - exact)) < 0.002
path_ok <- all(nxt[1:4] == 5)
unit_ok <- abs(got[1] - 0.729) <= 0.0005 + 0.002
cat(sprintf("ACCEPT bsa_unit target=0.729 got=%.4f mcse=0 (deterministic) %s\n", got[1],
            if (unit_ok) "PASS" else "FAIL"))
cat(sprintf("  quadrature vs exact eq16 max diff %.5f (%s); decisions stay at dose 5 after cohorts 6-10: %s\n",
            max(abs(got - exact)), if (quad_ok) "ok" else "BAD", path_ok))
# diagnostic: target value that reproduces all five printed means
af <- uniroot(function(a) eq16_mean(c(0.75, 0.75, 0.75, 0.96, 0.96, 0.96), c(0, 0, 0, 1, 0, 0), a, 2/3, 1) - 0.729,
              c(0.2, 0.3))$root
cat(sprintf("  diagnostic: alpha = %.4f in the same formula gives 0.729 after cohort 6\n", af))

## ---- (2) fixed scenarios 11-20 ----
sc <- rbind(
  c(0.30, 0.36, 0.42, 0.45, 0.46), c(0.30, 0.40, 0.55, 0.60, 0.70), c(0.08, 0.30, 0.38, 0.42, 0.52),
  c(0.13, 0.30, 0.42, 0.50, 0.80), c(0.04, 0.07, 0.30, 0.35, 0.42), c(0.01, 0.12, 0.30, 0.41, 0.55),
  c(0.06, 0.07, 0.12, 0.30, 0.40), c(0.02, 0.05, 0.16, 0.30, 0.36), c(0.01, 0.02, 0.04, 0.06, 0.30),
  c(0.06, 0.07, 0.08, 0.12, 0.30))
rownames(sc) <- 11:20
lev <- c(0.1, 0.3, 0.5, 0.7, 0.9)
cfg_own <- list(goal = "own", alpha = 0.3, levels = lev, bsa_s = 3, N = 30, cohort = 3)
one_trial <- function(p, seed) {
  set.seed(seed)
  st <- rule_A_bsa$init(cfg_own); obs <- NULL
  for (cc in 1:(cfg_own$N / cfg_own$cohort)) {
    nd <- rule_A_bsa$next_dose(obs, st, 3, cfg_own); st <- nd$state
    if (isTRUE(st$stopped)) break
    k <- match(nd$dose[1], lev)
    tx <- rbinom(3, 1, p[k])
    obs <- rbind(obs, data.frame(id = (if (is.null(obs)) 0L else nrow(obs)) + 1:3, dose = nd$dose, dose2 = NA,
                                 y = NA, tox = tx, stage = 1))
  }
  rc <- rule_A_bsa$recommend(obs, st, cfg_own)
  c(rec = if (is.na(rc$dose)) 0 else match(rc$dose, lev), n = nrow(obs), dlt = sum(obs$tox),
    above = NA, stop = isTRUE(st$stopped) || is.na(rc$dose))
}
res <- list()
for (i in seq_len(nrow(sc))) {
  p <- sc[i, ]; mtd <- which.min(abs(p - 0.3))
  seeds <- base_seed + 100000L * i + seq_len(nrep)
  out <- do.call(rbind, mclapply(seeds, function(sd) one_trial(p, sd), mc.cores = 3))
  pcs <- mean(out[, "rec"] == mtd)
  res[[i]] <- data.frame(sc = 10 + i, mtd = mtd, pcs = pcs, mcse = sqrt(pcs * (1 - pcs) / nrep),
                         dlt = mean(out[, "dlt"]), stop = mean(out[, "stop"]))
}
res <- do.call(rbind, res)
cat(sprintf("\nFixed scenarios 11-20, alpha 0.3, N 30, nrep %d per scenario, base seed %d\n", nrep, base_seed))
print(within(res, { pcs <- round(100 * pcs, 1); mcse <- round(100 * mcse, 2); dlt <- round(dlt, 2) }),
      row.names = FALSE)
avg <- mean(res$pcs); mc <- sqrt(sum(res$mcse^2)) / nrow(res)
pass <- abs(avg - 0.625) <= 2 * mc
cat(sprintf("ACCEPT bsa target=62.5 got=%.2f mcse=%.2f %s (|diff| <= 2 MCSE; paper's own MCSE at 10,000 reps ~0.15)\n",
            100 * avg, 100 * mc, if (pass) "PASS" else "FAIL"))
el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
cat(sprintf("run time %.1f s total; %.2f ms per trial (3 cores)\n", el, 1000 * el / (nrep * nrow(sc))))
saveRDS(list(res = res, unit = data.frame(paper, got, exact, nxt), base_seed = base_seed, nrep = nrep),
        sprintf("designs/base/accept_bsa_%d.rds", nrep))
