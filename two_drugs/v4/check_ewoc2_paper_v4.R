## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## check_ewoc2_paper_v4.R -- acceptance test for rule_A_ewoc2 in the paper's OWN setting.
## Target: Jimenez & Tighiouart (2022) Table 2, toxicity scenario 1 / efficacy scenario 1, H0: average DLT rate
## 0.333 (1000 trials; authors' saved output gives 0.3348, trial-level MCSE 0.0010).
## Setting (parameters_declaration.R): rho00 = 1e-7, rho01 = rho10 = 0.3, a3 = 2; b = (-6.3, 2, 4.3, 10, 0, 0);
## theta_Z = 1/3, N1 = N2 = 30, stage I pairs from (0,0), stage II cohorts of 5, outcomes known before the next
## cohort (as in the authors' simulation), independent toxicity and efficacy (corr = 0). The rule runs in mode
## "paper" (theta_Z 1/3, start (0,0), no clipping). Average DLT rate = pooled mean of Z over all 60 x J patients.
## PASS if |got - target| <= 2 * sqrt(mcse_ours^2 + mcse_paper^2), mcse_paper = 0.0010 (binomial-trial level from
## the saved 1000-trial output). Usage: Rscript --no-init-file two_drugs/v4/check_ewoc2_paper_v4.R [J] [cores]
## V4 (item T3, check against the paper with the T3 computation): copy of two_drugs/v4/check_ewoc2_paper_v4.R; designs/base/ewoc2.R is
## unchanged. Argument 4 = P: 0 = the original sizes (toxicity 100000 prior draws, fallback 40000 at ESS < 2000;
## efficacy 4 rounds of 2000); 1 = the T3 sizes for every decision of the trial (paper mode): toxicity 320000 prior
## draws, fallback 160000 at ESS < 8000; efficacy 4 rounds of 20000 (80,000 draws, the T3 final K).
## Outputs under two_drugs/v4/out/. Usage: Rscript --no-init-file two_drugs/v4/check_ewoc2_paper_v4.R J cores 1 P
source("designs/base/ewoc2.R")
args <- commandArgs(TRUE)
J <- if (length(args) >= 1) as.integer(args[1]) else 1000
cores <- if (length(args) >= 2) as.integer(args[2]) else 3L
## code_outcome = 1 (default): outcomes generated as in the authors' trial_simulation.R, where from stage I pair 3
## on the SECOND patient's (Z, E) is drawn at the dose of patient 2c-2 (L145-L147: x = X[2*c1-2], y = Y[2*c1-2])
## while the recorded dose is the new one; Table 2 was produced by that code. 0 = outcome at the patient's own dose.
code_outcome <- if (length(args) >= 3) as.integer(args[3]) else 1L
Pbig <- if (length(args) >= 4) as.integer(args[4]) else 0L
post_sizes <- if (Pbig > 0) list(M_tox = 320000, ess_min = 8000, M_adapt = 160000, K_eff = 20000, eff_iter = 4) else list()
trial_dir <- sprintf("two_drugs/v4/out/check_ewoc2_paper_trials_c%d_P%d", code_outcome, Pbig)
dir.create(trial_dir, showWarnings = FALSE)
base_seed <- 20221483
tru <- list(r00 = 1e-7, r01 = 0.3, r10 = 0.3, a3 = 2, b = c(-6.3, 2, 4.3, 10, 0, 0))
ptox <- function(x, y) pnorm(qnorm(tru$r00) + (qnorm(tru$r10) - qnorm(tru$r00)) * x +
                               (qnorm(tru$r01) - qnorm(tru$r00)) * y + tru$a3 * x * y)
presp <- function(x, y) peff_b(tru$b, x, y)

one_trial <- function(rep) {
  set.seed(base_seed + rep)
  cfg <- list(N = 60, ewoc2 = c(list(mode = "paper", seed = base_seed + rep), post_sizes))
  st <- rule_A_ewoc2$init(cfg)
  obs <- data.frame(id = integer(0), dose = numeric(0), dose2 = numeric(0), y = integer(0), tox = integer(0),
                    stage = integer(0))
  t0 <- proc.time()[3]; nd <- 0
  while (nrow(obs) < 60) {
    n_next <- rule_A_ewoc2$cohort_size(st, cfg)
    r <- rule_A_ewoc2$next_dose(obs, st, n_next, cfg); st <- r$state; nd <- nd + 1
    gx <- r$dose; gy <- r$dose2; k <- nrow(obs)
    if (code_outcome == 1L && n_next == 2 && k >= 4 && k < 30) { gx[2] <- obs$dose[k]; gy[2] <- obs$dose2[k] }
    z <- as.integer(runif(n_next) < ptox(gx, gy))
    e <- as.integer(runif(n_next) < presp(gx, gy))
    obs <- rbind(obs, data.frame(id = nrow(obs) + seq_len(n_next), dose = r$dose, dose2 = r$dose2, y = e, tox = z,
                                 stage = ifelse(nrow(obs) < 30, 1L, 2L)))
  }
  rc <- rule_A_ewoc2$recommend(obs, st, cfg)
  if (rep <= 300) saveRDS(obs, sprintf("%s/trial_%04d.rds", trial_dir, rep))
  tt <- unname(proc.time()[3] - t0)
  c(dlt = mean(obs$tox), dlt1 = mean(obs$tox[1:30]), dlt2 = mean(obs$tox[31:60]),
    pt1 = mean(ptox(obs$dose[1:30], obs$dose2[1:30])), pt2 = mean(ptox(obs$dose[31:60], obs$dose2[31:60])),
    pp = rc$state$paper$max_pp, xo = rc$dose, alloc = mean(presp(obs$dose[31:60], obs$dose2[31:60]) > 0.15),
    time = tt, ms_per_dec = 1000 * tt / (nd + 1))
}
t_all <- proc.time()[3]
out <- parallel::mclapply(seq_len(J), function(i) tryCatch(one_trial(i), error = function(err) {
  message("rep ", i, ": ", conditionMessage(err)); setNames(rep(NA_real_, 10), c("dlt", "dlt1", "dlt2", "pt1", "pt2",
    "pp", "xo", "alloc", "time", "ms_per_dec")) }), mc.cores = cores)
R <- do.call(rbind, out)
t_all <- proc.time()[3] - t_all
ok <- complete.cases(R[, "dlt"])
R <- R[ok, , drop = FALSE]
saveRDS(list(R = R, base_seed = base_seed, J = J, post_sizes = post_sizes), sprintf("two_drugs/v4/out/check_ewoc2_paper_J%d_P%d.rds", J, Pbig))
got <- mean(R[, "dlt"]); mcse <- sd(R[, "dlt"]) / sqrt(nrow(R))
target <- 0.333; mcse_paper <- 0.0010
tol <- 2 * sqrt(mcse^2 + mcse_paper^2)
cat(sprintf("trials %d (failed %d), base seed %d, wall %.0f s on %d cores\n", nrow(R), sum(!ok), base_seed, t_all, cores))
cat(sprintf("time per trial %.2f s (single core), per decision %.0f ms\n", mean(R[, "time"]), mean(R[, "ms_per_dec"])))
cat(sprintf("DLT rate stage I %.4f, stage II %.4f; mean true P(DLT) stage I %.4f, stage II %.4f\n",
            mean(R[, "dlt1"]), mean(R[, "dlt2"]), mean(R[, "pt1"]), mean(R[, "pt2"])))
cat(sprintf("authors' saved JAGS output (same scenario): DLT 0.3348, stage I 0.2755, stage II 0.3940\n"))
cat(sprintf("stage II share on true piE > 0.15: %.3f; mean max P(piE > 0.15): %.3f; rejection at delta_u 0.9: %.3f\n",
            mean(R[, "alloc"]), mean(R[, "pp"]), mean(R[, "pp"] >= 0.9)))
cat(sprintf("ACCEPT ewoc2 target=%.3f got=%.4f mcse=%.4f %s\n", target, got, mcse,
            if (abs(got - target) <= tol) "PASS" else "FAIL"))
