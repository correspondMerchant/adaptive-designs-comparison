# accept_rarlisted.R -- acceptance test of rule_A_rarlisted in the paper's OWN setting.
# Target: Heath et al. (2020) Table 3 and text: with gamma = 0.05, true success 0.93 / 0.88 /
#   0.83 for the three combinations, N = 410, R0 = 0.4, interims after 150, 200, 250, 300, 350:
#   P(most patients randomized to the best combination) = 0.83; expected 137 patients on it (95% interval 56-190).
#   Paper: 7000 simulated trials. The paper's own goal is used (allocation by P(best); no goal dose).
# Pass criterion: |got - target| <= 2 * sqrt(mcse_got^2 + mcse_paper^2) + 0.005 (paper rounds to 2 decimals).
#   For the mean count the paper gives no MCSE; its SD is taken as (190 - 56) / 3.92 and the same rule is used
#   with rounding 0.5.
# Outcomes of every enrolled patient are observed at the next interim (24-hour assessment).
# The control arm (pC = 0.97) does not enter the allocation; it is simulated for completeness.
source("designs/base/rarlisted.R")
library(parallel)

base_seed <- 20200608L
reps <- 7000L
truth_act <- c(0.83, 0.93, 0.88)   # listed doses 0.25, 0.50, 0.75 carry 2-4, 3-3, 4-2 (best = 3-3, the middle)
best <- 2L
p_ctl <- 0.97
bounds <- c(0, 150, 200, 250, 300, 350, 410)

one_trial <- function(rep, opts) {
  set.seed(base_seed + rep)
  cfg <- modifyList(list(N = 410, p_goal = 0.6, max_safe = 1, doses = c(0.25, 0.5, 0.75), ctl_share = 0.4,
                         control_dose = 0, gamma = 0.05), opts)
  st <- rule_A_rarlisted$init(cfg)
  obs <- data.frame(id = integer(0), dose = numeric(0), dose2 = numeric(0), y = integer(0),
                    tox = integer(0), stage = integer(0))
  t0 <- proc.time()[["elapsed"]]; ndec <- 0
  for (j in seq_len(length(bounds) - 1L)) {
    n_next <- bounds[j + 1] - bounds[j]
    out <- rule_A_rarlisted$next_dose(obs, st, n_next, cfg); st <- out$state; ndec <- ndec + 1
    d <- out$dose
    p <- ifelse(d == 0, p_ctl, truth_act[match(d, cfg$doses)])
    obs <- rbind(obs, data.frame(id = bounds[j] + seq_len(n_next), dose = d, dose2 = NA,
                                 y = rbinom(n_next, 1, p), tox = 0L, stage = j))
  }
  tdec <- (proc.time()[["elapsed"]] - t0) / ndec
  n_arm <- vapply(cfg$doses, function(x) sum(obs$dose == x), numeric(1))
  c(n_best = n_arm[best], most_strict = as.numeric(n_arm[best] > max(n_arm[-best])),
    most_ties = as.numeric(n_arm[best] >= max(n_arm[-best])),
    sel_best = as.numeric(which.max(vapply(cfg$doses, function(x) mean(obs$y[obs$dose == x]), 1)) == best),
    n_act = sum(n_arm), t_dec = tdec)
}

run_variant <- function(label, opts, R = reps) {
  t0 <- proc.time()[["elapsed"]]
  res <- do.call(rbind, mclapply(seq_len(R), one_trial, opts = opts, mc.cores = 3))
  el <- proc.time()[["elapsed"]] - t0
  m <- colMeans(res)
  list(label = label, R = R, p_most = m[["most_strict"]],
       mcse_most = sqrt(m[["most_strict"]] * (1 - m[["most_strict"]]) / R),
       p_most_ties = m[["most_ties"]], n_best = m[["n_best"]], mcse_nbest = sd(res[, "n_best"]) / sqrt(R),
       q_nbest = quantile(res[, "n_best"], c(0.025, 0.975)), n_act = m[["n_act"]],
       ms_dec = 1000 * m[["t_dec"]], wall = el, sel_best = m[["sel_best"]])
}

variants <- list(
  list("main: Beta(1,1), quadrature", list(prior = c(1, 1))),
  list("Beta(0.5,0.5), quadrature", list(prior = c(0.5, 0.5))),
  list("Beta(1,1), 2000 posterior draws", list(prior = c(1, 1), n_draws = 2000L)),
  list("gamma = 0.15, Beta(1,1)", list(prior = c(1, 1), gamma = 0.15)),
  list("gamma = 0.30, Beta(1,1)", list(prior = c(1, 1), gamma = 0.30)))
out <- lapply(variants, function(v) run_variant(v[[1]], v[[2]], if (grepl("draws", v[[1]])) 3000L else reps))

cat(sprintf("base_seed=%d  truths(2-4,3-3,4-2)=%s  N=410 R0=0.4 interims 150..350\n", base_seed,
            paste(truth_act, collapse = "/")))
for (o in out) cat(sprintf(paste0("%-34s R=%d P(most)=%.4f (mcse %.4f; ties-incl %.4f)  n_best=%.1f (mcse %.2f; ",
                                  "95%% %d-%d)  n_active=%.1f  ms/decision=%.2f  wall=%.0fs\n"),
                           o$label, o$R, o$p_most, o$mcse_most, o$p_most_ties, o$n_best, o$mcse_nbest,
                           as.integer(o$q_nbest[1]), as.integer(o$q_nbest[2]), o$n_act, o$ms_dec, o$wall))

m <- out[[1]]
mcse_paper <- sqrt(0.83 * 0.17 / 7000)
tol_p <- 2 * sqrt(m$mcse_most^2 + mcse_paper^2) + 0.005
sd_paper <- (190 - 56) / 3.92
tol_n <- 2 * sqrt(m$mcse_nbest^2 + sd_paper^2 / 7000) + 0.5
pass_p <- abs(m$p_most - 0.83) <= tol_p
pass_n <- abs(m$n_best - 137) <= tol_n
cat(sprintf("ACCEPT rarlisted target=0.83 got=%.4f mcse=%.4f tol=%.4f %s\n", m$p_most, m$mcse_most, tol_p,
            if (pass_p) "PASS" else "FAIL"))
cat(sprintf("ACCEPT rarlisted target=137 got=%.1f mcse=%.2f tol=%.2f %s\n", m$n_best, m$mcse_nbest, tol_n,
            if (pass_n) "PASS" else "FAIL"))
saveRDS(list(base_seed = base_seed, out = out, pass = c(p_most = pass_p, n_best = pass_n)),
        "designs/base/accept_rarlisted_out.rds")
