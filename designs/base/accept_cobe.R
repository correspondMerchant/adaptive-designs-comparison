## Origin: ported from https://github.com/ISIDLSHTM/CoBeDOA (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:1838. The full notice is in THIRD_PARTY_NOTICES.md.
# accept_cobe.R -- acceptance test for rule_A_cobe in the paper's OWN setting.
# Setting (Running/Objective_1/simulate.py L22-L52): objective 1, maximize efficacy, grid 0..1 by
# 0.01, cohorts of 6, 50 cohorts (300 participants), l = 0.2, Beta(1,1), Thompson sampling, final
# pick = argmax of the Beta medians; true curves rebuilt by cobe_env.R (exact match to stored values).
# Reference: authors' stored results, CoBeDOA_Data-main/__Objective_1_Database.db, method 'CoBe',
#   100 trials per scenario, column actual_utility_at_predicted (= true efficacy at the predicted
#   optimal dose) at individual_number 299 (after the 50th cohort). Extracted by cobe_db_extract.py.
# PRIMARY target (fixed before running): scenario 3 (gently peaking), n = 300. PASS if
#   |got - target| <= 2 * sqrt(mcse_ref^2 + mcse_got^2). Secondary: all 7 scenarios at n = 30, 90, 300.
library(parallel)
source("designs/base/cobe.R"); source("designs/base/cobe_env.R")
base_seed <- 20221109; R <- 1000; ncoh <- 50; coh <- 6
cfg <- list(p_goal = 0.6, grid = seq(0, 1, by = 0.01), cohort = coh, cobe_utility = "max_eff",
            cobe_l = 0.2, max_safe = 1)
looks <- c(30, 90, 300)
run_trial <- function(env, seed) {
  set.seed(seed)
  obs <- data.frame(id = integer(0), dose = numeric(0), dose2 = numeric(0), y = integer(0),
                    tox = integer(0), stage = integer(0))
  st <- rule_A_cobe$init(cfg); res <- numeric(length(looks)); t0 <- proc.time()[3]
  for (k in seq_len(ncoh)) {
    nd <- rule_A_cobe$next_dose(obs, st, coh, cfg); st <- nd$state
    p <- env$eff[match(round(nd$dose, 6), round(env$dose, 6))]
    y <- as.integer(runif(coh) < p)
    obs <- rbind(obs, data.frame(id = nrow(obs) + 1:coh, dose = nd$dose, dose2 = NA, y = y, tox = 0L, stage = k))
    if ((k * coh) %in% looks) {
      d <- rule_A_cobe$recommend(obs, st, cfg)$dose
      res[match(k * coh, looks)] <- env$eff[match(round(d, 6), round(env$dose, 6))]
    }
  }
  c(res, time = unname(proc.time()[3] - t0))
}
ref <- read.csv("designs/base/cobe_ref/Objective_1_cobe_individuals.csv", stringsAsFactors = FALSE)
out <- NULL
for (k in 1:7) {
  env <- cobe_env1(k)
  sims <- do.call(rbind, mclapply(seq_len(R), function(r) run_trial(env, base_seed + 10000 * k + r), mc.cores = 3))
  for (j in seq_along(looks)) {
    rr <- ref$util_at_pred[ref$env == paste0("Environment_", k) & ref$ind == looks[j] - 1]
    out <- rbind(out, data.frame(env = k, n = looks[j], ref = mean(rr), ref_se = sd(rr) / sqrt(length(rr)),
                                 n_ref = length(rr), got = mean(sims[, j]), got_se = sd(sims[, j]) / sqrt(R),
                                 sec_per_trial = mean(sims[, "time"])))
  }
}
out$z <- (out$got - out$ref) / sqrt(out$ref_se^2 + out$got_se^2)
out$pass <- abs(out$z) <= 2
write.csv(out, "designs/base/accept_cobe_results.csv", row.names = FALSE)
print(format(out, digits = 4), row.names = FALSE)
cat(sprintf("secondary: %d of %d scenario/look checks within 2 MCSE (|z|<=2); base_seed=%d, R=%d per scenario\n",
            sum(out$pass), nrow(out), base_seed, R))
p <- out[out$env == 3 & out$n == 300, ]
mc <- sqrt(p$ref_se^2 + p$got_se^2)
cat(sprintf("ACCEPT cobe target=%.4f (authors' db, 100 trials, se %.4f) got=%.4f (R=%d, se %.4f) mcse=%.4f |diff|/mcse=%.2f %s\n",
            p$ref, p$ref_se, p$got, R, p$got_se, mc, abs(p$z), if (p$pass) "PASS" else "FAIL"))
cat(sprintf("run time per 300-patient trial (101-dose grid): %.3f s\n", mean(out$sec_per_trial)))
