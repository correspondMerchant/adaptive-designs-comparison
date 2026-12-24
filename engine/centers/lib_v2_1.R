# lib_v2_1.R -- Set B V2.1 layer. The V2 engine, truth and rule files are
# used unchanged; this file only adds the V2.1 scoring, a job runner over 6 PSOCK workers and the summaries.
#
# Main decision = SELECTION: the rule's own recommend (a package, or none). For every trial:
#   sel_any      a package is selected;                     sel_none = no package selected
#   sel_correct  selected AND p_true(sel) in [p_goal, p_goal + 0.05] AND cost(sel) <= 1.10 x true cheapest cost
#   sel_costly   selected AND p_true(sel) >= p_goal AND not correct (too costly)
#   sel_short    selected AND p_true(sel) < p_goal (short)
#   false_sel    selected in a scenario where no package reaches the goal (BS0, BS7, BSc0)
# Secondary = CONFIRMED GO: selection AND the trial engine's CR2 test of intervention vs concurrent control centers
#   (logistic y ~ int + factor(stage) + z, CR2 by centre, Satterthwaite t) one-sided p < alpha, alpha = 0.025 in the
#   main design and 0.020 in the large design (the large-design test is slightly liberal at 0.025: 0.030-0.036 under
#   BS0, ). conf_go, conf_go_correct (confirmed go with a correct selection),
#   conf_false_go (confirmed go in BS0/BS7/BSc0).
# P(phase III success) at the selected package (secondary): a two-arm cluster-randomized phase III trial of the
#   selected package against usual care, J centers per arm (J sized for 80% power at exactly the goal, 0.60 vs 0.25,
#   at ICC 0.10: PH3$J), mean 100 births enrolled per center (CV 0.6), 10%
#   dropout, one-sided 0.025, normal approximation with design effect 1 + ((1 + CV^2) m - 1) ICC (m = 90 observed per
#   centre, ICC = the scenario's ICC), true rates p_true(sel) (roll-out value; BS9 includes the fidelity loss) vs the
#   control rate 0.25. ph3 = P(selection and phase III success) (0 when nothing is selected); ph3_given_sel = mean
#   power over trials with a selection.
# Unsafe share: Set B has no unsafe levels; recorded as NA ("not applicable") for every rule.
# LAGO rules: cfg$n_stages = cfg$tune$n_stages (the V2 engine reads the stage count from cfg).
# Common random numbers: replicate i uses seed base + i for every rule (base 20261206 for reporting runs,
#   20261206 + 900000 for calibration).
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
source("engine/centers/run_v2.R")
RULE_FILES_V21 <- c("designs/base/lago_v2.R", "designs/base/rarlisted_v2.R")
for (f in RULE_FILES_V21) sys.source(f, envir = globalenv())
OUT_V21 <- "engine/centers/out_v2_1"
dir.create(file.path(OUT_V21, "rows"), showWarnings = FALSE, recursive = TRUE)
BASE_SEED <- 20261206
CAL_SEED_V21 <- 20261206 + 900000
ALPHA_V21 <- c(main = 0.025, large = 0.020)
RULES_V21 <- c(B1 = "rule_B_fixed", B2 = "rule_B_factorial", B2m = "rule_B_most", B3 = "rule_B_lago",
               `B3-2` = "rule_B_lago2", B3t = "rule_B_lago_t", B5 = "rule_B_rarlisted")
LAGO_OBJ <- c("rule_B_lago", "rule_B_lago2", "rule_B_lago_t")
PH3 <- list(m_enrolled = 100, cv = 0.6, dropout = 0.10, alpha = 0.025, power = 0.80, icc = 0.10)
ph3_se2 <- function(p1, icc, p0 = P_CTL) {      # variance of the difference x J (centers per arm)
  m <- PH3$m_enrolled * (1 - PH3$dropout); de <- 1 + ((1 + PH3$cv^2) * m - 1) * icc
  (p1 * (1 - p1) + p0 * (1 - p0)) * de / m
}
# centers per arm: 80% power at exactly the goal (0.60 vs 0.25) at ICC 0.10, so the phase III trial is
# informative about selections that fall short of the goal (a larger trial has power ~1 at every package >= 0.45)
PH3$J <- ceiling(ph3_se2(P_GOAL, PH3$icc) * (qnorm(1 - PH3$alpha) + qnorm(PH3$power))^2 / (P_GOAL - P_CTL)^2)

ph3_power <- function(p1, icc, p0 = P_CTL, J = PH3$J) {
  se <- sqrt(ph3_se2(p1, icc, p0) / J)
  ifelse(is.na(p1), NA_real_, pnorm((p1 - p0) / se - qnorm(1 - PH3$alpha)))
}

cfg_for <- function(design, tune, obj) {
  cfg <- do.call(default_cfg_B_v2, DESIGNS_V2[[design]])
  cfg$alpha_1s <- ALPHA_V21[[design]]
  cfg$tune <- tune
  if (obj %in% LAGO_OBJ && !is.null(tune$n_stages)) cfg$n_stages <- as.integer(tune$n_stages)
  cfg
}

# one chunk = one cell (rule object, tune, scenario, design, icc) x a vector of seeds; runs on a worker
run_chunk_v21 <- function(job) {
  if (!exists(".S21") || !identical(.S21$icc, job$icc))
    .S21 <<- list(icc = job$icc, S = scenarios_B_v2(icc = job$icc))
  rule <- get(job$obj, envir = globalenv()); cfg <- cfg_for(job$design, job$tune, job$obj)
  tr <- .S21$S[[job$scen]]
  rows <- lapply(job$seeds, function(s) tryCatch(as.data.frame(run_trial_v2(rule, tr, cfg, s)), error = function(e) NULL))
  bad <- vapply(rows, is.null, TRUE)
  R <- if (any(!bad)) do.call(rbind, rows[!bad]) else NULL
  list(id = job$id, R = R, failed = sum(bad), K = cfg$n_stages, alpha = cfg$alpha_1s)
}

make_cl_v21 <- function(cores = 6) {
  cl <- makePSOCKcluster(cores)
  clusterEvalQ(cl, { source("engine/centers/lib_v2_1.R"); NULL })
  cl
}

# cells: data.frame-like list of lists with obj, label, tune, scen, design, icc, n, base; returns list of rows per cell
run_cells_v21 <- function(cl, cells, chunk = 50, log = TRUE) {
  jobs <- list()
  for (ci in seq_along(cells)) {
    c0 <- cells[[ci]]; sd <- c0$base + seq_len(c0$n)
    sp <- split(sd, ceiling(seq_along(sd) / chunk))
    for (s in sp) jobs[[length(jobs) + 1]] <- list(id = ci, obj = c0$obj, tune = c0$tune, scen = c0$scen,
                                                     design = c0$design, icc = c0$icc, seeds = s)
  }
  t0 <- proc.time()[["elapsed"]]
  res <- parLapplyLB(cl, jobs, run_chunk_v21)
  el <- proc.time()[["elapsed"]] - t0
  out <- vector("list", length(cells))
  for (ci in seq_along(cells)) {
    rr <- res[vapply(res, function(r) r$id == ci, TRUE)]
    R <- do.call(rbind, lapply(rr, `[[`, "R"))
    R <- R[order(R$seed), , drop = FALSE]
    attr(R, "failed") <- sum(vapply(rr, `[[`, 0, "failed")); attr(R, "K") <- rr[[1]]$K; attr(R, "alpha") <- rr[[1]]$alpha
    out[[ci]] <- R
  }
  if (log) cat(sprintf("  %d cells, %d trials, %.0f s wall\n", length(cells), sum(vapply(cells, `[[`, 0, "n")), el))
  attr(out, "elapsed") <- el
  out
}

# V2.1 per-trial scoring from the engine rows
score_v21 <- function(R, truth, alpha, icc) {
  sel <- !R$rec_na
  pt <- R$p_true_rec; cr <- R$cost_ratio
  g <- truth$p_goal
  corr <- sel & truth$reachable & !is.na(pt) & pt >= g & pt <= g + 0.05 & !is.na(cr) & cr <= 1.10
  costly <- sel & !is.na(pt) & pt >= g & !corr
  short <- sel & !is.na(pt) & pt < g
  sig <- !is.na(R$p_ivc_1s) & R$p_ivc_1s < alpha
  conf <- sel & sig
  pw <- ph3_power(pt, icc)
  data.frame(seed = R$seed, sel_any = sel, sel_none = !sel, sel_correct = corr, sel_costly = costly, sel_short = short,
             false_sel = sel & !truth$reachable, conf_go = conf, conf_go_correct = conf & corr,
             conf_false_go = conf & !truth$reachable, test_sig = sig,
             ph3 = ifelse(sel, pw, 0), ph3_given_sel = ifelse(sel, pw, NA),
             cost_ratio_sel = ifelse(sel, cr, NA), p_true_sel = ifelse(sel, pt, NA),
             bias_p_sel = ifelse(sel, R$bias_p_rec, NA), cover_p_sel = ifelse(sel, as.numeric(R$cover_p_rec), NA),
             final_obs = R$final_obs, final_true = R$final_true, mean_cost_given = R$mean_cost_given,
             n_packages = R$n_packages, n_meetings = R$n_meetings, t_decision = R$t_decision)
}
MEAS_V21 <- c("sel_any", "sel_none", "sel_correct", "sel_costly", "sel_short", "false_sel", "conf_go", "conf_go_correct",
              "conf_false_go", "test_sig", "ph3", "ph3_given_sel", "cost_ratio_sel", "p_true_sel", "bias_p_sel",
              "cover_p_sel", "final_obs", "final_true", "mean_cost_given", "n_packages", "n_meetings", "t_decision")
summ_v21 <- function(Sc) {
  out <- list()
  for (m in MEAS_V21) { s <- mean_mcse(Sc[[m]]); out[[m]] <- s[1]; out[[paste0(m, "_mcse")]] <- s[2]; out[[paste0(m, "_n")]] <- s[3] }
  out$unsafe_share <- NA_real_
  as.data.frame(out)
}
PAIR_MEAS <- c("sel_correct", "false_sel", "sel_any", "sel_costly", "sel_short", "sel_none", "conf_go", "conf_go_correct",
               "ph3", "cost_ratio_sel")
paired_v21 <- function(A, B, key, la, lb) {
  M <- merge(A, B, by = "seed", suffixes = c(".a", ".b"))
  do.call(rbind, lapply(PAIR_MEAS, function(m) {
    a <- as.numeric(M[[paste0(m, ".a")]]); b <- as.numeric(M[[paste0(m, ".b")]])
    k <- !is.na(a) & !is.na(b); d <- a[k] - b[k]
    cbind(key, data.frame(rule = la, ref = lb, measure = m, n_pairs = length(d), mean_rule = mean(a[k]), mean_ref = mean(b[k]),
                          diff = if (length(d)) mean(d) else NA,
                          mcse_paired = if (length(d) > 1) sd(d) / sqrt(length(d)) else NA,
                          mcse_unpaired = if (length(d) > 1) sqrt(var(a[k]) / length(d) + var(b[k]) / length(d)) else NA))
  }))
}

frozen_v21 <- function(obj) {
  f <- file.path(CONFIG_DIR, paste0(obj, "_v2_1.json"))
  if (!file.exists(f)) stop("no V2.1 config for ", obj, " (run calibrate_v2_1.R first)")
  fromJSON(f, simplifyVector = TRUE)
}

# ------------------------------------------------------------------------------------------------ V2.2
# .
# Item 3: the LAGO objects carry rec_conf {0.85, 0.9, 0.95, 0.975, 0.99} in their tune grids (lago_v2.R).
# Item 4 (choose_setting_v22): keep the settings with false selection on BSc0 <= 0.10; if the unsafe-share limit
#   applies, prefer those also meeting it; among the kept settings choose the highest mean correct selection
#   (flag "unsafe-share limit not met" if none of them meets the share limit). If no setting meets the
#   false-selection limit: lowest false selection, flagged "limits not met". Set B has no unsafe levels (share NA),
#   so the share condition never binds here.
# Item 5: only B3, B3-2, B3t are recalibrated and rerun (same seeds); B1, B2, B2m, B5 keep their V2.1 configs and
#   rows. Item 7: B5s = rarlisted with the listed packages low (lower bounds), the planned start package and high
#   (upper bounds): (1, 1), (3, 5), (5, 40) instead of (1, 1), (3, 20), (5, 40). The planned start is the design's
#   default start (3, 5) in every scenario (in BS2 the scenario start (1, 1) equals the low package). B5s is
#   calibrated on the same 20-setting grid with the same criterion.
OUT_V22 <- "engine/centers/out_v2_2"
dir.create(file.path(OUT_V22, "rows"), showWarnings = FALSE, recursive = TRUE)
B5S_START <- do.call(default_cfg_B_v2, list())$start
rule_B_rarlisted_start <- local({
  r <- rule_B_rarlisted; i0 <- r$init
  r$name <- "rarlisted_start"
  r$init <- function(cfg) { cfg$packages <- rbind(cfg$lower, B5S_START, cfg$upper); i0(cfg) }
  r
})
RULES_V22 <- c(RULES_V21, B5s = "rule_B_rarlisted_start")
RERUN_V22 <- c("B3", "B3-2", "B3t", "B5s")
choose_setting_v22 <- function(T, fsel_lim = 0.10, share_lim = 0.20) {
  okf <- T$false_sel_BSc0 <= fsel_lim
  sh <- if (is.null(T$unsafe_share)) rep(NA_real_, nrow(T)) else as.numeric(T$unsafe_share)
  oks <- is.na(sh) | sh <= share_lim
  if (any(okf & oks)) { c0 <- which(okf & oks); st <- "limits met" }
  else if (any(okf)) { c0 <- which(okf); st <- "unsafe-share limit not met" }
  else return(list(k = which.min(T$false_sel_BSc0), status = "limits not met"))
  list(k = c0[which.max(T$sel_correct_mean[c0])], status = st)
}
frozen_v22 <- function(obj) {
  f <- file.path(CONFIG_DIR, paste0(obj, "_v2_2.json"))
  if (file.exists(f)) return(fromJSON(f, simplifyVector = TRUE))
  frozen_v21(obj)
}

# ------------------------------------------------------------------------------------------------ V2.3
#  (Set B). Rule-file changes (backups in out_v2_3/pre_edit/):
#   lago_v2.R: tune option vcov {"model", "robust"} (robust = CR2 by centre, CR0 if CR2 fails) in the recommend
#     criterion; V2.3 grid per object rec_conf {0.8, 0.85, 0.9, 0.95, 0.975, 0.99} x vcov {model, robust} =
#     settings 18-29 of each LAGO tune_grid; B3t V2.3 settings use the stage-1 period effect in recommend
#     (ref1 = TRUE). rarlisted_v2.R: rule_B_rarlisted declares stage1_frac = 150/410; the
#     engine reads it (main design 9, 8, 7 intervention centers; BS6 keeps its own share). B5s inherits it.
#   rules_fixed_v2.R: B2m records why the stage-1 choice fell back to (5, 40) (rule_info; the choice is unchanged).
# Recalibrated: B3, B3-2, B3t (12 V2.3 settings each), B5, B5s (20 settings); fallback as V2.2 (choose_setting_v22).
# B1, B2, B2m keep their V2.1 configs. Every rule is rerun on every reporting cell with the same seeds into out_v2_3.
OUT_V23 <- "engine/centers/out_v2_3"
dir.create(file.path(OUT_V23, "rows"), showWarnings = FALSE, recursive = TRUE)
RULES_V23 <- RULES_V22
RECAL_V23 <- c("B3", "B3-2", "B3t", "B5", "B5s")
calib_grid_v23 <- function(obj) {
  g <- get(obj)$tune_grid
  if (obj %in% LAGO_OBJ) return(g[18:29])
  g
}
frozen_v23 <- function(obj) {
  f <- file.path(CONFIG_DIR, paste0(obj, "_v2_3.json"))
  if (file.exists(f)) return(fromJSON(f, simplifyVector = TRUE))
  frozen_v21(obj)
}
