# calibrate_v2_1.R -- Set B calibration under.
# Every rule, every setting of its tune grid, 500 trials on each calibration truth BSc0, BSc1, BSc2 (main design
# 24 + 8 centers, ICC 0.10, seeds 20261206 + 900000 + i, the same seeds for every rule and setting).
# Choice: the highest mean CORRECT SELECTION over BSc1 and BSc2 subject to FALSE SELECTION on BSc0 <= 0.10. The
# unsafe-share limit (<= 0.20) does not apply in Set B (no unsafe levels; recorded as NA). Ties: earlier grid entry.
# No setting meeting the limit: lowest false selection, flagged "limits not met".
# Grids: B1, B2, B2m margin {0, 0.025, 0.05, 0.075, 0.10} (rules_fixed_v2.R); B5 rarlisted: its 20 settings.
#   LAGO objects (lago_v2.R grid n_stages {3,2} x period {F,T} x rec_conf {0.5,0.7,0.8}): each object is calibrated
#   on the part of the grid that defines it, so the variants stay distinct: B3 rule_B_lago = 3 stages, no period
#   term; B3-2 rule_B_lago2 = 2 stages, no period term; B3t rule_B_lago_t = 3 stages, period term (rec_conf free in
#   each). cfg$n_stages is set from tune$n_stages. The full 12-setting grid is also run under rule_B_lago and written
#   as calib_rule_B_lago_fullgrid_v2_1.csv (information only).
# Writes config/<object>_v2_1.json and engine/centers/out_v2_1/calib_<object>_v2_1.csv.
# Usage: Rscript --no-init-file engine/centers/calibrate_v2_1.R [labels comma separated | all] [reps 500] [cores 6]
source("engine/centers/lib_v2_1.R")

calib_grid <- function(obj) {
  g <- get(obj)$tune_grid
  if (obj == "rule_B_lago") g <- Filter(function(t) t$n_stages == 3 && !t$period, g)
  if (obj == "rule_B_lago2") g <- Filter(function(t) t$n_stages == 2 && !t$period, g)
  if (obj == "rule_B_lago_t") g <- Filter(function(t) t$n_stages == 3 && t$period, g)
  g
}

calib_one <- function(cl, lab, obj, grid, reps, write = TRUE, suffix = "", ver = "v2_1") {
  out_dir <- switch(ver, v2_3 = OUT_V23, v2_2 = OUT_V22, OUT_V21)
  S <- scenarios_B_v2(icc = ICC_MAIN)
  cells <- list()
  for (g in seq_along(grid)) for (sc in CALIB_SCEN)
    cells[[length(cells) + 1]] <- list(obj = obj, tune = grid[[g]], scen = sc, design = "main", icc = ICC_MAIN,
                                       n = reps, base = CAL_SEED_V21, g = g)
  res <- run_cells_v21(cl, cells)
  rows <- list()
  for (ci in seq_along(cells)) {
    c0 <- cells[[ci]]; R <- res[[ci]]
    Sc <- score_v21(R, S[[c0$scen]], ALPHA_V21[["main"]], ICC_MAIN)
    rows[[ci]] <- data.frame(setting = c0$g, scen = c0$scen, n = nrow(R), failed = attr(R, "failed"), K = attr(R, "K"),
                             sel_correct = mean(Sc$sel_correct), false_sel = mean(Sc$false_sel), sel_any = mean(Sc$sel_any),
                             sel_costly = mean(Sc$sel_costly), sel_short = mean(Sc$sel_short), conf_go = mean(Sc$conf_go))
  }
  L <- do.call(rbind, rows)
  w <- function(sc, m) L[[m]][L$scen == sc][order(L$setting[L$scen == sc])]
  T <- data.frame(setting = seq_along(grid),
                  tune = vapply(grid, function(t) as.character(toJSON(t, auto_unbox = TRUE)), ""),
                  K = w("BSc1", "K"),
                  false_sel_BSc0 = w("BSc0", "false_sel"), sel_BSc0 = w("BSc0", "sel_any"),
                  sel_correct_BSc1 = w("BSc1", "sel_correct"), sel_correct_BSc2 = w("BSc2", "sel_correct"),
                  sel_costly_BSc1 = w("BSc1", "sel_costly"), sel_costly_BSc2 = w("BSc2", "sel_costly"),
                  sel_short_BSc1 = w("BSc1", "sel_short"), sel_short_BSc2 = w("BSc2", "sel_short"),
                  sel_none_BSc1 = 1 - w("BSc1", "sel_any"), sel_none_BSc2 = 1 - w("BSc2", "sel_any"),
                  conf_go_BSc1 = w("BSc1", "conf_go"), conf_go_BSc2 = w("BSc2", "conf_go"),
                  failed = tapply(L$failed, L$setting, sum), unsafe_share = NA)
  T$sel_correct_mean <- (T$sel_correct_BSc1 + T$sel_correct_BSc2) / 2
  T$false_sel_mcse <- sqrt(T$false_sel_BSc0 * (1 - T$false_sel_BSc0) / reps)
  ok <- T$false_sel_BSc0 <= 0.10
  if (ver %in% c("v2_2", "v2_3")) { ch <- choose_setting_v22(T); k <- ch$k; status <- ch$status }
  else if (any(ok)) { k <- which(ok)[which.max(T$sel_correct_mean[ok])]; status <- "limits met" } else {
    k <- which.min(T$false_sel_BSc0); status <- "limits not met" }
  for (i in seq_len(nrow(T)))
    cat(sprintf("CALIB %-5s %2d %-46s K=%d fsel(BSc0)=%.3f corr(BSc1)=%.3f corr(BSc2)=%.3f%s\n", lab, i, T$tune[i], T$K[i],
                T$false_sel_BSc0[i], T$sel_correct_BSc1[i], T$sel_correct_BSc2[i], if (i == k) "  <- chosen" else ""))
  write.csv(T, file.path(out_dir, sprintf("calib_%s%s_%s.csv", obj, suffix, ver)), row.names = FALSE)
  if (write) {
    crit <- if (ver %in% c("v2_2", "v2_3")) "among settings with false selection on BSc0 <= 0.10, max mean correct selection on BSc1, BSc2 (unsafe-share limit <= 0.20: not applicable in Set B, no unsafe levels); if none meets the false-selection limit, lowest false selection (flagged)" else
      "max mean correct selection on BSc1, BSc2 subject to false selection on BSc0 <= 0.10 (unsafe-share limit <= 0.20: not applicable in Set B, no unsafe levels)"
    js <- list(rule_object = obj, label = lab, set = "B", version = switch(ver, v2_3 = "V2.3", v2_2 = "V2.2", "V2.1"),
               chosen_setting = k, chosen = grid[[k]],
               status = status,
               criterion = crit,
               grid = grid, n_stages = T$K[k], design = "main", icc = ICC_MAIN, reps_per_truth = reps,
               base_seed = CAL_SEED_V21, chosen_false_sel_BSc0 = T$false_sel_BSc0[k],
               chosen_sel_correct_BSc1 = T$sel_correct_BSc1[k], chosen_sel_correct_BSc2 = T$sel_correct_BSc2[k],
               n_settings = length(grid), frozen = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    writeLines(toJSON(js, auto_unbox = TRUE, pretty = TRUE, digits = 6, null = "null", na = "null"),
               file.path(CONFIG_DIR, paste0(obj, "_", ver, ".json")))
  }
  cat(sprintf("CHOSEN %-5s %s setting %d %s (%s)\n", lab, obj, k, T$tune[k], status))
  T
}

# Usage V2.3: Rscript --no-init-file engine/centers/calibrate_v2_1.R v2_3 [labels | rerun] [reps 500] [cores 5]
#   recalibrates B3, B3-2, B3t (their 12 V2.3 settings: rec_conf x vcov), B5 and B5s (20 settings) with the same
#   seeds and the V2.2 fallback; writes config/<object>_v2_3.json and out_v2_3/calib_<object>_v2_3.csv.
# Usage V2.2: Rscript --no-init-file engine/centers/calibrate_v2_1.R v2_2 [labels | rerun] [reps 500] [cores 6]
#   recalibrates the V2.2 objects (default B3, B3-2, B3t, B5s) with the item-4 fallback; writes
#   config/<object>_v2_2.json and out_v2_2/calib_<object>_v2_2.csv. The V2.1 files are kept.
if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  ver <- "v2_1"
  if (length(a) >= 1 && a[1] %in% c("v2_2", "v2_3")) { ver <- a[1]; a <- a[-1] }
  RU <- switch(ver, v2_3 = RULES_V23, v2_2 = RULES_V22, RULES_V21)
  RR <- if (ver == "v2_3") RECAL_V23 else RERUN_V22
  labs <- if (length(a) >= 1 && a[1] == "rerun") RR else if (length(a) >= 1 && a[1] != "all") strsplit(a[1], ",")[[1]] else
    if (ver != "v2_1") RR else names(RULES_V21)
  reps <- if (length(a) >= 2) as.integer(a[2]) else 500
  cores <- if (length(a) >= 3) as.integer(a[3]) else 6
  cl <- make_cl_v21(cores)
  for (lab in labs) {
    obj <- RU[[lab]]
    calib_one(cl, lab, obj, if (ver == "v2_3") calib_grid_v23(obj) else calib_grid(obj), reps, ver = ver)
    if (obj == "rule_B_lago" && ver == "v2_1") calib_one(cl, "B3all", obj, get(obj)$tune_grid, reps, write = FALSE, suffix = "_fullgrid")
  }
  stopCluster(cl)
  cat("CALIBRATION DONE\n")
}
