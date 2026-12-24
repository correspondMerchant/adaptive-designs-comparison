# run_v2.R -- Set B V2 runner.
# run_set_v2(rules, scenarios, designs, iccs, reps, reps_null, cores = 3, seed) runs every rule x scenario x
# design x ICC and writes engine/centers/out_v2/<rule>_<scen>_<design>.rds (one row per trial with its seed; base
# seed in attr "base_seed"), a summary CSV with mean, MCSE and n for every measure, and a paired-difference CSV:
# for each pair of rules in the same (scenario, design), mean difference and paired MCSE (sd of per-seed
# differences / sqrt(n)) of go_correct, false_go, go, right_decision and cost_ratio (cost ratio over seeds where
# both go). Common random numbers: replicate i of a (scenario, design, ICC) uses seed base_seed + i for every rule.
# Tuning: cfg$tune = the fixed setting in config/<object name>.json if it exists (else the rule's first
# tune_grid entry, i.e. the paper's default), reported in the summary column "tune".
# Designs: "main" = 24 intervention + 8 control centers in 3 stages; "large" = 48 + 16; label adds the stage count
#   if it differs from 3 (rules with n_stages_needed = 2 may be run with K = 2: design "main_K2").
# Usage: Rscript --no-init-file engine/centers/run_v2.R [reps] [scen..|all] [rule..|fixed|all] [design..] [icc..]
#        [extra rule files, comma separated]
#   defaults: 2000 (5000 for BS0/BS7), all reporting scenarios BS0-BS9, fixed rules (B1, B2, B2m), main, 0.10.
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
suppressMessages({ library(parallel); library(jsonlite) })
source("engine/centers/engine_v2.R")
source("engine/centers/rules_fixed_v2.R")
OUT_V2 <- "engine/centers/out_v2"
CONFIG_DIR <- "config"
dir.create(OUT_V2, showWarnings = FALSE, recursive = TRUE)
REPORT_SCEN <- c("BS0", "BS1", "BS1o", "BS2", "BS3", "BS4", "BS5", "BS6", "BS7", "BS8", "BS9")
CALIB_SCEN <- c("BSc0", "BSc1", "BSc2")
NULL_SCEN <- c("BS0", "BS7", "BSc0")
FIXED_OBJ <- c(B1 = "rule_B_fixed", B2 = "rule_B_factorial", B2m = "rule_B_most")

DESIGNS_V2 <- list(main = list(n_int = 24, n_ctl = 8, n_stages = 3), large = list(n_int = 48, n_ctl = 16, n_stages = 3),
                   main_K2 = list(n_int = 24, n_ctl = 8, n_stages = 2), large_K2 = list(n_int = 48, n_ctl = 16, n_stages = 2))

# rule objects: named list; names are the labels used in file names. Fixed rules carry their short labels.
EXTRA_RULE_FILES <- character(0)
load_rules_v2 <- function(files = character(0)) {
  EXTRA_RULE_FILES <<- files
  for (f in files) sys.source(f, envir = globalenv())
  nm <- ls(globalenv(), pattern = "^rule_B_")
  R <- setNames(lapply(nm, get, envir = globalenv()), nm)
  R <- R[vapply(R, function(r) is.function(r$next_packages) && is.function(r$recommend), TRUE)]
  lab <- vapply(names(R), function(n) { k <- match(n, FIXED_OBJ); if (is.na(k)) sub("^rule_B_", "", n) else names(FIXED_OBJ)[k] }, "")
  attr(R, "objects") <- names(R)
  setNames(R, lab)
}

frozen_tune <- function(obj_name, rule) {
  f <- file.path(CONFIG_DIR, paste0(obj_name, ".json"))
  if (file.exists(f)) return(list(tune = fromJSON(f, simplifyVector = TRUE)$chosen, source = f))
  list(tune = if (length(rule$tune_grid)) rule$tune_grid[[1]] else list(), source = "default (tune_grid[[1]])")
}

make_cl <- function(cores) {
  cl <- makePSOCKcluster(cores)
  clusterExport(cl, "EXTRA_RULE_FILES", envir = globalenv())
  clusterEvalQ(cl, {
    Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
    source("engine/centers/engine_v2.R"); source("engine/centers/rules_fixed_v2.R")
    for (f in EXTRA_RULE_FILES) sys.source(f, envir = globalenv())
    NULL
  })
  cl
}
CL <- NULL
par_rows_v2 <- function(rule, ic, sc, cfg, seeds, cores) {
  if (cores <= 1) {
    S <- scenarios_B_v2(icc = ic)
    return(lapply(seeds, function(s) tryCatch(as.data.frame(run_trial_v2(rule, S[[sc]], cfg, s)),
                                              error = function(e) NULL)))
  }
  if (is.null(CL)) CL <<- make_cl(cores)
  parLapplyLB(CL, seeds, function(s, rule, ic, sc, cfg) {
    if (!exists(".S_cache") || !identical(.S_cache$icc, ic))
      .S_cache <<- list(icc = ic, S = scenarios_B_v2(icc = ic))
    tryCatch(as.data.frame(run_trial_v2(rule, .S_cache$S[[sc]], cfg, s)), error = function(e) NULL)
  }, rule = rule, ic = ic, sc = sc, cfg = cfg, chunk.size = 25)
}

mean_mcse <- function(v) {
  v <- as.numeric(v); v <- v[!is.na(v)]
  if (!length(v)) return(c(NA, NA, 0))
  c(mean(v), if (length(v) > 1) sd(v) / sqrt(length(v)) else NA, length(v))
}
MEAS_V2 <- c("nogo", "go", "go_correct", "go_costly", "go_short", "false_go", "right_decision", "test_sig", "test_sig_noz",
             "cost_ratio", "p_true_rec", "final_obs", "final_true", "bias_p", "cover_p", "bias_p_rec",
             "cover_p_rec", "mean_cost_given", "n_packages", "n_meetings", "t_decision")
summarise_v2 <- function(R) {
  out <- list()
  for (m in MEAS_V2) {
    s <- mean_mcse(R[[m]])
    out[[m]] <- s[1]; out[[paste0(m, "_mcse")]] <- s[2]; out[[paste0(m, "_n")]] <- s[3]
  }
  # cost ratio among go trials only (the decision a team would act on)
  s <- mean_mcse(R$cost_ratio[R$go]); out$cost_ratio_go <- s[1]; out$cost_ratio_go_mcse <- s[2]
  as.data.frame(out)
}

paired_diffs <- function(rows_by_rule, key) {
  nm <- names(rows_by_rule); out <- list()
  if (length(nm) < 2) return(NULL)
  for (i in seq_along(nm)[-length(nm)]) for (j in (i + 1):length(nm)) {
    A <- rows_by_rule[[nm[i]]]; B <- rows_by_rule[[nm[j]]]
    M <- merge(A, B, by = "seed", suffixes = c(".a", ".b"))
    for (m in c("go_correct", "false_go", "go", "right_decision", "cost_ratio")) {
      a <- as.numeric(M[[paste0(m, ".a")]]); b <- as.numeric(M[[paste0(m, ".b")]])
      if (m == "cost_ratio") { k <- M$go.a & M$go.b; a <- a[k]; b <- b[k] }
      d <- a - b; d <- d[!is.na(d)]
      out[[length(out) + 1]] <- cbind(key, data.frame(rule_a = nm[i], rule_b = nm[j], measure = m, n_pairs = length(d),
        mean_a = mean(a, na.rm = TRUE), mean_b = mean(b, na.rm = TRUE), diff = if (length(d)) mean(d) else NA,
        mcse_paired = if (length(d) > 1) sd(d) / sqrt(length(d)) else NA,
        mcse_unpaired = if (length(d) > 1) sqrt(var(a, na.rm = TRUE) / sum(!is.na(a)) + var(b, na.rm = TRUE) / sum(!is.na(b))) else NA))
    }
  }
  do.call(rbind, out)
}

run_set_v2 <- function(rules, scenarios = REPORT_SCEN, designs = "main", iccs = ICC_MAIN, reps = 2000,
                       reps_null = 5000, cores = 3, seed = 20261206, tag = "", tunes = NULL, verbose = TRUE,
                       save_rows = TRUE) {
  objs <- attr(rules, "objects"); if (is.null(objs)) objs <- names(rules)
  if (is.null(tunes)) tunes <- setNames(lapply(seq_along(rules), function(i) frozen_tune(objs[i], rules[[i]])), names(rules))
  summ <- list(); diffs <- list()
  for (ic in iccs) {
    S <- scenarios_B_v2(icc = ic)
    for (sc in scenarios) for (dn in designs) {
      cfg0 <- do.call(default_cfg_B_v2, DESIGNS_V2[[dn]])
      nrep <- if (sc %in% NULL_SCEN) reps_null else reps
      dl <- sprintf("%s_icc%.3f%s", dn, ic, tag)
      rows_by_rule <- list()
      for (rn in names(rules)) {
        cfg <- cfg0; cfg$tune <- tunes[[rn]]$tune
        t0 <- proc.time()[["elapsed"]]
        rows <- par_rows_v2(rules[[rn]], ic, sc, cfg, seed + seq_len(nrep), cores)
        bad <- vapply(rows, is.null, TRUE)
        R <- do.call(rbind, rows[!bad]); attr(R, "base_seed") <- seed
        if (save_rows) saveRDS(R, file.path(OUT_V2, sprintf("%s_%s_%s.rds", rn, sc, dl)))
        rows_by_rule[[rn]] <- R[, c("seed", "go_correct", "false_go", "go", "right_decision", "cost_ratio")]
        el <- proc.time()[["elapsed"]] - t0
        s <- cbind(data.frame(rule = rn, scen = sc, design = dn, n_int = cfg$n_int, n_ctl = cfg$n_ctl,
                              K = cfg$n_stages, icc = ic, tag = tag, reps = nrow(R), failed = sum(bad), base_seed = seed,
                              sec = el, sec_per_trial_core = el * cores / nrep,
                              tune = as.character(toJSON(tunes[[rn]]$tune, auto_unbox = TRUE)),
                              true_opt_x1 = S[[sc]]$opt[1], true_opt_x2 = S[[sc]]$opt[2],
                              true_opt_cost = S[[sc]]$opt_cost, reachable = S[[sc]]$reachable),
                   summarise_v2(R))
        summ[[length(summ) + 1]] <- s
        if (verbose) cat(sprintf("%-10s %-4s %s n=%d fail=%d go=%.3f corr=%.3f costly=%.3f short=%.3f fgo=%.3f sig=%.3f cr=%.2f %.0fs\n",
                                 rn, sc, dl, nrow(R), sum(bad), s$go, s$go_correct, s$go_costly, s$go_short,
                                 s$false_go, s$test_sig, s$cost_ratio_go, el))
      }
      diffs[[length(diffs) + 1]] <- paired_diffs(rows_by_rule, data.frame(scen = sc, design = dn, icc = ic, tag = tag))
    }
  }
  list(summary = do.call(rbind, summ), diffs = do.call(rbind, diffs))
}

if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  reps <- if (length(a) >= 1) as.integer(a[1]) else 2000
  scen <- if (length(a) >= 2 && a[2] != "all") strsplit(a[2], ",")[[1]] else REPORT_SCEN
  extra <- if (length(a) >= 6 && nzchar(a[6])) strsplit(a[6], ",")[[1]] else character(0)
  R_all <- load_rules_v2(extra)
  sel <- if (length(a) >= 3 && !(a[3] %in% c("all", "fixed"))) strsplit(a[3], ",")[[1]] else
    if (length(a) >= 3 && a[3] == "all") names(R_all) else names(FIXED_OBJ)
  rules <- R_all[sel]; attr(rules, "objects") <- attr(R_all, "objects")[match(sel, names(R_all))]
  designs <- if (length(a) >= 4) strsplit(a[4], ",")[[1]] else "main"
  iccs <- if (length(a) >= 5) as.numeric(strsplit(a[5], ",")[[1]]) else ICC_MAIN
  res <- run_set_v2(rules, scen, designs, iccs, reps = reps, reps_null = if (reps >= 2000) 5000 else reps)
  if (!is.null(CL)) stopCluster(CL)
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  write.csv(res$summary, file.path(OUT_V2, sprintf("summary_setB_v2_%s.csv", ts)), row.names = FALSE)
  write.csv(res$summary, file.path(OUT_V2, "summary_setB_v2.csv"), row.names = FALSE)
  if (!is.null(res$diffs)) {
    write.csv(res$diffs, file.path(OUT_V2, sprintf("paired_diff_setB_v2_%s.csv", ts)), row.names = FALSE)
    write.csv(res$diffs, file.path(OUT_V2, "paired_diff_setB_v2.csv"), row.names = FALSE)
  }
  cat("wrote", file.path(OUT_V2, sprintf("summary_setB_v2_%s.csv", ts)), "\n")
}
