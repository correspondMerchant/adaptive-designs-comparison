# common_v6.R -- centers, V6. Run from the repository root.
# Engine, truths, scoring, seeds, tuning rule (bisection, choice) are SOURCED unchanged from centers/v4/common_v4.R.
# New here: (1) the stage term (no / yes) is an option of the final selection of every design; (2) allocations are run
# once and all final-selection statistics are stored; (3) every file is written under centers/v6.
#
# Allocations (one engine run each) and their stored statistics
#   FA   fixed factorial (= B2, B2L)          fitN, fitS (margin rule without / with stage term), wN, wS (LAGO final rule)
#   SC screening then roll-out, runs 1-5 = first-stage margin 0.025.05.075.10 (= B2m) fitN, fitS
#   L2   LAGO two stages (= B3-2; its interim fit sees one stage, so the stage term cannot change the allocation)  wN, wS
#   L3n  LAGO three stages, no stage term (= V3 B3)   statistics as V3
#   L3s  LAGO three stages, stage term in the interim and final fits (= V3 B3t)   statistics as V3
source("centers/v4/common_v4.R")
source("centers/v4/lib_tables_v4.R")
V6B <- "centers/v6"
NTUNINGS <- 10L                                   # including the reported one
curve_file_v4 <- function(use, icc) {             # V3 and V4 tables are read, new ones go to V6
  nm <- sprintf("curves_%s%s_icc%.3f%s.csv", use, if (use == "tune" && REP_V4 > 0) sprintf("_rep%d", REP_V4) else "", icc,
                if (is.null(MATCH_K)) "" else "m")
  for (d in c(V3B, V4B)) { f <- file.path(d, "out", nm); if (file.exists(f)) return(f) }
  file.path(V6B, "out", nm)
}

CELLS6 <- rbind(data.frame(CELLS_V3[, c("design", "icc")], match = FALSE),
                data.frame(design = c("main", "large"), icc = ICCS_V3[3], match = TRUE))
CELLS6$cell_id <- sprintf("B_%s_icc%.3f%s", CELLS6$design, CELLS6$icc, ifelse(CELLS6$match, "m", ""))
.MK <- match_k_v4()
use_cell <- function(cell, rep = 0L) {            # sets the global state of the V4 layer for one cell and tuning
  k <- match(cell, CELLS6$cell_id); MATCH_K <<- if (CELLS6$match[k]) .MK else NULL
  set_rep_v4(rep); CELLS6[k, ]
}

# ---------------------------------------------------------------- statistics
stats_fit_ns <- function(obs, state, cfg) {       # margin rule of B2 without the stage term (as checks/independent run_decomp.R)
  f <- fit_pkg_v2(obs, period = FALSE); b <- coef(f)
  if (!isTRUE(f$fit_ok) || any(!is.finite(b[c("(Intercept)", "x1", "x2", "z")]))) return(list(R = NULL))
  if (is.null(.V3G)) .V3G <<- v3_grid(cfg)
  eta <- eta_at(b, .V3G$G, cfg$z_bar)[.V3G$o]; k <- v3_records(eta)
  list(R = cbind(v = eta[k], .V3G$G[.V3G$o[k], , drop = FALSE]))
}
.LN <- v3_stats_lago_for(rule_B_lago); .LS <- v3_stats_lago_for(rule_B_lago_t)
noT <- function(cfg) { cfg$tune <- list(); cfg }
st_fit <- function(o, s, cfg) list(fitN = stats_fit_ns(o, s, cfg), fitS = v3_stats_fit(o, s, cfg))
st_lag <- function(o, s, cfg) list(wN = .LN(o, s, noT(cfg)), wS = .LS(o, s, noT(cfg)))
B3TUNE <- list(n_stages = 3, period = FALSE, rec_conf = 0.5, vcov = "model")
ALLOC <- list(
  FA = list(obj = "rule_B_factorial", runs = list(list(margin = 0)), st = function(o, s, cfg) c(st_fit(o, s, cfg), st_lag(o, s, cfg)), v3 = "B2"),
  SC = list(obj = "rule_B_most", runs = lapply(c(0, 0.025, 0.05, 0.075, 0.10), function(m) list(margin = m)), st = st_fit, v3 = "B2m"),
  L2 = list(obj = "rule_B_lago2", runs = list(modifyList(B3TUNE, list(n_stages = 2))), st = st_lag, v3 = "B3-2"),
  L3n = list(obj = "rule_B_lago", runs = list(B3TUNE), st = function(o, s, cfg) .LN(o, s, cfg), v3 = "B3"),
  L3s = list(obj = "rule_B_lago_t", runs = list(modifyList(B3TUNE, list(period = TRUE))), st = function(o, s, cfg) .LS(o, s, cfg), v3 = "B3t"))
.TEST <- TRUE                                     # the end-of-trial test takes most of the time and does not enter selection
.end_full <- end_analysis_v2
end_analysis_v2 <- function(obs, cfg, rec) if (.TEST) .end_full(obs, cfg, rec) else
  list(est_ivc = NA_real_, se_ivc = NA_real_, df_ivc = NA_real_, p_ivc_1s = NA_real_, p_ivc_1s_noz = NA_real_,
       p_hat = NA_real_, p_lo = NA_real_, p_hi = NA_real_, fit_ok = NA)

# ---------------------------------------------------------------- designs: runs = (allocation, run), opts per run
LO <- c("no_model", "no_robust", "yes_model", "yes_model_ref1", "yes_robust", "yes_robust_ref1")
DES6 <- list(
  B2 = list(kind = "fit", runs = list(list(a = "FA", r = 1, o = c("no", "yes"))), crange = c(0, 0.30), c_name = "final margin on fitted p"),
  B2L = list(kind = "lago", runs = list(list(a = "FA", r = 1, o = LO)), crange = c(0.5, 0.99999), c_name = "rec_conf (Wald bound; B2 allocation, LAGO final rule)"),
  B2m = list(kind = "fit", runs = lapply(1:5, function(r) list(a = "SC", r = r, o = c("no", "yes"))), crange = c(0, 0.30),
             c_name = "final margin on fitted p (stage-1 margin is learning)"),
  B3 = list(kind = "lago", runs = list(list(a = "L3n", r = 1, o = LO[1:2]), list(a = "L3s", r = 1, o = LO[3:6])), crange = c(0.5, 0.99999), c_name = "rec_conf (Wald bound)"),
  `B3-2` = list(kind = "lago", runs = list(list(a = "L2", r = 1, o = LO)), crange = c(0.5, 0.99999), c_name = "rec_conf (Wald bound)"))
OLD6 <- c("B1", "B5", "B5s")                       # main trial at ICC 0.10 only: choices and trials of centers/v3
sets6 <- function(lab) do.call(rbind, lapply(seq_along(DES6[[lab]]$runs), function(k) { q <- DES6[[lab]]$runs[[k]]
  data.frame(k = k, alloc = q$a, run = q$r, opt = q$o, id = sprintf("r%d_%s", k, q$o), stringsAsFactors = FALSE) }))
sub_st <- function(kind, alloc, opt, ST) {        # list of statistics in the V3 format, and the V3 option name
  if (kind == "fit") return(list(ST = lapply(ST, `[[`, if (opt == "no") "fitN" else "fitS"), opt = "-"))
  o <- sub("^(no|yes)_", "", opt)
  if (alloc %in% c("L3n", "L3s")) return(list(ST = ST, opt = o))
  list(ST = lapply(ST, `[[`, if (startsWith(opt, "no")) "wN" else "wS"), opt = o)
}
sel6 <- function(kind, alloc, opt, ST, c) { q <- sub_st(kind, alloc, opt, ST); select_v3(kind, q$ST, q$opt, c) }
cstar6 <- function(kind, alloc, opt, ST) { q <- sub_st(kind, alloc, opt, ST); cstar_v3(kind, q$ST, q$opt) }

# ---------------------------------------------------------------- files
dir6 <- function(cell, phase, rep = 0L) if (rep == 0) file.path(V6B, "cells", cell, phase) else file.path(V6B, "reps", paste0("rep", rep), cell, "tune")
saved_dir <- function(cell, phase) file.path(if (endsWith(cell, "m")) V4B else V3B, "cells", cell, phase)   # V3 / V4 (matched) trials
# where the trials of an allocation are: V3/V4 for LAGO three stages (rep 0, and the C4 repetitions of B3), else V6
src6 <- function(cell, phase, rep, alloc) {
  if (alloc %in% c("L3n", "L3s") && rep == 0) return(list(dir = saved_dir(cell, phase), lab = ALLOC[[alloc]]$v3))
  if (alloc == "L3n" && rep %in% 1:5 && cell == "B_main_icc0.100") return(list(dir = file.path(V4B, "c4", paste0("rep", rep), cell, "tune"), lab = "B3"))
  list(dir = dir6(cell, phase, rep), lab = alloc)
}
read6 <- function(cell, phase, rep, alloc, run, truth) { s <- src6(cell, phase, rep, alloc); read_runs_v3(s$dir, s$lab, run, truth) }
# reporting trials with the end-of-trial test: joined from the saved V3/V4 trials of the same allocation when it was skipped
read_rep6 <- function(cell, alloc, run, truth, need_test = TRUE) {
  X <- read6(cell, "report", 0L, alloc, run, truth); if (is.null(X)) stop("missing report ", cell, " ", alloc, " ", run, " ", truth)
  if (need_test && alloc %in% c("FA", "SC", "L2") && all(is.na(X$rows$p_ivc_1s))) {   # skipped for the whole set; single missing values are tests that cannot be computed, as in V3
    Y <- read_runs_v3(saved_dir(cell, "report"), ALLOC[[alloc]]$v3, run, truth); if (is.null(Y)) stop("no saved test ", cell, " ", alloc, run, truth)
    k <- match(X$rows$seed, Y$rows$seed)
    if (anyNA(k) || !identical(X$rows$mean_cost_given, Y$rows$mean_cost_given[k]) || !identical(X$rows$n_packages, Y$rows$n_packages[k])) stop("join mismatch ", cell, alloc, run, truth)
    X$rows$p_ivc_1s <- Y$rows$p_ivc_1s[k]
  }
  X
}
jobs6 <- function(cell, phase, rep, alloc, run, truth, idx, test = FALSE, size = 250) {
  sp <- split(idx, ceiling(seq_along(idx) / size))
  lapply(seq_along(sp), function(k) list(cell = cell, rep = as.integer(rep), alloc = alloc, run = run, truth = truth, idx = sp[[k]], test = test,
                                         file = job_file_v3(dir6(cell, phase, rep), alloc, run, truth, k)))
}
run_job6 <- function(job) {
  if (file.exists(job$file)) return(list(errors = 0, skipped = TRUE))
  t0 <- proc.time()[["elapsed"]]; C <- use_cell(job$cell, job$rep); icc <- C$icc; A <- ALLOC[[job$alloc]]; .TEST <<- job$test
  rule <- get(A$obj, envir = globalenv()); rule$v3_stats <- A$st
  rule$recommend <- function(obs, state, cfg) list(x = NA, state = state)
  rule <- wrap_rule_v3(rule); cfg <- cfg_v3(C$design, A$runs[[job$run]])
  if (job$truth %in% c("TCURVE", "RCURVE")) {
    CT <- curve_table_v3(if (job$truth == "TCURVE") "tune" else "report", icc); q <- pm_b0_v3(icc)
    base <- if (job$truth == "TCURVE") SEED_TC else SEED_RC
    items <- lapply(job$idx, function(i) { k <- which(CT$i == i)
      list(tr = make_truth_v3("curve", lin(CT$b1[k]), lin(CT$b2[k]), icc, q$pm, q$b0, opt = CT[k, ]), seed = base + i, i = i) })
  } else {
    if (!exists(".SV3") || !identical(.SV3$icc, icc) || !identical(.SV3$k, MATCH_K)) .SV3 <<- list(icc = icc, k = MATCH_K, S = scen_v3(icc))
    tr <- .SV3$S[[job$truth]]; base <- if (job$truth %in% NULLSET_V3) SEED_NULL else SEED0
    items <- lapply(job$idx, function(i) list(tr = tr, seed = base + i, i = i))
  }
  res <- lapply(items, function(it) tryCatch(run_trial_v3(rule, it$tr, cfg, it$seed), error = function(e) list(err = conditionMessage(e), seed = it$seed)))
  bad <- vapply(res, function(x) !is.null(x$err), TRUE)
  rows <- if (any(!bad)) as.data.frame(do.call(rbind, lapply(res[!bad], `[[`, "row"))) else NULL
  if (!is.null(rows)) { rows$i <- vapply(items[!bad], `[[`, 0, "i"); rows$info <- vapply(res[!bad], `[[`, "", "info") }
  out <- list(job = job[c("cell", "rep", "alloc", "run", "truth", "test")], rows = rows, st = lapply(res[!bad], `[[`, "st"),
              errors = lapply(res[bad], function(x) x[c("seed", "err")]), n = length(items), elapsed = proc.time()[["elapsed"]] - t0)
  dir.create(dirname(job$file), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(job$file, ".tmp"); saveRDS(out, tmp); file.rename(tmp, job$file)
  list(errors = sum(bad), skipped = FALSE, elapsed = out$elapsed, n = length(items))
}
W8 <- c(FA = 4, SC = 1, L2 = 3, L3n = 2.5, L3s = 2.5)
run_jobs6 <- function(jobs, cores, what) {
  todo <- jobs[!vapply(jobs, function(j) file.exists(j$file), TRUE)]
  cat(sprintf("%s: jobs %d, to run %d (%s)\n", what, length(jobs), length(todo), format(Sys.time(), "%H:%M:%S"))); if (!length(todo)) return(invisible(0))
  t0 <- proc.time()[["elapsed"]]
  r <- mclapply(todo, function(j) tryCatch(run_job6(j), error = function(e) list(fail = conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
  f <- vapply(r, function(x) !is.list(x) || !is.null(x$fail), TRUE); ne <- sum(vapply(r[!f], function(x) x$errors, 0))
  cat(sprintf("%s: ran %d jobs, %.0f trials, %.0f s wall, %.0f s core, job failures %d, trial errors %d\n", what, length(todo), sum(vapply(todo, function(j) length(j$idx), 0L)),
              proc.time()[["elapsed"]] - t0, sum(vapply(r[!f], function(x) if (is.null(x$elapsed)) 0 else x$elapsed, 0)), sum(f), ne))
  for (k in which(f)) cat("FAIL", todo[[k]]$file, if (is.list(r[[k]])) r[[k]]$fail else as.character(r[[k]]), "\n")
  invisible(sum(f) + ne)
}

# ---------------------------------------------------------------- tuning: V3 rule, one table and one choice file per cell and tuning
tune6 <- function(cell, rep = 0L, labs = names(DES6)) {
  C <- use_cell(cell, rep); TT <- list(); CH <- list()
  for (lab in labs) { d <- DES6[[lab]]; L <- sets6(lab)
    for (kk in unique(L$k)) { al <- L$alloc[L$k == kk][1]; ru <- L$run[L$k == kk][1]
      N <- lapply(NULLSET_V3, function(nt) read6(cell, "tune", rep, al, ru, nt)); TC <- read6(cell, "tune", rep, al, ru, "TCURVE")
      if (any(vapply(N, is.null, TRUE)) || is.null(TC) || any(vapply(N, function(x) nrow(x$rows), 0L) != 1000) || nrow(TC$rows) != 1000) stop("tuning trials incomplete ", cell, " rep ", rep, " ", al, ru)
      for (o in L$opt[L$k == kk]) { cs <- lapply(N, function(x) cstar6(d$kind, al, o, x$st))
        for (lim in LIMITS_V3) { b <- bisect_c_v3(cs, lim, d$crange); fs <- vapply(cs, function(v) mean(v >= b$c), 0)
          sc <- score_v3(sel6(d$kind, al, o, TC$st, b$c), TC$rows, "TCURVE", C$icc, C$design)
          TT[[length(TT) + 1]] <- data.frame(cell_id = cell, design = lab, setting = sprintf("r%d_%s", kk, o), run = kk, opt = o,
            learning = as.character(toJSON(ALLOC[[al]]$runs[[ru]][setdiff(names(ALLOC[[al]]$runs[[ru]]), c("rec_conf", "vcov"))], auto_unbox = TRUE)),
            lim = lim, c = b$c, met = b$met, fsel_BSc0 = fs[1], fsel_BSc0n = fs[2], fsel_BSc0v = fs[3], fsel_max = b$fsel,
            tune_correct = mean(sc$sel_correct), tune_short = mean(sc$sel_short), tune_sel = mean(sc$sel_any), n_null = length(cs[[1]]), n_curves = nrow(sc),
            stage_term = sub("_.*", "", o), alloc = al, alloc_run = ru, tuning = rep, stringsAsFactors = FALSE) } } } }
  TT <- do.call(rbind, TT); TT$chosen <- FALSE; TT$tune_status <- NA_character_
  for (lab in labs) for (lim in LIMITS_V3) { w <- which(TT$design == lab & TT$lim == lim)
    if (any(TT$met[w])) { v <- w[TT$met[w]]; k <- v[which.max(TT$tune_correct[v])]; TT$tune_status[k] <- "limit met" }
    else { k <- w[which.min(TT$fsel_max[w])]; TT$tune_status[k] <- "limit not met (lowest false selection)" }
    TT$chosen[k] <- TRUE }
  f <- file.path(dirname(dir6(cell, "tune", rep)), if (rep == 0) "tune_table.csv" else paste0("tune_table_", paste(gsub("-", "m", labs), collapse = "_"), ".csv"))
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); write.csv(TT, f, row.names = FALSE)
  TT
}
