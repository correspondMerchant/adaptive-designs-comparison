# cell_v4.R -- copy of centers/v3/cell_v3.R for V4. Changes:
#   sources common_v4.R; outputs under centers/v4/cells by default; argument 11 MODE:
#     "none" (default), "match" (C3: ICC 0.362 with marginal effects matched to ICC 0.10; cell id ends in "m"),
#     "rep<r>" (C4: tuning repetition r with new null-set seeds and new tuning curves; tune phase only);
#   the mis-planned column reads the ICC 0.10 choice of the same size from <root>/<cell 0.10> if it exists, else from
#   the V3 cell (centers/v3/cells), for every design of the cell; meetings from MEET_V4 (B2L: 0).
# Usage: Rscript --no-init-file centers/v4/cell_v4.R <design main|large> <icc> <phase> [cores 4]
#        [ntune 1000] [nrep 2000] [nnull 5000] [ncurve 5000] [labs all|B2,B3] [root centers/v4/cells] [mode none]
# V3 header follows.
# cell_v3.R -- one centers cell, phases tune | report | summ.
# Usage: Rscript --no-init-file centers/v3/cell_v3.R <design main|large> <icc> <phase> [cores 6]
#        [ntune 1000] [nrep 2000] [nnull 5000] [ncurve 5000] [labs all|B2,B3] [root centers/v3/cells]
# tune:   every learning run of every design of the cell on the null set (BSc0, BSc0n, BSc0v; ntune each) and on the
#         first ntune tuning curves with a goal; chunk files in <root>/<cell>/tune/ (existing chunks are skipped).
#         Then for each limit 0.05/0.10/0.20 and each learning setting (run x option): c by bisection so that the
#         maximum false selection over the null set is <= limit; the setting with the highest mean correct selection
#         on the tuning curves wins. Writes tune_table.csv and chosen.json.
# report: the runs chosen at any limit (and the mis-planned run: the ICC 0.10 cell's choice at limit 0.10) on the
#         cell's scenarios (nrep; BS0 and BS7 nnull) and the first ncurve reporting curves; chunks in report/.
# summ:   re-scores the report chunks at each limit's choice and the mis-planned choice; writes summary.csv,
#         paired.csv (vs B2 and vs the cell's best), rec_inputs.csv.
source("centers/v4/common_v4.R")
a <- commandArgs(trailingOnly = TRUE)
DSG <- a[1]; ICC <- as.numeric(a[2]); PHASE <- a[3]
CORES <- if (length(a) >= 4) as.integer(a[4]) else 4
NTUNE <- if (length(a) >= 5) as.integer(a[5]) else 1000
NREP <- if (length(a) >= 6) as.integer(a[6]) else 2000
NNULL <- if (length(a) >= 7) as.integer(a[7]) else 5000
NCURVE <- if (length(a) >= 8) as.integer(a[8]) else 5000
MODE <- if (length(a) >= 11) a[11] else "none"
if (abs(ICC - 0.36) < 0.01) ICC <- ICCS_V3[3]
if (MODE == "match") { if (abs(ICC - ICCS_V3[3]) > 1e-9) stop("match mode is for ICC 0.362"); set_match_v4(TRUE)
  cat(sprintf("matched mode: conditional effects x %.6f\n", MATCH_K)) }
if (grepl("^rep[0-9]+$", MODE)) { set_rep_v4(as.integer(sub("rep", "", MODE)))
  if (PHASE != "tune") stop("rep mode: tune phase only")
  cat(sprintf("tuning repetition %d: null seeds %.0f + i, tuning curves seed %.0f\n", REP_V4, SEED_NULL, SEED_TC)) }
LABS <- if (length(a) >= 9 && a[9] != "all") strsplit(a[9], ",")[[1]] else designs_in_cell(DSG, ICC)
ROOT <- if (length(a) >= 10) a[10] else file.path(V4B, "cells")
if (startsWith(normalizePath(ROOT, mustWork = FALSE), normalizePath(V3B))) stop("root under V3")
CELL <- cell_id_v3(DSG, ICC); CD <- file.path(ROOT, CELL)
dir.create(CD, showWarnings = FALSE, recursive = TRUE)
NC <- c(main = "24+8", large = "48+16")[[DSG]]; NCENT <- c(main = 32, large = 64)[[DSG]]
cat(sprintf("cell %s phase %s cores %d designs %s\n", CELL, PHASE, CORES, paste(LABS, collapse = ",")))
# caches inherited by the forked workers
.SV3 <- list(icc = ICC, k = MATCH_K, S = scen_v3(ICC))
invisible(curve_table_v3("tune", ICC)); invisible(curve_table_v3("report", ICC))
run_jobs <- function(jobs) {
  todo <- jobs[!vapply(jobs, function(j) file.exists(j$file), TRUE)]
  cat(sprintf("jobs %d, to run %d\n", length(jobs), length(todo)))
  if (!length(todo)) return(invisible(NULL))
  todo <- todo[order(-vapply(todo, function(j) length(j$idx) * (1 + (j$lab %in% c("B3", "B3t", "B3-2"))), 0))]
  t0 <- proc.time()[["elapsed"]]
  res <- mclapply(todo, function(j) tryCatch(run_job_v3(j), error = function(e) list(file = j$file, fail = conditionMessage(e))),
                  mc.cores = CORES, mc.preschedule = FALSE)
  nf <- sum(vapply(res, function(r) !is.null(r$fail) || is.null(r$file), TRUE))
  cat(sprintf("ran %d jobs in %.0f s wall, job failures %d, trial errors %d\n", length(todo), proc.time()[["elapsed"]] - t0, nf,
              sum(vapply(res, function(r) if (is.null(r$errors)) 0 else r$errors, 0))))
  if (nf) for (r in res) if (!is.null(r$fail)) cat("FAIL", r$file, r$fail, "\n")
}
TCI <- curve_table_v3("tune", ICC)$i[seq_len(min(NTUNE, 1000))]
RCI <- curve_table_v3("report", ICC)$i[seq_len(min(NCURVE, 5000))]

# ------------------------------------------------------------------ tune
if (PHASE == "tune") {
  td <- file.path(CD, "tune"); jobs <- list()
  for (lab in LABS) for (r in seq_along(DES_V3[[lab]]$runs)) {
    for (nt in NULLSET_V3) jobs <- c(jobs, chunk_jobs_v3(td, DSG, ICC, lab, r, nt, seq_len(NTUNE)))
    jobs <- c(jobs, chunk_jobs_v3(td, DSG, ICC, lab, r, "TCURVE", TCI))
  }
  run_jobs(jobs)
  TT <- list(); CH <- list()
  for (lab in LABS) {
    d <- DES_V3[[lab]]; L <- lsets_v3(lab)
    for (k in seq_len(nrow(L))) {
      r <- L$run[k]; o <- L$opt[k]
      cs <- lapply(NULLSET_V3, function(nt) cstar_v3(d$kind, read_runs_v3(td, lab, r, nt)$st, o))
      TC <- read_runs_v3(td, lab, r, "TCURVE")
      for (lim in LIMITS_V3) {
        b <- bisect_c_v3(cs, lim, d$crange)
        sc <- score_v3(select_v3(d$kind, TC$st, o, b$c), TC$rows, "TCURVE", ICC, DSG)
        fs <- vapply(cs, function(v) mean(v >= b$c), 0)
        TT[[length(TT) + 1]] <- data.frame(cell_id = CELL, design = lab, setting = L$id[k], run = r, opt = o,
          learning = as.character(toJSON(d$runs[[r]], auto_unbox = TRUE)), lim = lim, c = b$c, met = b$met,
          fsel_BSc0 = fs[1], fsel_BSc0n = fs[2], fsel_BSc0v = fs[3], fsel_max = b$fsel, tune_correct = mean(sc$sel_correct),
          tune_short = mean(sc$sel_short), tune_sel = mean(sc$sel_any), n_null = length(cs[[1]]), n_curves = nrow(sc),
          stringsAsFactors = FALSE)
      }
    }
  }
  TT <- do.call(rbind, TT)
  for (lab in LABS) for (lim in LIMITS_V3) {
    X <- TT[TT$design == lab & TT$lim == lim, ]
    if (any(X$met)) { Y <- X[X$met, ]; k <- which.max(Y$tune_correct); ch <- Y[k, ]; st <- "limit met" }
    else { k <- which.min(X$fsel_max); ch <- X[k, ]; st <- "limit not met (lowest false selection)" }
    CH[[length(CH) + 1]] <- list(design = lab, lim = lim, setting = ch$setting, run = ch$run, opt = ch$opt, c = ch$c,
                                 learning = ch$learning, fsel_max = ch$fsel_max, tune_correct = ch$tune_correct, status = st)
  }
  TT$chosen <- FALSE
  for (ch in CH) TT$chosen[TT$design == ch$design & TT$lim == ch$lim & TT$setting == ch$setting] <- TRUE
  write.csv(TT, file.path(CD, "tune_table.csv"), row.names = FALSE)
  write(toJSON(CH, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(CD, "chosen.json"))
  for (ch in CH) if (ch$lim == 0.10) cat(sprintf("  %-5s lim %.2f %-14s c %.5f fsel %.3f tune correct %.3f %s\n", ch$design, ch$lim,
                                                ch$setting, ch$c, ch$fsel_max, ch$tune_correct, ch$status))
  cat("TUNE DONE", CELL, "\n")
}

# ------------------------------------------------------------------ choices used for reporting
choices_v3 <- function() {
  CH <- fromJSON(file.path(CD, "chosen.json"), simplifyVector = FALSE)
  out <- lapply(CH, function(ch) c(ch, list(lim_label = sprintf("%.2f", ch$lim))))
  if (abs(ICC - 0.10) > 1e-9 || !is.null(MATCH_K)) {
    # mis-planned column: the ICC 0.10 choice of the same size, per design from the V4 cell when it has the design
    # (B2L), else from the V3 cell
    id10 <- sprintf("B_%s_icc%.3f", DSG, 0.10)
    M <- list()
    for (f in c(file.path(ROOT, id10, "chosen.json"), file.path(V3B, "cells", id10, "chosen.json"))) if (file.exists(f)) {
      have <- vapply(M, `[[`, "", "design")
      for (ch in fromJSON(f, simplifyVector = FALSE)) if (!(ch$design %in% have)) M[[length(M) + 1]] <- ch
    }
    if (!length(M)) stop("mis-planned column needs the ICC 0.10 choices of ", id10)
    for (ch in M) if (abs(ch$lim - 0.10) < 1e-9 && ch$design %in% LABS)
      out[[length(out) + 1]] <- c(ch, list(lim_label = "misplanned"))
    miss <- setdiff(LABS, vapply(M, `[[`, "", "design"))
    if (length(miss)) stop("mis-planned column: no ICC 0.10 choice for ", paste(miss, collapse = ","))
  }
  out[vapply(out, function(ch) ch$design %in% LABS, TRUE)]
}
rep_truths <- function() c(rep_scen_v3(DSG, ICC), "RCURVE")
n_for <- function(t) if (t == "RCURVE") length(RCI) else if (t %in% c("BS0", "BS7")) NNULL else NREP

# ------------------------------------------------------------------ report
if (PHASE == "report") {
  rd <- file.path(CD, "report"); CHS <- choices_v3(); jobs <- list()
  runs <- unique(do.call(rbind, lapply(CHS, function(ch) data.frame(lab = ch$design, run = ch$run, stringsAsFactors = FALSE))))
  for (k in seq_len(nrow(runs))) for (t in rep_truths()) {
    idx <- if (t == "RCURVE") RCI else seq_len(n_for(t))
    jobs <- c(jobs, chunk_jobs_v3(rd, DSG, ICC, runs$lab[k], runs$run[k], t, idx))
  }
  run_jobs(jobs)
  cat("REPORT DONE", CELL, "\n")
}

# ------------------------------------------------------------------ summ
if (PHASE == "summ") {
  rd <- file.path(CD, "report"); CHS <- choices_v3()
  SUM <- list(); PAIR <- list(); SCO <- list(); errs <- 0; ntr <- 0; netf <- 0
  for (ch in CHS) {
    d <- DES_V3[[ch$design]]
    for (t in rep_truths()) {
      X <- read_runs_v3(rd, ch$design, ch$run, t)
      if (is.null(X)) stop("missing report rows ", ch$design, " ", t)
      if (ch$lim_label == "0.10") { errs <- errs + X$errors; ntr <- ntr + X$n }
      sc <- score_v3(select_v3(d$kind, X$st, ch$opt, ch$c), X$rows, t, ICC, DSG)
      netf <- netf + sum(sc$net_fired)
      parts <- if (t == "RCURVE") list(RAND = sc[sc$reachable, ], RAND_null = sc[!sc$reachable, ],
                                       RAND_below = sc[sc$stratum == "below", ], RAND_at = sc[sc$stratum == "at", ],
                                       RAND_above = sc[sc$stratum == "above", ]) else setNames(list(sc), t)
      for (pn in names(parts)) {
        P <- parts[[pn]]
        SCO[[paste(ch$lim_label, ch$design, pn)]] <- P
        s <- summ_v21(P)
        SUM[[length(SUM) + 1]] <- cbind(data.frame(cell_id = CELL, N = NCENT, ratio = NA, policy = NA, lim = ch$lim_label,
          tox_ratio = NA, n_levels = NA, centers = NC, icc = ICC, stages = if (ch$design == "B3-2") 2 else 3,
          rule = ch$design, object = d$obj, scen = pn, design = DSG, reps = nrow(P), failed = X$errors,
          setting = ch$setting, learning = ch$learning, opt = ch$opt, c_name = d$c_name, c = ch$c, tune_status = ch$status,
          tune_fsel_max = ch$fsel_max, tune_correct = ch$tune_correct, reachable = if (nrow(P)) P$reachable[1] else NA,
          net_fired = sum(P$net_fired), stringsAsFactors = FALSE), s)
      }
    }
  }
  S <- do.call(rbind, SUM)
  # meetings: decision meetings of the design (B1, B2 fixed: 0; B2m: 1; LAGO: stages - 1; listed: 2)
  S$meetings <- MEET_V4[S$rule]
  write.csv(S, file.path(CD, "summary.csv"), row.names = FALSE)
  # paired differences vs B2 and vs the best eligible design, per limit label
  goal_scen <- setdiff(rep_scen_v3(DSG, ICC), c("BS0", "BS7", "BS4"))
  REC <- list()
  for (ll in unique(S$lim)) {
    labs <- unique(S$rule[S$lim == ll])
    g <- function(lab, sc, m) { r <- S[S$lim == ll & S$rule == lab & S$scen == sc, ]; if (nrow(r)) r[[m]][1] else NA }
    info <- do.call(rbind, lapply(labs, function(lab) data.frame(rule = lab,
      primary = g(lab, "RAND", "sel_correct"), primary_mcse = g(lab, "RAND", "sel_correct_mcse"),
      shortfall = g(lab, "RAND", "sel_short"), costly = g(lab, "RAND", "sel_costly"), none = g(lab, "RAND", "sel_none"),
      ph3 = g(lab, "RAND", "ph3"), scen_mean = mean(vapply(goal_scen, function(sc) g(lab, sc, "sel_correct"), 0)),
      scen_short_mean = mean(vapply(goal_scen, function(sc) g(lab, sc, "sel_short"), 0)),
      fsel_BS0 = g(lab, "BS0", "false_sel"), fsel_BS7 = g(lab, "BS7", "false_sel"), fsel_RANDnull = g(lab, "RAND_null", "false_sel"),
      meetings = MEET_V4[[lab]], stringsAsFactors = FALSE)))
    info$fsel_heldout <- pmax(info$fsel_BS0, info$fsel_BS7)
    limv <- if (ll == "misplanned") 0.10 else as.numeric(ll)
    info$eligible <- info$fsel_heldout <= limv + 0.03
    best <- if (any(info$eligible)) info$rule[info$eligible][which.max(info$primary[info$eligible])] else NA
    for (ref in unique(na.omit(c("B2", best)))) for (lab in setdiff(labs, ref)) for (pn in c("RAND", "RAND_null", rep_scen_v3(DSG, ICC))) {
      A <- SCO[[paste(ll, lab, pn)]]; B <- SCO[[paste(ll, ref, pn)]]
      if (is.null(A) || is.null(B)) next
      pr <- paired_v21(A, B, data.frame(cell_id = CELL, lim = ll, scen = pn), lab, ref)
      pr$ref_kind <- if (ref == "B2") "fixed" else "best"; pr$ref_kind[ref == "B2" & identical(ref, best)] <- "fixed=best"
      PAIR[[length(PAIR) + 1]] <- pr
    }
    P0 <- do.call(rbind, PAIR)
    dvb <- function(lab, m = "sel_correct") { if (is.na(best) || lab == best) return(c(0, 0))
      r <- P0[P0$lim == ll & P0$rule == lab & P0$ref == best & P0$scen == "RAND" & P0$measure == m, ]; c(r$diff, r$mcse_paired) }
    dvf <- function(lab, m = "sel_correct") { if (lab == "B2") return(c(0, 0))
      r <- P0[P0$lim == ll & P0$rule == lab & P0$ref == "B2" & P0$scen == "RAND" & P0$measure == m, ]; c(r$diff, r$mcse_paired) }
    info$diff_best <- vapply(info$rule, function(l) dvb(l)[1], 0); info$diff_best_mcse <- vapply(info$rule, function(l) dvb(l)[2], 0)
    info$diff_fixed <- vapply(info$rule, function(l) dvf(l)[1], 0); info$diff_fixed_mcse <- vapply(info$rule, function(l) dvf(l)[2], 0)
    info$best <- info$rule == best & !is.na(best)
    info$within_margin <- info$eligible & (info$best | (info$diff_best - 1.96 * info$diff_best_mcse > -0.03))
    sf_fixed <- info$shortfall[info$rule == "B2"]
    info$shortfall_ok <- if (length(sf_fixed)) info$shortfall <= sf_fixed + 0.05 else NA
    info$recommended <- info$within_margin & info$shortfall_ok
    info$tradeoff <- info$within_margin & !info$shortfall_ok
    info$better_than_fixed <- info$rule != "B2" & (info$diff_fixed - 1.96 * info$diff_fixed_mcse > 0)
    REC[[length(REC) + 1]] <- cbind(data.frame(cell_id = CELL, design = DSG, centers = NC, icc = ICC, lim = ll,
                                               stringsAsFactors = FALSE), info)
  }
  write.csv(do.call(rbind, PAIR), file.path(CD, "paired.csv"), row.names = FALSE)
  R <- do.call(rbind, REC)
  write.csv(R, file.path(CD, "rec_inputs.csv"), row.names = FALSE)
  print(R[R$lim == "0.10", c("rule", "primary", "shortfall", "scen_mean", "fsel_heldout", "eligible", "diff_fixed",
                            "diff_best", "recommended", "tradeoff")], row.names = FALSE, digits = 3)
  cat(sprintf("SUMM DONE %s trials(lim 0.10 runs)=%d errors=%d net_fired=%d\n", CELL, ntr, errs, netf))
}
