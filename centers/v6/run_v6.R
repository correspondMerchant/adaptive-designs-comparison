# run_v6.R -- all V6 center runs. Usage (from the repository root): Rscript --no-init-file centers/v6/run_v6.R <phase> <cores> [reps] [cells] [allocs]
# repro   40 trials per truth, allocation and run in two cells; must equal the saved V3 / V4 trials exactly
# curves  tuning-curve tables of repetitions 1-9
# tune    reported tuning (V3 seeds): allocations FA, SC (5 runs), L2 in all 8 cells, then the choices
# report1, report2  reporting trials (V3 seeds): FA, L2, every SC run on the random models, chosen SC runs on every scenario
# check   every new tuning and reporting trial against the saved V3 / V4 trials
# reps    tuning trials of the repetitions given (e.g. 1-9), for the cells and allocations given
source("centers/v6/common_v6.R")
a <- commandArgs(trailingOnly = TRUE); PH <- a[1]; CORES <- as.integer(a[2])
rng <- function(s) { v <- as.integer(strsplit(s, "-")[[1]]); v[1]:v[length(v)] }
ALLC <- CELLS6$cell_id[order(CELLS6$match, CELLS6$icc != 0.10)]
same <- function(X, Y, key, sub) {                # statistics and allocation of new trials X against saved trials Y
  k <- match(X$rows$seed, Y$rows$seed); ok <- !is.na(k); if (!any(ok)) return(c(0, 0)); S <- if (is.null(sub)) X$st else lapply(X$st, `[[`, sub)
  g <- vapply(which(ok), function(i) identical(S[[i]], Y$st[[k[i]]]) && identical(X$rows$mean_cost_given[i], Y$rows$mean_cost_given[k[i]]) &&
                (is.na(X$rows$p_ivc_1s[i]) || identical(X$rows$p_ivc_1s[i], Y$rows$p_ivc_1s[k[i]])), TRUE)
  c(sum(ok), sum(!g))
}
SAV <- list(list("FA", "B2", "fitS"), list("FA", "B2L", "wN"), list("SC", "B2m", "fitS"), list("L2", "B3-2", "wN"), list("L3n", "B3", NULL), list("L3s", "B3t", NULL))
sdir <- function(cell, ph, lab) if (lab == "B2L") file.path(V4B, "cells", cell, ph) else saved_dir(cell, ph)
nerr <- 0
if (PH == "repro") {
  tot <- c(0, 0)
  for (cell in c("B_main_icc0.100", "B_large_icc0.362m")) for (al in names(ALLOC)) for (r in if (al == "SC") c(1, 4) else 1) for (t in c("BSc0n", "TCURVE", "BS5", "RCURVE")) {
    C <- use_cell(cell); ph <- if (t %in% c("BSc0n", "TCURVE")) "tune" else "report"
    idx <- if (t == "TCURVE") curve_table_v3("tune", C$icc)$i[1:40] else 1:40
    j <- jobs6(cell, "repro", 0L, al, r, t, idx, test = TRUE)[[1]]
    if (file.exists(j$file)) file.remove(j$file); z <- run_job6(j); nerr <- nerr + z$errors; X <- readRDS(j$file)
    for (s in SAV) if (s[[1]] == al) { Y <- read_runs_v3(sdir(cell, ph, s[[2]]), s[[2]], r, t); if (is.null(Y)) next
      m <- same(X, Y, NULL, s[[3]]); tot <- tot + m; if (m[2]) cat("DIFF", cell, al, r, t, s[[2]], m, "\n") }
    cat(sprintf("%s %s run %d %s %.1f ms per trial\n", cell, al, r, t, 1000 * X$elapsed / 40))
  }
  cat(sprintf("REPRO compared %d trials, different %d, errors %d\n", tot[1], tot[2], nerr))
}
if (PH == "curves") {
  J <- expand.grid(cell = c("B_main_icc0.020", "B_main_icc0.100", "B_main_icc0.362", "B_main_icc0.362m"), rep = 1:(NTUNINGS - 1L), stringsAsFactors = FALSE)
  r <- mclapply(seq_len(nrow(J)), function(k) { C <- use_cell(J$cell[k], J$rep[k]); nrow(curve_table_v3("tune", C$icc)) }, mc.cores = CORES, mc.preschedule = FALSE)
  cat(sprintf("CURVES tables %d, all with 1000 rows %s\n", length(r), all(unlist(r) == 1000)))
}
tune_jobs <- function(cell, rep, allocs) { C <- use_cell(cell, rep); tci <- curve_table_v3("tune", C$icc)$i[1:1000]
  do.call(c, lapply(allocs, function(al) do.call(c, lapply(seq_along(ALLOC[[al]]$runs), function(r)
    c(do.call(c, lapply(NULLSET_V3, function(nt) jobs6(cell, "tune", rep, al, r, nt, 1:1000))), jobs6(cell, "tune", rep, al, r, "TCURVE", tci)))))) }
if (PH == "tune") {
  nerr <- run_jobs6(do.call(c, lapply(ALLC, tune_jobs, rep = 0L, allocs = c("FA", "SC", "L2"))), CORES, "tune")
  r <- mclapply(ALLC, tune6, mc.cores = CORES, mc.preschedule = FALSE)
  for (x in r) { if (!is.data.frame(x)) { cat("TUNE FAILED", as.character(x), "\n"); nerr <- nerr + 1; next }
    y <- x[x$chosen, ]; for (i in seq_len(nrow(y))) cat(sprintf("%s %-4s lim %.2f %-19s c %.5f fsel %.3f tune correct %.3f %s\n", y$cell_id[i], y$design[i], y$lim[i], y$setting[i], y$c[i], y$fsel_max[i], y$tune_correct[i], y$tune_status[i])) }
  cat("TUNE_DONE errors", nerr, "\n")
}
if (PH %in% c("report1", "report2")) {        # report1: random models, BS0, BS7, BS5 (all results); report2: the other scenarios
  rt <- function(cell) { C <- use_cell(cell); c(rep_scen_v3(C$design, C$icc)) }
  nf <- function(t) if (t %in% c("BS0", "BS7")) 5000 else 2000
  J <- list()
  for (cell in ALLC) { C <- use_cell(cell); rci <- curve_table_v3("report", C$icc)$i[1:5000]
    TT <- read.csv(file.path(V6B, "cells", cell, "tune_table.csv")); M <- read.csv(file.path(V6B, "cells", sprintf("B_%s_icc0.100", C$design), "tune_table.csv"))
    sc <- sort(unique(c(TT$run[TT$design == "B2m" & TT$chosen], M$run[M$design == "B2m" & M$chosen & M$lim == 0.10])))
    has <- function(r) length(list.files(saved_dir(cell, "report"), pattern = sprintf("^B2m_r%d_RCURVE", r))) == 20
    for (al in c("FA", "L2")) { J <- c(J, jobs6(cell, "report", 0L, al, 1, "RCURVE", rci)); for (t in rt(cell)) J <- c(J, jobs6(cell, "report", 0L, al, 1, t, seq_len(nf(t)))) }
    for (r in 1:5) { J <- c(J, jobs6(cell, "report", 0L, "SC", r, "RCURVE", rci, test = r %in% sc && !has(r)))
      if (r %in% sc) for (t in rt(cell)) J <- c(J, jobs6(cell, "report", 0L, "SC", r, t, seq_len(nf(t)), test = !has(r))) }
    cat(sprintf("%s screening runs reported in full: %s (saved test: %s)\n", cell, paste(sc, collapse = ","), paste(vapply(sc, has, TRUE), collapse = ","))) }
  one <- vapply(J, function(j) j$truth %in% c("RCURVE", "BS0", "BS7", "BS5"), TRUE); J <- J[if (PH == "report1") one else !one]
  nerr <- run_jobs6(J, CORES, PH); cat("REPORT_DONE", PH, "errors", nerr, "\n")
}
if (PH == "check") {
  G <- do.call(rbind, lapply(ALLC, function(cell) do.call(rbind, lapply(c("tune", "report"), function(ph) data.frame(cell = cell, ph = ph, f = list.files(dir6(cell, ph), pattern = "_c[0-9]+\\.rds$"))))))
  G$al <- sub("_r.*", "", G$f); G$r <- as.integer(sub("^[^_]*_r([0-9]+)_.*", "\\1", G$f)); G$t <- sub("^[^_]*_r[0-9]+_(.*)_c[0-9]+\\.rds$", "\\1", G$f)
  G <- unique(G[, c("cell", "ph", "al", "r", "t")])
  R <- do.call(rbind, mclapply(seq_len(nrow(G)), function(i) { g <- G[i, ]; X <- read_runs_v3(dir6(g$cell, g$ph), g$al, g$r, g$t); o <- c(nrow(X$rows), X$errors, 0, 0)
    for (s in SAV) if (s[[1]] == g$al) { Y <- read_runs_v3(sdir(g$cell, g$ph, s[[2]]), s[[2]], g$r, g$t); if (!is.null(Y)) o[3:4] <- o[3:4] + same(X, Y, NULL, s[[3]]) }
    o }, mc.cores = CORES))
  cat(sprintf("CHECK new trials %.0f, trial errors %.0f; comparisons with saved V3/V4 trials %.0f, different %.0f\n", sum(R[, 1]), sum(R[, 2]), sum(R[, 3]), sum(R[, 4])))
  print(aggregate(R[, 3:4], G[, c("ph", "al")], sum))
  o <- c(0, 0); for (r in 1:5) for (t in c(NULLSET_V3, "TCURVE")) { X <- read_runs_v3(dir6("B_main_icc0.100", "tune", r), "FA", 1, t); if (is.null(X)) next   # against the V4 repetitions C4
    for (s in SAV[1:2]) o <- o + same(X, read_runs_v3(file.path(V4B, "c4", paste0("rep", r), "B_main_icc0.100", "tune"), s[[2]], 1, t), NULL, s[[3]]) }
  cat(sprintf("CHECK repetitions 1-5 against C4: comparisons %.0f, different %.0f\n", o[1], o[2]))
}
if (PH == "reps") {
  RR <- rng(a[3]); CC <- if (length(a) >= 4 && a[4] != "all") strsplit(a[4], ",")[[1]] else ALLC; AL <- if (length(a) >= 5) strsplit(a[5], ",")[[1]] else c("FA", "SC", "L2", "L3n", "L3s")
  for (cell in CC) { J <- do.call(c, lapply(RR, function(r) do.call(c, lapply(AL, function(al) if (src6(cell, "tune", r, al)$lab == al) tune_jobs(cell, r, al) else NULL))))
    nerr <- nerr + run_jobs6(J, CORES, paste("reps", cell, a[3], paste(AL, collapse = ","))) }
  cat("REPS_DONE", a[3], paste(CC, collapse = ","), paste(AL, collapse = ","), "errors", nerr, "\n")
}
