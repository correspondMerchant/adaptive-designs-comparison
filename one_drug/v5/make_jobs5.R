## make_jobs5.R -- job lists of the V5 one-drug runs (item O9: repeated tuning of F1 and stagewise in A02 and A11,
## as item O7 of one_drug/v4/make_jobs4.R did for A05). Copy of make_jobs4.R reduced to item O9.
## Writes out/cells_v5.csv (the V5 run cells) and out/jobs_<phase>_O9.csv. One job = run key x rule x learning setting
## x truth group, as V3; outputs under one_drug/v5/out/<phase>/<runkey>/<rule>_L<l>_<group>.rds.
##   phase=tune  every learning setting of F1 and stagewise, groups C0, C0n, C0t, TR (1000 trials each), for the run
##               keys <V3 run key>_rep<r>, r = 1..5 (seed offset REP_BASE5 + 1e6 r = 30e6 + 1e6 r, lib_v5_ext.R).
##   phase=rep   after the tuning (out/tune/chosen_v5.csv): for every repetition whose chosen learning setting has no
##               saved V3 reporting trials, the reporting trials of that setting in the V3 run key (V3 reporting seeds
##               and curves, rep 0). Settings with saved V3 reporting trials are re-scored, not run.
## Usage: Rscript --no-init-file one_drug/v5/make_jobs5.R phase=tune|rep
source("one_drug/v5/lib_v5.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- arg("phase", "tune")
out <- file.path(OD5, "out"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
c3 <- cells3()
O9_BASES <- c("A02", "A11"); O9_RULES <- "F1;stagewise"
mk <- function(id, base, item, runkey, rules, rep = 0L) {
  b <- c3[c3$cell_id == base, ]
  data.frame(cell_id = id, base = base, item = item, N = b$N, ratio = b$ratio, policy = b$policy, lim = b$lim,
             tox_ratio = b$tox_ratio, nlev = b$nlev, goal_nlev = b$nlev, runkey = runkey, rules = rules, start = 0.6,
             rep = rep, curves = "v3", stringsAsFactors = FALSE)
}
rows <- list()
for (b in O9_BASES) for (r in 1:5) rows[[length(rows) + 1L]] <- mk(sprintf("%sr%d", b, r), b, "O9",
  sprintf("%s_rep%d", c3$runkey[c3$cell_id == b], r), O9_RULES, rep = r)
cells <- do.call(rbind, rows)
stopifnot(all(cells$ratio == 0.25), all(cells$policy == "continue"), all(cells$lim == 0.10), all(cells$N %in% c(60, 300)))
write.csv(cells, file.path(out, "cells_v5.csv"), row.names = FALSE)

jr <- list()
add <- function(cl, rn, learn, g, R, ph) jr[[length(jr) + 1L]] <<- data.frame(
  runkey = cl$runkey, rule = rn, learn = as.integer(learn), group = g, R = as.integer(R), N = cl$N, ratio = cl$ratio,
  policy = cl$policy, tox_ratio = cl$tox_ratio, nlev = cl$nlev, goal_nlev = cl$goal_nlev, start = cl$start, rep = cl$rep,
  curves = cl$curves, item = cl$item, out = job_out3(out, ph, cl$runkey, rn, learn, g), stringsAsFactors = FALSE)
if (phase == "tune") {
  for (i in seq_len(nrow(cells))) { cl <- cells[i, ]
    for (rn in strsplit(cl$rules, ";")[[1]]) for (l in seq_along(SPEC3[[rn]]$learn)) for (g in TUNE_GROUPS3)
      add(cl, rn, l, g, 1000L, "tune") }
} else if (phase == "rep") {
  ch <- read.csv(file.path(out, "tune", "chosen_v5.csv"), stringsAsFactors = FALSE)
  if (any(ch$status == "tuning incomplete")) stop("tuning incomplete")
  for (i in seq_len(nrow(cells))) { cl <- cells[i, ]
    rk0 <- c3$runkey[c3$cell_id == cl$base]
    for (rn in strsplit(cl$rules, ";")[[1]]) {
      l <- ch$learn[ch$cell_id == cl$cell_id & ch$rule == rn]
      if (!length(l) || is.na(l[1])) { message("no chosen setting: ", cl$cell_id, " ", rn); next }
      if (all(file.exists(vapply(REP_GROUPS3, function(g) job_out3(file.path(OD3, "out"), "rep", rk0, rn, l[1], g), "")))) next
      cl2 <- cl; cl2$runkey <- rk0; cl2$rep <- 0L      # V3 reporting seeds and curves, new learning setting
      for (g in REP_GROUPS3) add(cl2, rn, l[1], g, rep_R3(g), "rep") } }
}
jobs <- if (length(jr)) do.call(rbind, jr) else data.frame(runkey = character(0), rule = character(0), learn = integer(0),
  R = integer(0), out = character(0), item = character(0))
jobs <- jobs[!duplicated(jobs$out), ]
jobs$job_id <- seq_len(nrow(jobs))
jf <- file.path(out, sprintf("jobs_%s_O9.csv", phase))
write.csv(jobs, jf, row.names = FALSE)
cat(sprintf("make_jobs5 %s: %d jobs, %d trials, written %s; %d outputs exist already\n", phase, nrow(jobs), sum(jobs$R), jf,
            sum(file.exists(as.character(jobs$out)))))
if (nrow(jobs)) print(aggregate(R ~ runkey + rule + learn, jobs, sum), row.names = FALSE)
