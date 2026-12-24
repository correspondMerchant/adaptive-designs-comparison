## make_jobs3.R -- write the job list of a phase (one row per job = run key x rule x learning setting x truth group).
##   phase=tune: every cell's run key, every rule of the cell, every learning setting, groups C0, C0n, C0t, TR.
##   phase=rep: per cell the learning settings chosen by tune_v3.R (all three limits of a run key) plus the V2.3
##               main-cell learning setting (mis-planned column, continue cells), groups RC, S0-S8.
## Jobs with the same run key, rule, learning setting and group are written once (limit cells share trials).
## Usage: Rscript --no-init-file one_drug/v3/make_jobs3.R phase=tune|rep [out=out] [scale=1]
##        [cells=A01,A02|all] [rules=F1,stagewise|all] [chosen=<out>/tune/chosen_v3.csv] [jobs=<out>/jobs_<phase>.csv]
source("one_drug/v3/lib_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- arg("phase", "tune"); out <- file.path(OD3, arg("out", "out")); scale <- as.numeric(arg("scale", "1"))
cells <- cells3(); wc <- arg("cells", "all"); if (wc != "all") cells <- cells[cells$cell_id %in% strsplit(wc, ",")[[1]], ]
wr <- arg("rules", "all"); wr <- if (wr == "all") RULES3_ALL else strsplit(wr, ",")[[1]]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(cells3(), file.path(OD3, "out", "cells_v3.csv"), row.names = FALSE)
rows <- list()
add <- function(cell, rn, learn, g, R) rows[[length(rows) + 1L]] <<- data.frame(
  runkey = cell$runkey, rule = rn, learn = as.integer(learn), group = g, R = R, N = cell$N, ratio = cell$ratio,
  policy = cell$policy, tox_ratio = cell$tox_ratio, nlev = cell$nlev,
  out = job_out3(out, phase, cell$runkey, rn, learn, g), stringsAsFactors = FALSE)
if (phase == "tune") {
  for (i in seq_len(nrow(cells))) for (rn in intersect(strsplit(cells$rules[i], ";")[[1]], wr))
    for (l in seq_along(SPEC3[[rn]]$learn)) for (g in TUNE_GROUPS3) add(cells[i, ], rn, l, g, tune_R3(g, scale))
} else {
  ch <- read.csv(arg("chosen", file.path(out, "tune", "chosen_v3.csv")), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(cells))) for (rn in intersect(strsplit(cells$rules[i], ";")[[1]], wr)) {
    ls <- unique(ch$learn[ch$runkey == cells$runkey[i] & ch$rule == rn])
    if (isTRUE(cells$misplanned[i])) ls <- unique(c(ls, SPEC3[[rn]]$v23$learn))
    for (l in ls) for (g in REP_GROUPS3) add(cells[i, ], rn, l, g, rep_R3(g, scale))
  }
}
jobs <- do.call(rbind, rows)
jobs <- jobs[!duplicated(jobs$out), ]
jobs$job_id <- seq_len(nrow(jobs))
jf <- arg("jobs", file.path(out, sprintf("jobs_%s.csv", phase)))
write.csv(jobs, jf, row.names = FALSE)
cat(sprintf("make_jobs3 %s: %d jobs, %d trials, %d run keys, written %s; %d outputs exist already\n", phase, nrow(jobs),
            sum(jobs$R), length(unique(jobs$runkey)), jf, sum(file.exists(as.character(jobs$out)))))
