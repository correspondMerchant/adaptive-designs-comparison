## make_jobs_o10.R -- job lists of item O10 (copy of make_jobs5.R for the V3 cell A08 and the seed base 40e6 of
## lib_o10.R). Writes out/cells_o10.csv (A08r1-A08r5) and out/jobs_<phase>_O10.csv. Outputs under
## one_drug/v5/out/<phase>/<runkey>/<rule>_L<l>_<group>.rds (tuning run keys N200_r0.25_continue_t1_L5_rep<r>,
## which O9 does not use).
##   phase=tune  every learning setting of F1 and stagewise, groups C0, C0n, C0t, TR (1000 trials each), r = 1..5.
##   phase=rep   after tune_o10.R: for every repetition whose chosen learning setting has no saved V3 reporting
##               trials (and none run already in V5), the reporting trials of that setting in the V3 run key (V3
##               reporting seeds and curves, rep 0). Settings with saved V3 reporting trials are re-scored, not run.
## Usage: Rscript --no-init-file one_drug/v5/make_jobs_o10.R phase=tune|rep
source("one_drug/v5/lib_o10.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- arg("phase", "tune")
out <- file.path(OD5, "out"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
c3 <- cells3()
RULES <- "F1;stagewise"
b <- c3[c3$cell_id == O10_BASE, ]
stopifnot(b$N == 200, b$ratio == 0.25, b$policy == "continue", b$lim == 0.10, b$tox_ratio == 1, b$nlev == 5,
          b$runkey == "N200_r0.25_continue_t1_L5")
cells <- do.call(rbind, lapply(1:5, function(r) data.frame(cell_id = sprintf("%sr%d", O10_BASE, r), base = O10_BASE,
  item = "O10", N = b$N, ratio = b$ratio, policy = b$policy, lim = b$lim, tox_ratio = b$tox_ratio, nlev = b$nlev,
  goal_nlev = b$nlev, runkey = sprintf("%s_rep%d", b$runkey, r), rules = RULES, start = 0.6, rep = r, curves = "v3",
  stringsAsFactors = FALSE)))
write.csv(cells, file.path(out, "cells_o10.csv"), row.names = FALSE)
## tuning curves of the five repetitions computed once here (cached), so parallel jobs do not race
if (phase == "tune") for (r in 1:5) { ks <- tune_curves_rep4(5L, r); cat(sprintf("tuning curves rep %d: %d curves, first k %s\n", r, length(ks), paste(head(ks, 3), collapse = ","))) }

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
  ch <- read.csv(file.path(out, "tune", "chosen_o10.csv"), stringsAsFactors = FALSE)
  if (any(ch$status == "tuning incomplete")) stop("tuning incomplete")
  for (i in seq_len(nrow(cells))) { cl <- cells[i, ]
    for (rn in strsplit(cl$rules, ";")[[1]]) {
      l <- ch$learn[ch$cell_id == cl$cell_id & ch$rule == rn]
      if (!length(l) || is.na(l[1])) { message("no chosen setting: ", cl$cell_id, " ", rn); next }
      if (all(file.exists(vapply(REP_GROUPS3, function(g) job_out3(file.path(OD3, "out"), "rep", b$runkey, rn, l[1], g), "")))) next
      cl2 <- cl; cl2$runkey <- b$runkey; cl2$rep <- 0L      # V3 reporting seeds and curves, new learning setting
      for (g in REP_GROUPS3) add(cl2, rn, l[1], g, rep_R3(g), "rep") } }
}
jobs <- if (length(jr)) do.call(rbind, jr) else data.frame(runkey = character(0), rule = character(0), learn = integer(0),
  R = integer(0), out = character(0), item = character(0))
jobs <- jobs[!duplicated(jobs$out), ]
jobs$job_id <- seq_len(nrow(jobs))
jf <- file.path(out, sprintf("jobs_%s_O10.csv", phase))
write.csv(jobs, jf, row.names = FALSE)
cat(sprintf("make_jobs_o10 %s: %d jobs, %d trials, written %s; %d outputs exist already\n", phase, nrow(jobs), sum(jobs$R), jf,
            sum(file.exists(as.character(jobs$out)))))
if (nrow(jobs)) print(aggregate(R ~ runkey + rule + learn, jobs, sum), row.names = FALSE)
