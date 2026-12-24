## make_jobs4.R -- job lists of the V4 one-drug new runs.
## Writes out/cells_v4.csv (the V4 run cells) and out/jobs_<name>.csv. One job = run key x rule x learning setting x
## truth group, as V3 (make_jobs3.R); outputs under one_drug/v4/out/<phase>/<runkey>/<rule>_L<l>_<group>.rds.
##   phase=tune  items O4 (F1L, the 19 V3 run keys), O5 (start 0.4 at N 100 and 200; start 0.8 at N 100; every
##               design and learning setting), O7 (A05, repetitions 1-5, F1 stagewise threestage continual), O8
##               (F1d5 in the ten-dose run key).
##   phase=rep1  reporting runs that need no new tuning: O4 (F1L has one learning setting) and O6 (alternative
##               curves, group RC only, at the V3 chosen learning settings of A05, A08, A11 and F1L).
##   phase=rep2  reporting runs after the V4 tuning (out/tune/chosen_v4.csv): O5, O8, and O7 where a repetition chose
##               a learning setting without V3 reporting trials.
## Usage: Rscript --no-init-file one_drug/v4/make_jobs4.R phase=tune|rep1|rep2 [items=O4,O5,O6,O7,O8]
source("one_drug/v4/lib_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- arg("phase", "tune"); items <- strsplit(arg("items", "O4,O5,O6,O7,O8"), ",")[[1]]
out <- file.path(OD4, "out"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
c3 <- cells3()
## ---------------------------------------------------------------- V4 run cells
mk <- function(id, base, item, runkey, rules, start = 0.6, rep = 0L, curves = "v3", nlev = NA, goal_nlev = NA, lim = NA) {
  b <- c3[c3$cell_id == base, ]
  data.frame(cell_id = id, base = base, item = item, N = b$N, ratio = b$ratio, policy = b$policy,
             lim = if (is.na(lim)) b$lim else lim, tox_ratio = b$tox_ratio, nlev = if (is.na(nlev)) b$nlev else nlev,
             goal_nlev = if (is.na(goal_nlev)) b$nlev else goal_nlev, runkey = runkey, rules = rules, start = start,
             rep = rep, curves = curves, stringsAsFactors = FALSE)
}
rows <- list()
for (i in seq_len(nrow(c3))) rows[[length(rows) + 1L]] <- mk(c3$cell_id[i], c3$cell_id[i], "O4", c3$runkey[i], "F1L")
all5 <- function(b) paste(c(strsplit(c3$rules[c3$cell_id == b], ";")[[1]], "F1L"), collapse = ";")
rows[[length(rows) + 1L]] <- mk("A05s0.4", "A05", "O5", paste0(c3$runkey[c3$cell_id == "A05"], "_s0.4"), all5("A05"), start = 0.4)
rows[[length(rows) + 1L]] <- mk("A08s0.4", "A08", "O5", paste0(c3$runkey[c3$cell_id == "A08"], "_s0.4"), all5("A08"), start = 0.4)
rows[[length(rows) + 1L]] <- mk("A05s0.8", "A05", "O5", paste0(c3$runkey[c3$cell_id == "A05"], "_s0.8"), all5("A05"), start = 0.8)
for (b in c("A05", "A08", "A11")) rows[[length(rows) + 1L]] <- mk(paste0(b, "alt"), b, "O6",
  paste0(c3$runkey[c3$cell_id == b], "_alt"), all5(b), curves = "alt")
for (r in 1:5) rows[[length(rows) + 1L]] <- mk(sprintf("A05r%d", r), "A05", "O7",
  sprintf("%s_rep%d", c3$runkey[c3$cell_id == "A05"], r), "F1;stagewise;threestage;continual", rep = r)
rows[[length(rows) + 1L]] <- mk("A23d5", "A23", "O8", c3$runkey[c3$cell_id == "A23"], "F1d5", nlev = 5L, goal_nlev = 10L)
cells <- do.call(rbind, rows)
write.csv(cells, file.path(out, "cells_v4.csv"), row.names = FALSE)

## ---------------------------------------------------------------- jobs
jr <- list()
add <- function(cl, rn, learn, g, R, ph) jr[[length(jr) + 1L]] <<- data.frame(
  runkey = cl$runkey, rule = rn, learn = as.integer(learn), group = g, R = as.integer(R), N = cl$N, ratio = cl$ratio,
  policy = cl$policy, tox_ratio = cl$tox_ratio, nlev = cl$nlev, goal_nlev = cl$goal_nlev, start = cl$start, rep = cl$rep,
  curves = cl$curves, item = cl$item, out = job_out3(out, ph, cl$runkey, rn, learn, g), stringsAsFactors = FALSE)
sel <- cells[cells$item %in% items, ]
v3ch <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
if (phase == "tune") {
  for (i in seq_len(nrow(sel))) { cl <- sel[i, ]; if (cl$item == "O6") next
    for (rn in strsplit(cl$rules, ";")[[1]]) for (l in seq_along(SPEC3[[rn]]$learn)) for (g in TUNE_GROUPS3)
      add(cl, rn, l, g, 1000L, "tune") }
} else if (phase == "rep1") {
  for (i in seq_len(nrow(sel))) { cl <- sel[i, ]
    if (cl$item == "O4") for (g in REP_GROUPS3) add(cl, "F1L", 1L, g, rep_R3(g), "rep")
    if (cl$item == "O6") for (rn in strsplit(cl$rules, ";")[[1]]) {
      l <- if (rn == "F1L") 1L else v3ch$learn[v3ch$cell_id == cl$base & v3ch$rule == rn]
      add(cl, rn, l, "RC", 5000L, "rep") } }
} else if (phase == "rep2") {
  ch <- read.csv(file.path(out, "tune", "chosen_v4.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(sel))) { cl <- sel[i, ]; if (!cl$item %in% c("O5", "O7", "O8")) next
    for (rn in strsplit(cl$rules, ";")[[1]]) {
      l <- ch$learn[ch$cell_id == cl$cell_id & ch$rule == rn]
      if (!length(l) || is.na(l[1])) { message("no chosen setting: ", cl$cell_id, " ", rn); next }
      if (cl$item == "O7") {     # re-score the V3 reporting trials when they exist for this learning setting
        rk0 <- c3$runkey[c3$cell_id == "A05"]
        if (all(file.exists(vapply(REP_GROUPS3, function(g) job_out3(file.path(OD3, "out"), "rep", rk0, rn, l[1], g), "")))) next
        cl2 <- cl; cl2$runkey <- rk0; cl2$rep <- 0L        # V3 reporting seeds and curves, new learning setting
        for (g in REP_GROUPS3) add(cl2, rn, l[1], g, rep_R3(g), "rep")
      } else for (g in REP_GROUPS3) add(cl, rn, l[1], g, rep_R3(g), "rep") } }
}
jobs <- do.call(rbind, jr)
jobs <- jobs[!duplicated(jobs$out), ]
jobs$job_id <- seq_len(nrow(jobs))
jf <- file.path(out, sprintf("jobs_%s_%s.csv", phase, paste(items, collapse = "")))
write.csv(jobs, jf, row.names = FALSE)
cat(sprintf("make_jobs4 %s %s: %d jobs, %d trials, written %s; %d outputs exist already\n", phase, paste(items, collapse = ","),
            nrow(jobs), sum(jobs$R), jf, sum(file.exists(as.character(jobs$out)))))
print(aggregate(R ~ item + rule, jobs, sum), row.names = FALSE)
