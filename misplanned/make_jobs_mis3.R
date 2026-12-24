## make_jobs_mis3.R -- one drug, "planned in the main setting" column.
## For every design, its chosen V3 constants in the planning cell A05 (out/tune/chosen_v3.csv: learning setting,
## variant, c) are applied in the target cells A01-A04, A06-A12, A21, A22 and A13 (and A05 itself as the reference).
## If the target run key already has the reporting rds files of that learning setting (all 10 groups RC, S0-S8) in
## out/rep/, they are re-scored later at A05's (variant, c); otherwise one job per missing group is written to
## out/jobs_mis3.csv (format of out/jobs_rep.csv, outputs in out/rep_mis3/), same seeds as the reporting runs.
## Also writes mis3/plan_mis3_one_drug.csv (cell x design: learning setting, variant, c, source of the trials).
## Usage: Rscript --no-init-file misplanned/make_jobs_mis3.R
source("one_drug/v3/lib_v3.R")
MIS3 <- file.path(ROOT3, "misplanned")
out <- file.path(OD3, "out")
PLAN_CELL <- "A05"
TARGETS <- c("A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09", "A10", "A11", "A12", "A21", "A22", "A13")
cells <- cells3(); cells <- cells[match(TARGETS, cells$cell_id), ]
ch <- read.csv(file.path(out, "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
pc <- ch[ch$cell_id == PLAN_CELL, ]
plan <- list(); rows <- list()
for (i in seq_len(nrow(cells))) {
  cl <- cells[i, ]
  for (rn in strsplit(cl$rules, ";")[[1]]) {
    k <- pc[pc$rule == rn, ]
    if (nrow(k) != 1) stop("no A05 constants for ", rn)
    have <- vapply(REP_GROUPS3, function(g) file.exists(job_out3(out, "rep", cl$runkey, rn, k$learn, g)), TRUE)
    src <- if (all(have)) "rep" else "rep_mis3"
    if (src == "rep_mis3") for (g in REP_GROUPS3) {
      f <- job_out3(out, "rep_mis3", cl$runkey, rn, k$learn, g)
      rows[[length(rows) + 1L]] <- data.frame(runkey = cl$runkey, rule = rn, learn = as.integer(k$learn), group = g,
        R = rep_R3(g), N = cl$N, ratio = cl$ratio, policy = cl$policy, tox_ratio = cl$tox_ratio, nlev = cl$nlev,
        out = f, stringsAsFactors = FALSE)
    }
    plan[[length(plan) + 1L]] <- data.frame(cell_id = cl$cell_id, runkey = cl$runkey, rule = rn, learn = k$learn,
      learn_name = k$learn_name, variant = k$variant, variant_name = k$variant_name, c = k$c, source = src,
      groups_existing = sum(have), stringsAsFactors = FALSE)
  }
}
plan <- do.call(rbind, plan)
write.csv(plan, file.path(MIS3, "plan_mis3_one_drug.csv"), row.names = FALSE)
jobs <- if (length(rows)) do.call(rbind, rows) else NULL
if (!is.null(jobs)) { jobs <- jobs[!duplicated(jobs$out), ]; jobs$job_id <- seq_len(nrow(jobs)) }
write.csv(jobs, file.path(out, "jobs_mis3.csv"), row.names = FALSE)
print(table(plan$rule, plan$source))
cat(sprintf("make_jobs_mis3: %d cell x design rows, %d re-scored from out/rep, %d need new trials; %d jobs, %d trials, %d outputs exist\n",
            nrow(plan), sum(plan$source == "rep"), sum(plan$source == "rep_mis3"), NROW(jobs),
            if (is.null(jobs)) 0L else sum(jobs$R), if (is.null(jobs)) 0L else sum(file.exists(as.character(jobs$out)))))
