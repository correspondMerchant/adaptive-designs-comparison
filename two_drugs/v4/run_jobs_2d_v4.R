## run_jobs_2d_v4.R -- runs a list of jobs (rows of a jobs CSV made by make_jobs_2d_v4.py) on `cores` processes
## (copy of two_drugs/v3/run_jobs_2d_v3.R using lib_2d_v4.R). Each job writes its own rds file under
## two_drugs/v4/out/<phase>/N<N>/ as soon as it ends; an existing file is skipped, so the same command continues
## an interrupted run. Jobs are taken longest first (est_s column).
## Usage: Rscript --no-init-file two_drugs/v4/run_jobs_2d_v4.R jobs=out/jobs_<name>.csv [cores=6] [only=<rule>]
source("two_drugs/v4/lib_2d_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
jf <- arg("jobs", ""); if (!(grepl("^/", jf) || file.exists(jf))) jf <- file.path(TD4, jf)
cores <- as.integer(arg("cores", 6)); only <- arg("only", "")
jobs <- read.csv(jf, stringsAsFactors = FALSE)
for (rn in unique(grep("^ewoc2f[0-9]+$", jobs$rule, value = TRUE))) add_ewoc2_f4(as.numeric(sub("ewoc2f", "", rn)))
if (nzchar(only)) jobs <- jobs[jobs$rule %in% strsplit(only, ",")[[1]], ]
jobs <- jobs[!file.exists(as.character(jobs$out)), ]
jobs <- jobs[order(-jobs$est_s), ]
if (identical(arg("order", ""), "rev")) jobs <- jobs[rev(seq_len(nrow(jobs))), ]   # a second runner on the same list
cat(sprintf("%s: %d jobs to run on %d cores (estimated %.1f core-hours)\n", format(Sys.time()), nrow(jobs), cores,
            sum(jobs$est_s) / 3600))
if (!nrow(jobs)) quit(save = "no")
t0 <- proc.time()[["elapsed"]]
one <- function(i) {
  jb <- as.list(jobs[i, ])
  r <- tryCatch(run_job2d3(jb), error = function(e) paste("JOB ERROR:", conditionMessage(e)))
  msg <- if (is.character(r)) r else sprintf("%d trials, %d errors, %.0f ms per trial", dim(r$st)[1], length(r$errors), r$ms_per_trial)
  cat(sprintf("%s job %s %s L%d %s c%02d N%d: %s\n", format(Sys.time(), "%H:%M:%S"), jb$phase, jb$rule, as.integer(jb$learn),
              jb$group, as.integer(jb$chunk), as.integer(jb$N), msg))
  if (is.character(r)) r else "ok"
}
res <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- sum(vapply(res, function(x) !identical(x, "ok"), TRUE))
cat(sprintf("%s: done, %d jobs, %d failed, %.1f min\n", format(Sys.time()), nrow(jobs), bad, (proc.time()[["elapsed"]] - t0) / 60))
