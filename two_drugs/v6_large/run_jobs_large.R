## run_jobs_2d_v6.R -- V6 copy (lib_2d_v6.R, V6 folders) of run_jobs_2d_v5.R -- runs lists of jobs (rows of jobs CSVs made by make_jobs_2d_v5.py) on `cores` processes
## (copy of two_drugs/v4/run_jobs_2d_v4.R using lib_2d_v5.R). Each job writes its own rds file under
## two_drugs/v5/out/<phase>/N<N>/ as soon as it ends; an existing file is skipped, so the same command continues
## an interrupted run. V5 changes: jobs=a.csv,b.csv (several lists, taken in the order given unless order=est);
## a job takes a lock directory <out>.lock (with the process id) before it starts, so a second runner on the same
## lists (order=rev) never runs a job that another live runner has started; a lock left by a dead process is taken
## over.
## Usage: Rscript --no-init-file two_drugs/v5/run_jobs_2d_v5.R jobs=out/jobs_<a>.csv[,out/jobs_<b>.csv] [cores=6]
##        [order=list|est|rev] [only=<rule>]
source("two_drugs/v6_large/lib_large.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
jfs <- strsplit(arg("jobs", ""), ",")[[1]]; jfs <- ifelse((grepl("^/", jfs) | file.exists(jfs)), jfs, file.path(TD6, jfs))
cores <- as.integer(arg("cores", 6)); only <- arg("only", ""); ord <- arg("order", "list")
jobs <- do.call(rbind, lapply(jfs, read.csv, stringsAsFactors = FALSE))
for (rn in unique(grep("^ewoc2f[0-9]+$", jobs$rule, value = TRUE))) add_ewoc2_f4(as.numeric(sub("ewoc2f", "", rn)))
if (nzchar(only)) jobs <- jobs[jobs$rule %in% strsplit(only, ",")[[1]], ]
jobs <- jobs[!file.exists(as.character(jobs$out)), ]
if (ord == "est") jobs <- jobs[order(-jobs$est_s), ]
if (ord == "rev") jobs <- jobs[rev(seq_len(nrow(jobs))), ]
cat(sprintf("%s: %d jobs to run on %d cores (estimated %.1f core-hours), pid %d\n", format(Sys.time()), nrow(jobs), cores,
            sum(jobs$est_s) / 3600, Sys.getpid()))
if (!nrow(jobs)) quit(save = "no")
alive <- function(pid) !is.na(pid) && file.exists(sprintf("/proc/%d", pid))
take_lock <- function(out) {
  lk <- paste0(out, ".lock"); dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  if (dir.create(lk, showWarnings = FALSE)) { writeLines(as.character(Sys.getpid()), file.path(lk, "pid")); return(TRUE) }
  pid <- suppressWarnings(as.integer(tryCatch(readLines(file.path(lk, "pid"), warn = FALSE)[1], error = function(e) NA)))
  if (alive(pid)) return(FALSE)
  unlink(lk, recursive = TRUE)
  if (dir.create(lk, showWarnings = FALSE)) { writeLines(as.character(Sys.getpid()), file.path(lk, "pid")); return(TRUE) }
  FALSE
}
t0 <- proc.time()[["elapsed"]]
one <- function(i) {
  jb <- as.list(jobs[i, ])
  if (file.exists(jb$out)) return("ok")
  if (!take_lock(jb$out)) { cat(sprintf("%s skip (taken by another runner) %s\n", format(Sys.time(), "%H:%M:%S"), basename(jb$out))); return("ok") }
  on.exit(unlink(paste0(jb$out, ".lock"), recursive = TRUE))
  r <- tryCatch(run_job2d3(jb), error = function(e) paste("JOB ERROR:", conditionMessage(e)))
  msg <- if (is.character(r)) r else sprintf("%d trials, %d errors, %.0f ms per trial", dim(r$st)[1], length(r$errors), r$ms_per_trial)
  cat(sprintf("%s job %s %s L%d %s c%02d N%d off %s: %s\n", format(Sys.time(), "%H:%M:%S"), jb$phase, jb$rule, as.integer(jb$learn),
              jb$group, as.integer(jb$chunk), as.integer(jb$N), format(jb$off %||% 0, scientific = FALSE), msg))
  if (is.character(r) && !identical(r, "exists")) r else "ok"
}
res <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- sum(vapply(res, function(x) !identical(x, "ok"), TRUE))
cat(sprintf("%s: done, %d jobs, %d failed, %.1f min\n", format(Sys.time()), nrow(jobs), bad, (proc.time()[["elapsed"]] - t0) / 60))
