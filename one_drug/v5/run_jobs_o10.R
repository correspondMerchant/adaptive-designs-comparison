## run_jobs_o10.R -- copy of run_jobs5.R sourcing lib_o10.R (seed base 40e6). Refuses any job that is not of item
## O10, so the base can never be applied to an O9 job. Runs every job whose output does not exist yet.
## Usage: Rscript --no-init-file one_drug/v5/run_jobs_o10.R jobs=<file>[,<file>...] [cores=24]
source("one_drug/v5/lib_o10.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
jf <- strsplit(arg("jobs", NA), ",")[[1]]; cores <- as.integer(arg("cores", "24"))
jobs <- do.call(rbind, lapply(jf, function(f) { j <- read.csv(f, stringsAsFactors = FALSE); j$list <- basename(f); j }))
if (nrow(jobs) && any(jobs$item != "O10")) stop("run_jobs_o10: job lists hold jobs of another item")
if (nrow(jobs) && !all(grepl("^N200_r0.25_continue_t1_L5(_rep[1-5])?$", jobs$runkey))) stop("run_jobs_o10: unexpected run key")
jobs <- jobs[!duplicated(jobs$out) & !file.exists(as.character(jobs$out)), ]
w_rule <- c(F1 = 5, stagewise = 1.5)
jobs$cost <- jobs$R * w_rule[jobs$rule] * jobs$N
jobs <- jobs[order(-jobs$cost), ]
cat(sprintf("[%s] run_jobs_o10 %s: %d jobs to run, %d trials, %d cores, REP_BASE5 %.0f\n", format(Sys.time(), "%H:%M:%S"),
            paste(basename(jf), collapse = ","), nrow(jobs), sum(jobs$R), cores, REP_BASE5))
t0 <- proc.time()[["elapsed"]]
one <- function(i) {
  jb <- as.list(jobs[i, ])
  r <- tryCatch({ if (file.exists(jb$out)) "skipped (exists)" else {
                    res <- run_job4(jb); sprintf("ok %d err %d %.1f ms/trial", jb$R, length(res$errors), res$ms_per_trial) } },
                error = function(e) paste("FAILED", conditionMessage(e)))
  cat(sprintf("[%s] job %s %s %s L%d %s: %s\n", format(Sys.time(), "%H:%M:%S"), jb$job_id, jb$runkey, jb$rule, jb$learn,
              jb$group, r))
  r
}
st <- if (nrow(jobs)) parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE) else list()
st <- unlist(lapply(st, function(x) if (is.character(x)) x else paste("FAILED", as.character(x))))
bad <- grepl("^FAILED", st)
if (any(bad)) write.csv(cbind(jobs[bad, c("job_id", "list", "out")], msg = st[bad]), paste0(jf[1], ".failed"), row.names = FALSE)
cat(sprintf("[%s] run_jobs_o10 done: %d jobs, %d failed, %.1f min\n", format(Sys.time(), "%H:%M:%S"), length(st), sum(bad),
            (proc.time()[["elapsed"]] - t0) / 60))
if (any(bad)) quit(status = 1)
