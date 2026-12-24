## run_jobs5.R -- copy of one_drug/v4/run_jobs4.R sourcing lib_v5.R (only change).
## run_jobs4.R -- copy of one_drug/v3/run_jobs3.R for the V4 jobs (run_job4: V4 fields start, rep, curves,
## goal_nlev). Runs every job of one or more job lists whose output file does not exist yet, on `cores` worker
## processes (longest expected jobs first). Each job writes its own rds atomically; a rerun continues where it stopped.
## Usage: Rscript --no-init-file one_drug/v5/run_jobs5.R jobs=<file>[,<file>...] [cores=14] [rules=a,b]
source("one_drug/v5/lib_v5.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
jf <- strsplit(arg("jobs", NA), ",")[[1]]; cores <- as.integer(arg("cores", "16"))
jobs <- do.call(rbind, lapply(jf, function(f) { j <- read.csv(f, stringsAsFactors = FALSE); j$list <- basename(f); j }))
wr <- arg("rules", "all"); if (wr != "all") jobs <- jobs[jobs$rule %in% strsplit(wr, ",")[[1]], ]
jobs <- jobs[!duplicated(jobs$out) & !file.exists(as.character(jobs$out)), ]
w_rule <- c(continual = 20, bsa = 6, F1 = 5, F2 = 5, F1d5 = 5, bqd = 5, threestage = 4, cobe = 2.5, rarlisted = 2,
            stagewise = 1.5, F1L = 1.5)
jobs$cost <- jobs$R * w_rule[jobs$rule] * jobs$N * ifelse(jobs$policy == "pause", 1.2, 1)
jobs <- jobs[order(-jobs$cost), ]
if (arg("reverse", "0") == "1") jobs <- jobs[rev(seq_len(nrow(jobs))), ]   # a second runner takes the cheap end first
cat(sprintf("[%s] run_jobs4 %s: %d jobs to run, %d trials, %d cores\n", format(Sys.time(), "%H:%M:%S"),
            paste(basename(jf), collapse = ","), nrow(jobs), sum(jobs$R), cores))
t0 <- proc.time()[["elapsed"]]
one <- function(i) {
  jb <- as.list(jobs[i, ])
  r <- tryCatch({ if (file.exists(jb$out)) "skipped (done by the other runner)" else {
                    res <- run_job4(jb); sprintf("ok %d err %d %.1f ms/trial", jb$R, length(res$errors), res$ms_per_trial) } },
                error = function(e) paste("FAILED", conditionMessage(e)))
  cat(sprintf("[%s] job %s %s %s L%d %s: %s\n", format(Sys.time(), "%H:%M:%S"), jb$job_id, jb$runkey, jb$rule, jb$learn,
              jb$group, r))
  r
}
st <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
st <- unlist(lapply(st, function(x) if (is.character(x)) x else paste("FAILED", as.character(x))))
bad <- grepl("^FAILED", st)
if (any(bad)) write.csv(cbind(jobs[bad, c("job_id", "list", "out")], msg = st[bad]), paste0(jf[1], ".failed"), row.names = FALSE)
cat(sprintf("[%s] run_jobs4 done: %d jobs, %d failed, %.1f min\n", format(Sys.time(), "%H:%M:%S"), length(st), sum(bad),
            (proc.time()[["elapsed"]] - t0) / 60))
