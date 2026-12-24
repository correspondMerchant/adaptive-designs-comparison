## run_jobs3.R -- run every job of a job list whose output file does not exist yet, on `cores` worker processes
## (dynamic scheduling, longest expected jobs first). Each job writes its own rds atomically, so a crash loses one
## job only and a rerun of the same command continues where it stopped. Errors inside a trial are kept in the
## job's rds ($errors); a job that fails as a whole is listed in <jobs>.failed.
## Usage: Rscript --no-init-file one_drug/v3/run_jobs3.R jobs=<file> [cores=18] [rules=a,b] [max_jobs=n]
source("one_drug/v3/lib_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
jf <- arg("jobs", NA); cores <- as.integer(arg("cores", "18"))
jobs <- read.csv(jf, stringsAsFactors = FALSE)
wr <- arg("rules", "all"); if (wr != "all") jobs <- jobs[jobs$rule %in% strsplit(wr, ",")[[1]], ]
jobs <- jobs[!file.exists(as.character(jobs$out)), ]
## expected cost: ms per trial guess by rule x N (relative), so long jobs start first
w_rule <- c(continual = 20, bsa = 6, F1 = 5, F2 = 5, bqd = 5, threestage = 4, cobe = 2.5, rarlisted = 2, stagewise = 1.5)
jobs$cost <- jobs$R * w_rule[jobs$rule] * jobs$N * ifelse(jobs$policy == "pause", 1.2, 1)
jobs <- jobs[order(-jobs$cost), ]
mx <- as.integer(arg("max_jobs", nrow(jobs))); jobs <- head(jobs, mx)
cat(sprintf("[%s] run_jobs3 %s: %d jobs to run, %d trials, %d cores\n", format(Sys.time(), "%H:%M:%S"), basename(jf),
            nrow(jobs), sum(jobs$R), cores))
t0 <- proc.time()[["elapsed"]]
one <- function(i) {
  jb <- as.list(jobs[i, ])
  r <- tryCatch({ res <- run_job3(jb); sprintf("ok %d err %d %.1f ms/trial", jb$R, length(res$errors), res$ms_per_trial) },
                error = function(e) paste("FAILED", conditionMessage(e)))
  cat(sprintf("[%s] job %d %s %s L%d %s: %s\n", format(Sys.time(), "%H:%M:%S"), jb$job_id, jb$runkey, jb$rule, jb$learn,
              jb$group, r))
  r
}
st <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores, mc.preschedule = FALSE)
st <- unlist(lapply(st, function(x) if (is.character(x)) x else paste("FAILED", as.character(x))))
bad <- grepl("^FAILED", st)
if (any(bad)) write.csv(cbind(jobs[bad, c("job_id", "out")], msg = st[bad]), paste0(jf, ".failed"), row.names = FALSE)
cat(sprintf("[%s] run_jobs3 done: %d jobs, %d failed, %.1f min\n", format(Sys.time(), "%H:%M:%S"), length(st), sum(bad),
            (proc.time()[["elapsed"]] - t0) / 60))
