## run6.R -- runs every job of a job list whose output does not exist yet (dearest first), each on its own forked process;
## resume safe. The repetition seed base is a column of the job list.
## Usage: Rscript --no-init-file run6.R jobs=<csv>[,<csv>] cores=5
source("one_drug/v6_main/lib_v6a.R")
source(file.path(OA, "lib_bsaL.R")); source(file.path(OA, "fast6.R")); source(file.path(OA, "ceng6.R"))
if (file.exists(file.path(OA, "lib_b.R"))) source(file.path(OA, "lib_b.R"))      # designs of one_drug/v6_bqd_continual (last step)
a <- commandArgs(TRUE); g <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(paste0("^", k, "="), "", x[1]) else d }
jf <- strsplit(g("jobs", NA), ",")[[1]]; nc <- as.integer(g("cores", "5"))
J <- do.call(rbind, lapply(jf, function(f) if (file.size(f) > 10) read.csv(f, stringsAsFactors = FALSE))); J <- J[!duplicated(J$out) & !file.exists(as.character(J$out)), ]
if (is.null(J) || !nrow(J)) { cat("nothing to run\n"); quit(save = "no") }
wt <- c(continual = 5, continual0 = 5, bsa = 5, bsaL = 5, F1 = 2, F2 = 2, bqd = 2, threestage = 1.2, cobe = 2, rarlisted = 1.5, stagewise = 1, F1L = 1)
J <- J[order(-J$R * wt[J$rule] * (50 + J$N)), ]; if (g("reverse", "0") == "1") J <- J[rev(seq_len(nrow(J))), ]   # second runner, cheap end first
cat(format(Sys.time(), "%H:%M:%S"), "jobs", nrow(J), "trials", sum(J$R), "cores", nc, "\n"); t0 <- Sys.time(); for (r in unique(J$rule)) invisible(load_rule3(r))
one <- function(i) { jb <- as.list(J[i, ]); REP_BASE5 <<- jb$base
  r <- tryCatch({ x <- (if (jb$rule %in% c("bsa", "bsaL", "continual")) run_job4 else run_jobC)(jb); if (is.list(x)) sprintf("ok err %d %.1f ms", length(x$errors), x$ms_per_trial) else "exists" }, error = function(e) paste("FAILED", conditionMessage(e)))
  cat(format(Sys.time(), "%H:%M:%S"), basename(dirname(jb$out)), basename(jb$out), r, "\n"); r }
s <- unlist(parallel::mclapply(seq_len(nrow(J)), one, mc.cores = nc, mc.preschedule = FALSE))
cat(format(Sys.time(), "%H:%M:%S"), "RUN_DONE jobs", nrow(J), "failed", sum(grepl("FAILED|Error", s)), "with trial errors", sum(grepl("err [1-9]", s)), format(Sys.time() - t0), "\n")
