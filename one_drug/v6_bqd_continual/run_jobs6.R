## run_jobs6.R jobs=<csv...> cores=5 -- resume-safe: finished outputs are skipped, each output is written atomically
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
J <- do.call(rbind, lapply(strsplit(g1("jobs", ""), ",")[[1]], function(f) if (file.size(f) > 10) read.csv(f, stringsAsFactors = FALSE))); J <- J[!file.exists(as.character(J$out)), ]
if (is.null(J) || !nrow(J)) { cat("nothing to run\n"); quit(save = "no") }
w <- c(bqd = 15, continual = 9, bsa = 35)[J$rule] * ifelse(J$rule == "bqd", ifelse(J$nlev == 10, 2, 1), J$N / 200); J <- J[order(-J$R * w), ]; if (g1("reverse", "0") == "1") J <- J[rev(seq_len(nrow(J))), ]
t0 <- Sys.time(); cat(format(t0), "jobs", nrow(J), "trials", sum(J$R), "\n")
r <- parallel::mclapply(seq_len(nrow(J)), function(i) { j <- as.list(J[i, ]); m <- tryCatch(run_job6(j), error = function(e) paste("FAILED", conditionMessage(e)))
  cat(format(Sys.time(), "%H:%M:%S"), i, j$runkey, j$rule, j$learn, j$group, m, "\n"); m }, mc.cores = as.integer(g1("cores", 5)), mc.preschedule = FALSE)
cat("RUN DONE failed", sum(!grepl("^(ok|exists)", unlist(r))), "of", length(r), "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
