## need_rep_v6.R -- settings chosen by any tuning (with or without the minimum of three patients) that have no reporting
## trials: surfaces only for repetitions r = 1..5; writes out/jobs_need.csv for run_jobs_2d_v6.R.
source("two_drugs/v6/lib_2d_v6.R")
f <- Sys.glob(file.path(OUT6, "tuning_choice_*r[0-5]_N*.rds")); X <- unique(do.call(rbind, lapply(f, function(q) readRDS(q)[, c("rule", "learn", "N")])))
X <- X[order(X$N, X$rule, X$learn), ]; X$have <- vapply(seq_len(nrow(X)), function(i) !is.null(find_files2d("rep", X$N[i], X$rule[i], X$learn[i], "RC2", 10)), TRUE)
print(X[!X$have, ], row.names = FALSE); m <- X[!X$have, ]
if (nrow(m)) { J <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) data.frame(phase = "rep", rule = m$rule[i], learn = m$learn[i], group = "RC2", chunk = 1:10, R = 5000, R_chunk = 500, N = m$N[i], off = 0,
  out = vapply(1:10, function(ch) job_file2d6("rep", m$N[i], m$rule[i], m$learn[i], "RC2", ch), ""), est_s = 500 * c(cei100 = .36, cei200 = .71, ewoc2v4200 = 3.6, ewoc2100 = .7)[[paste0(m$rule[i], m$N[i])]])))
  write.csv(J, file.path(OUT6, "jobs_need.csv"), row.names = FALSE); cat("jobs", nrow(J), "core-hours", sum(J$est_s) / 3600, "\n") } else cat("none missing\n")
