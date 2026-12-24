## timing_2d_v3.R -- step 4: seconds per trial on one core for each design (V3 code, its V2.3 learning setting and
## the slowest learning setting where it differs), N 100 and 200, on the tuning groups (C0_2d, C0s_2d, 20 trials each,
## and 20 tuning surfaces). Runs `cores` designs at a time. Output out/timing_2d_v3.csv (rule, N, s_per_trial = the
## largest mean over the settings timed, used by make_jobs_2d_v3.py).
## Usage: Rscript --no-init-file two_drugs/v3/timing_2d_v3.R [n=20] [cores=6]
source("two_drugs/v3/lib_2d_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 20)); cores <- as.integer(arg("cores", 6))
tasks <- list()
for (rn in RULES2D3) for (N in c(100L, 200L)) {
  ls <- unique(c(SPEC2D[[rn]]$v23$learn, switch(rn, ewoc2 = c(1L, 6L), cei = c(3L, 4L), stagewise = 1L, integer(0))))
  ls <- ls[ls <= length(SPEC2D[[rn]]$learn)]
  for (l in ls) tasks[[length(tasks) + 1]] <- list(rn = rn, N = N, learn = l)
}
one <- function(tk) {
  rule0 <- load_rule2d3(tk$rn)
  tune <- tune_for2d3(tk$rn, tk$learn, SPEC2D[[tk$rn]]$v23$variant)
  rule <- rule_for2d3(rule0, tk$rn, tune)
  cfg <- cfg2d3(tk$rn, tk$N); cfg$tune <- tune
  el <- 0; m <- 0L; errs <- 0L
  for (g in c("C0_2d", "C0s_2d", "TR2")) {
    gr <- group2d3(g, seq_len(n))
    t0 <- proc.time()[["elapsed"]]
    for (s in gr$seeds) { r <- tryCatch(run_trial_v2(rule, gr$truth(s), cfg, s), error = function(e) NULL); if (is.null(r)) errs <- errs + 1L }
    el <- el + proc.time()[["elapsed"]] - t0; m <- m + length(gr$seeds)
  }
  data.frame(rule = tk$rn, N = tk$N, learn = tk$learn, setting = names(SPEC2D[[tk$rn]]$learn)[tk$learn], trials = m,
             errors = errs, s_per_trial_setting = el / m)
}
tab <- do.call(rbind, parallel::mclapply(tasks, one, mc.cores = cores, mc.preschedule = FALSE))
print(tab, row.names = FALSE, digits = 3)
agg <- aggregate(s_per_trial_setting ~ rule + N, tab, max); names(agg)[3] <- "s_per_trial"
write.csv(tab, file.path(OUT3, "timing_2d_v3_settings.csv"), row.names = FALSE)
write.csv(agg, file.path(OUT3, "timing_2d_v3.csv"), row.names = FALSE)
cat(sprintf("TIMING_2D_V3 tasks=%d errors=%d\n", nrow(tab), sum(tab$errors)))
