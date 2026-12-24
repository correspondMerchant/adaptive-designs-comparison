## lib_o10.R -- item O10 (v5/): repeated tuning of F1 and stagewise in the 200-patient one-drug
## kind with delay 0.25, continued enrollment, limit 0.10 (V3 cell A08, run key N200_r0.25_continue_t1_L5).
## Sources lib_v5.R unchanged and only sets the repetition seed base to 40e6 (O9 used 30e6, O7 20e6): repetition r
## uses the offset 40e6 + 1e6 r for the tuning-null trial seeds and the tuning-curve draws. Its tuning curves are
## cached as out/tune_curves_L5_off40M_rep<r>.rds (the file name carries the base). Every O10 script sources this file;
## the O9 scripts never do, so the O9 seeds and outputs are not touched.
source("one_drug/v5/lib_v5.R")
REP_BASE5 <- 40e6
O10_BASE <- "A08"
## cells of item O10 (out/cells_o10.csv, written by make_jobs_o10.R)
cells_o10 <- function() read.csv(file.path(OD5, "out", "cells_o10.csv"), stringsAsFactors = FALSE)
## reporting file of (run key, rule, learning setting, group), searched in the given directories in order
rep_file_dirs <- function(rk, rn, l, g, dirs) {
  for (d in dirs) { f <- job_out3(file.path(d, "out"), "rep", rk, rn, l, g); if (file.exists(f)) return(f) }
  NA_character_
}
