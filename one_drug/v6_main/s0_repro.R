## s0_repro.R -- before new runs: the V6 job path (lib_v6a.R, job rows of mkjob, repetition bases) reproduces saved trials of
## V3 (reporting and tuning), V4 (F1L; repetition base 20e6), V5 (30e6, 40e6) and the independent recomputation (70e6) exactly.
source("one_drug/v6_main/lib_v6a.R"); source(file.path(OA, "lib_bsaL.R")); source(file.path(OA, "fast6.R"))
T <- list(list("N100_r0.25_continue_t1_L5", "F1", 1, "RC", "rep", 0), list("N200_r0.5_continue_t1_L5", "F2", 1, "RC", "rep", 0),
  list("N300_r0_continue_t1_L5", "stagewise", 1, "RC", "rep", 0), list("N100_r0.25_continue_t1_L10", "F1L", 1, "RC", "rep", 0),
  list("N200_r0.25_pause_t1_L5", "F2", 1, "C0t", "tune", 0), list("N200_r0.25_continue_t1_L5", "F1L", 1, "TR", "tune", 0),
  list("N100_r0.25_continue_t1_L5", "F1", 1, "C0t", "tune", 1), list("N100_r0.25_continue_t1_L5", "stagewise", 2, "TR", "tune", 4),
  list("N60_r0.25_continue_t1_L5", "stagewise", 3, "TR", "tune", 2), list("N200_r0.25_continue_t1_L5", "F1", 1, "TR", "tune", 5),
  list("N200_r0.5_continue_t1_L5", "stagewise", 1, "TR", "tune", 3), list("N200_r0.25_pause_t1_L5", "stagewise", 4, "C0t", "tune", 2),
  list("N100_r0.25_continue_t1_L10", "stagewise", 1, "TR", "tune", 1), list("N100_r0.25_continue_t1_L10", "continual", 4, "RC", "rep", 0))
n <- 60L; tmp <- file.path(OUTA, "check"); dir.create(tmp, showWarnings = FALSE)
one <- function(q) { names(q) <- c("rk", "rn", "l", "g", "ph", "r")
  f <- if (q$ph == "tune") tune_file(q$rk, q$rn, q$l, q$g, q$r) else rep_file6(q$rk, q$rn, q$l, q$g); o <- readRDS(f)
  j <- as.list(mkjob(q$rk, q$rn, q$l, q$g, n, q$ph, q$r)); j$out <- tempfile(tmpdir = tmp); REP_BASE5 <<- j$base; x <- run_job4(j); unlink(j$out)
  k <- setdiff(SCAL3, "t_rule"); d <- sum(rowSums(!(x$scal[, k] == o$scal[1:n, k] | (is.na(x$scal[, k]) & is.na(o$scal[1:n, k])))) > 0)
  e <- isTRUE(all.equal(x$st, o$st[1:n, , , drop = FALSE], tolerance = 0)) && isTRUE(all.equal(x$lev, o$lev[1:n, , , drop = FALSE], tolerance = 0))
  sprintf("%-28s %-10s L%d %-4s %-5s rep %d base %.0f: trials that differ %d of %d, statistics identical %s  [%s]", q$rk, q$rn, q$l, q$g, q$ph, q$r, j$base, d, n, e, identity(f)) }
r <- unlist(parallel::mclapply(T, one, mc.cores = 5)); cat(r, sep = "\n")
cat("REPRO_DONE failures", sum(!grepl("differ 0 of.*identical TRUE", r)), "\n")
