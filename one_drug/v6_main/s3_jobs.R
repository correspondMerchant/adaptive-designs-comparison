## s3_jobs.R -- job lists of the repeated tunings for the kinds in which the LAGO design passes the screen of s2 while
## eligible. phase=tune: repetitions 1..9 of F1, F2, F1L and stagewise (every learning setting, C0, C0n, C0t and TR, 1000
## trials each) that are not saved already. phase=rep: reporting trials (RC, 5000 curves, V3 seeds) of learning settings that
## a repetition chose and that have none. Usage: Rscript --no-init-file s3_jobs.R phase=tune|rep [cells=..] [rules=..] [tag=..]
source("one_drug/v6_main/lib_v6a.R")
a <- commandArgs(TRUE); g <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(paste0("^", k, "="), "", x[1]) else d }
ph <- g("phase", "tune"); need <- read.csv(file.path(OUTA, "s2_need.csv")); need <- need[need$design == "stagewise", ]   # A14 and A16 too: step 2 names every design that passes the screen
cs <- strsplit(g("cells", paste(need$cell, collapse = ",")), ",")[[1]]; rl <- strsplit(g("rules", "F1,F2,F1L,stagewise"), ",")[[1]]; tag <- g("tag", "D2")
J <- list(); add <- function(x) J[[length(J) + 1L]] <<- x
for (cid in cs) { rk <- CELLS$runkey[CELLS$cell_id == cid]; REP_BASE5 <- BASE_OF(rk)
  for (r in 1:(NTUNE - 1L)) { if (ph == "tune") tune_curves_rep4(CELLS$nlev[CELLS$cell_id == cid], r)
    for (rn in rl) if (ph == "tune") { for (l in seq_along(SPEC3[[rn]]$learn)) for (gr in TUNE_GROUPS3)
        if (is.na(tune_file(rk, rn, l, gr, r))) add(mkjob(rk, rn, l, gr, 1000L, "tune", r)) }
      else { k <- choose6(cid, rn, r); if (is.null(k)) stop("tuning incomplete ", cid, rn, r)
        if (is.na(rep_file6(rk, rn, k$learn, "RC"))) add(mkjob(rk, rn, k$learn, "RC", 5000L, "rep")) } } }
J <- if (length(J)) do.call(rbind, J) else mkjob(CELLS$runkey[1], "F1", 1, "RC", 0L, "rep")[0, ]; J <- J[!duplicated(J$out), ]
f <- file.path(OUTA, sprintf("jobs_%s_%s.csv", ph, tag)); write.csv(J, f, row.names = FALSE)
cat(ph, "jobs", nrow(J), "trials", sum(J$R), f, "\n"); if (nrow(J)) print(xtabs(~ runkey + rule, J))
