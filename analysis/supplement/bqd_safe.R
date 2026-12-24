## bqd_safe.R -- quasi-likelihood design at its present constants: share of the false selections in Scenario 7 that are safe doses. Writes calc/out/bqd_safe.csv.
suppressWarnings(source("one_drug/v6_main/lib_v6a.R"))
D <- "analysis/supplement/out/"; cb <- readRDS(file.path(OUTB, "tune/chosen_v6.rds")); L <- NULL
for (i in seq_len(nrow(CELLS))) { id <- CELLS$cell_id[i]; k <- cb[cb$cell_id == id & cb$rule == "bqd", ]; x <- readRDS(job_out3(OUTB, "rep", CELLS$runkey[i], "bqd", k$learn, "S7")); if (dim(x$st)[2] == 4) x$st <- x$st[, 3:4, , drop = FALSE]
  s <- score4(x, k$variant, k$c); if (i == 1) print(names(s)); f <- s$false_sel; u <- if ("unsafe_sel" %in% names(s)) s$unsafe_sel else stop("no unsafe_sel"); L <- rbind(L, data.frame(cell_id = id, n_false = sum(f), false = mean(f), safe_share = mean(!u[f]))) }
print(L, digits = 3); write.csv(L, paste0(D, "bqd_safe.csv"), row.names = FALSE); cat("pooled", sum(L$n_false * L$safe_share) / sum(L$n_false), "\nBQDSAFE_DONE\n")
