
## checks/independent one_engine: NON-ADAPTIVE version of the LAGO patient design (its own code, n_stages = 1, spread = 1): every
## patient cycles over start-1, start, start+1 (0.4/0.6/0.8), no interim, LAGO final rule. V3 seeds, groups, scoring.
source("one_drug/v4/lib_v4.R")
AD <- "checks/independent/one_engine"
SPEC3$stagewise$learn$st1_sp1 <- list(n_stages = 1, spread = 1, rec_conf = 0.5, use_placebo = TRUE)
cl <- cells3(); cl <- cl[cl$policy == "continue", ]; cl <- cl[!duplicated(cl$runkey), ]
cl <- cl[order(match(cl$cell_id, c("A03","A05","A08","A07","A09","A10","A11","A12","A23","A21","A22","A06","A04","A02","A01"))), ]
jobs <- list()
for (i in seq_len(nrow(cl))) for (g in c("C0t", "TR", "RC", "C0", "C0n", "S0", "S6", "S7")) {
  ph <- if (g %in% c("C0","C0n","C0t","TR")) "tune" else "rep"
  R <- if (ph == "tune") 1000L else if (g == "RC") 5000L else 1000L
  jobs[[length(jobs)+1]] <- list(job_id = length(jobs)+1, cell_id = cl$cell_id[i], rule = "stagewise", learn = 6L, group = g, R = R,
    N = cl$N[i], ratio = cl$ratio[i], policy = "continue", tox_ratio = cl$tox_ratio[i], nlev = cl$nlev[i],
    out = job_out3(file.path(AD, "out"), ph, cl$runkey[i], "stagewise", 6L, g))
}
r <- parallel::mclapply(jobs, function(j) { x <- run_job4(j); if (is.list(x)) cat(j$cell_id, j$group, length(x$errors), round(x$ms_per_trial, 1), "\n"); 1 },
                        mc.cores = 3, mc.preschedule = FALSE)
cat("DONE\n")
