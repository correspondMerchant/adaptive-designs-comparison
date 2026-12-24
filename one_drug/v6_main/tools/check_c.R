## tools/check_c.R -- the C patient loop of one_drug/v6_bqd_continual (run_trial6) with the V3 rules of my designs against the V3 engine:
## same trials, scalars, statistics and level arrays; identical for st and lev, 1e-12 for scalars, with times.
source("one_drug/v6_main/lib_v6a.R"); source(file.path(OA, "lib_bsaL.R")); source(file.path(OA, "fast6.R"))
source(file.path(OA, "ceng6.R"))
K <- expand.grid(rk = c("N200_r0_continue_t1_L5", "N100_r0.5_pause_t1_L5", "N100_r0.25_continue_t1_L10", "N200_r0.5_continue_t0.25_L5", "N60_r0.25_continue_t1_L5"), rn = c("stagewise", "F1", "F2", "F1L", "threestage", "cobe"),
  g = c("TR", "C0t"), stringsAsFactors = FALSE); n <- 60L; bad <- 0; tm <- NULL
for (i in seq_len(nrow(K))) { rn <- K$rn[i]; for (st in if (rn == "stagewise") c(0.6, 0.4, 0.8) else 0.6) { l <- if (rn == "stagewise") 1 + i %% 5 else 1
  mk <- function() { j <- as.list(mkjob(K$rk[i], rn, l, K$g[i], n, "tune", start = st)); j$out <- tempfile(tmpdir = file.path(OUTA, "check")); j }
  a <- run_job4(j1 <- mk()); b <- run_jobC(j2 <- mk()); unlink(c(j1$out, j2$out)); k <- setdiff(SCAL3, "t_rule")
  e <- isTRUE(all.equal(a$scal[, k], b$scal[, k], tolerance = 1e-12)); s <- identical(unname(a$st), unname(b$st)); v <- identical(unname(a$lev), unname(b$lev)); ok <- e && s && v && !length(a$errors) && !length(b$errors)
  bad <- bad + !ok; tm <- rbind(tm, data.frame(rn = rn, a = a$ms_per_trial, b = b$ms_per_trial)); if (!ok) cat(K$rk[i], rn, K$g[i], st, "scal", e, "st", s, "lev", v, length(b$errors), b$errors[1], "\n") } }
print(aggregate(cbind(a, b) ~ rn, tm, mean)); cat("CHECK_C_DONE jobs", nrow(tm), "different", bad, "\n")
