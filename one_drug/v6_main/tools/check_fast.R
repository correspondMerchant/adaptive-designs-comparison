## tools/check_fast.R -- the light code of fast6.R against the untouched trial engine: same trials, every scalar, statistic and
## level array must be identical (identical, no tolerance), for every design, with times. New processes for each side.
source("one_drug/v6_main/lib_v6a.R"); source(file.path(OA, "lib_bsaL.R"))
K <- list(list("N200_r0_continue_t1_L5", "stagewise", 1), list("N100_r0.5_pause_t1_L5", "stagewise", 4), list("N100_r0.25_continue_t1_L10", "continual", 4), list("N200_r0.5_continue_t1_L5", "continual", 7),
  list("N200_r0.25_continue_t1_L5", "bsa", 1), list("N100_r0.25_continue_t1_L10", "bsaL", 2), list("N300_r0.5_continue_t1_L5", "F1", 1), list("N100_r0.5_continue_t0.25_L5", "F2", 1),
  list("N100_r0.25_continue_t1_L10", "F1L", 1), list("N200_r0.25_pause_t1_L5", "threestage", 4), list("N100_r0.25_continue_t1_L5", "cobe", 1), list("N100_r0.25_continue_t1_L5", "bqd", 2), list("N200_r0.25_continue_t1_L5", "rarlisted", 3))
G <- expand.grid(k = seq_along(K), g = c("TR", "C0t"), stringsAsFactors = FALSE); n <- 60L
run <- function(i) { q <- K[[G$k[i]]]; j <- as.list(mkjob(q[[1]], q[[2]], q[[3]], G$g[i], n, "tune")); j$out <- tempfile(tmpdir = file.path(OUTA, "check")); load_rule3(q[[2]]); x <- run_job4(j); unlink(j$out); x }
A <- parallel::mclapply(seq_len(nrow(G)), run, mc.cores = 1, mc.preschedule = FALSE)
source(file.path(OA, "fast6.R")); for (r in unique(vapply(K, `[[`, "", 2))) load_rule3(r)
B <- parallel::mclapply(seq_len(nrow(G)), run, mc.cores = 1, mc.preschedule = FALSE)
k <- setdiff(SCAL3, "t_rule"); bad <- 0
for (i in seq_len(nrow(G))) { a <- A[[i]]; b <- B[[i]]; ok <- identical(a$scal[, k], b$scal[, k]) && identical(a$st, b$st) && identical(a$lev, b$lev) && !length(a$errors) && !length(b$errors); bad <- bad + !ok
  cat(sprintf("%-30s %-10s %-4s identical %s  %.1f -> %.1f ms\n", K[[G$k[i]]][[1]], K[[G$k[i]]][[2]], G$g[i], ok, a$ms_per_trial, b$ms_per_trial)) }
cat("CHECK_FAST_DONE differences", bad, "\n")
