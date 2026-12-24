## repro_large.R -- before any run: this job path (lib_large.R) reruns 20 saved trials per case and compares statistics,
## rows per pair, trial columns and seeds with identical (rule time excepted). The last case starts at trial 101, the
## first trial of the second job file here and the middle of a saved file. Seconds per trial give the estimate.
source("two_drugs/v6_large/lib_large.R")
n <- 20L; cores <- { a <- grep("^cores=", commandArgs(TRUE), value = TRUE); if (length(a)) as.integer(sub("cores=", "", a[1])) else 4L }
X <- rbind(data.frame(rule = "ewoc2v4", learn = 1, group = "TR2", N = 100, phase = "tune", ch = 1),
           data.frame(rule = "ewoc2v4", learn = 1, group = "C0s_2d", N = 100, phase = "tune", ch = 1),
           data.frame(rule = "ewoc2v4", learn = 1, group = "TR2", N = 100, phase = "tune", ch = 2),
           data.frame(rule = "ewoc2v4", learn = 2, group = "TR2", N = 100, phase = "tune", ch = 1),
           data.frame(rule = "ewoc2v4", learn = 1, group = "RC2", N = 200, phase = "rep", ch = 1),
           data.frame(rule = "ewoc2v4", learn = 1, group = "T10", N = 200, phase = "rep", ch = 1),
           data.frame(rule = "ewoc2", learn = 1, group = c("RC2", "S6_2d", "T10"), N = 100, phase = "rep", ch = 1),
           data.frame(rule = c("factorial", "factorial5"), learn = 1, group = "RC2", N = 100, phase = "rep", ch = 1))
one <- function(i) {
  x <- X[i, ]; out <- file.path(OUT6, "repro", sprintf("%s_L%d_%s_N%d_c%d.rds", x$rule, x$learn, x$group, x$N, x$ch)); if (file.exists(out)) file.remove(out)
  r <- run_job2d3(list(phase = "repro", rule = x$rule, learn = x$learn, group = x$group, chunk = x$ch, R = (x$ch - 1) * 100 + n, N = x$N, out = out, off = 0))
  nch <- c(tune = 2, RC2 = 10, x = 4)[[if (x$phase == "tune") "tune" else if (x$group == "RC2") "RC2" else "x"]]
  f0 <- find_files2d(x$phase, x$N, x$rule, x$learn, x$group, nch)[1]; s <- readRDS(f0); k <- (x$ch - 1) * 100 + seq_len(n)
  cn <- setdiff(colnames(s$scal), "t_rule"); dif <- cn[!vapply(cn, function(q) identical(r$scal[, q], s$scal[k, q]), TRUE)]
  data.frame(x, trials = nrow(r$scal), setting = r$tune$label %||% "fixed", saved_setting = s$tune$label %||% "fixed", st_same = identical(r$st, s$st[k, , , drop = FALSE]),
             lev_same = identical(r$lev, s$lev[k, , , drop = FALSE]), seeds_same = identical(r$scal[, "seed"], s$scal[k, "seed"]), scal_diff = paste(dif, collapse = " "),
             errors = length(r$errors), s_per_trial = r$ms_per_trial / 1000, s_saved = s$ms_per_trial / 1000, saved = identity(f0))
}
R <- parallel::mclapply(seq_len(nrow(X)), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, TRUE); if (any(bad)) { print(R[bad]); stop("repro failed") }
R <- do.call(rbind, R); write.csv(R, file.path(OUT6, "repro_large.csv"), row.names = FALSE); options(width = 250); print(R, row.names = FALSE, digits = 3)
s <- mean(R$s_per_trial[R$rule == "ewoc2v4" & R$N == 100])
cat(sprintf("REPRO_LARGE cases=%d all_same=%s errors=%d; %.2f s per trial at N 100: 27,000 trials %.1f core-hours, surfaces + S6_2d + T10 %.1f\n", nrow(R),
            all(R$st_same & R$lev_same & R$seeds_same & R$scal_diff %in% c("", "goal_i", "goal5_i", "goal_i goal5_i")), sum(R$errors), s, 27000 * s / 3600, 9000 * s / 3600))
