# c4_summ_v4.R -- item C4: tuning replication in the main trial at ICC 0.10. For the V3 tuning (rep 0; V3 choices
# and, for B2L, the V4 C2 choice) and the five new tunings (rep 1..5; centers/v4/c4/rep<r>/B_main_icc0.100/
# chosen.json, null-set seeds 20261206 + 20e6 + 1e6 r + i, tuning curves drawn from seed 20261206 + 20e6 + 1e6 r +
# 500000): per repetition, design (B2, B3, B3-2, B2L) and limit, the chosen c and variance option, and the re-scored
# saved reporting trials (the chosen learning run is the only run of these designs, so no new reporting trials are
# needed): primary, shortfall, held-out false selection (BS0, BS7) and the paired difference from B2 of the same
# repetition (paired 95%). Then the standard deviation over the six tunings of each quantity.
# Writes c4_reps.csv, c4_sd.csv. Usage: Rscript --no-init-file centers/v4/c4_summ_v4.R
source("centers/v4/common_v4.R")
source("centers/v4/lib_tables_v4.R")
DSG <- "main"; ICC <- 0.10; CELL <- cell_id_v3(DSG, ICC)
.SV3 <- list(icc = ICC, k = NULL, S = scen_v3(ICC))
LABS <- c("B2", "B3", "B3-2", "B2L")
rd_of <- function(lab) if (lab == "B2L") file.path(V4B, "cells", CELL, "report") else file.path(V3B, "cells", CELL, "report")
ch_file <- function(r, lab) if (r == 0) { if (lab == "B2L") file.path(V4B, "cells", CELL, "chosen.json") else file.path(V3B, "cells", CELL, "chosen.json") } else
  file.path(V4B, "c4", sprintf("rep%d", r), CELL, "chosen.json")
.RC <- new.env()
get_sc <- function(lab, ch, t) {
  k <- paste(lab, ch$run, t); if (is.null(.RC[[k]])) .RC[[k]] <- read_runs_v3(rd_of(lab), lab, ch$run, t)
  X <- .RC[[k]]; if (is.null(X)) stop("missing ", lab, " ", t)
  score_v3(select_v3(DES_V3[[lab]]$kind, X$st, ch$opt, ch$c), X$rows, t, ICC, DSG)
}
ROWS <- list()
for (r in 0:5) for (lim in LIMITS_V3) {
  SC <- list(); info <- list()
  for (lab in LABS) {
    f <- ch_file(r, lab); if (!file.exists(f)) { cat("missing", f, "\n"); next }
    CH <- fromJSON(f, simplifyVector = FALSE)
    ch <- CH[[which(vapply(CH, function(x) x$design == lab && abs(x$lim - lim) < 1e-9, TRUE))]]
    sc <- get_sc(lab, ch, "RCURVE"); SC[[lab]] <- sc[sc$reachable, ]
    h <- max(mean(get_sc(lab, ch, "BS0")$false_sel), mean(get_sc(lab, ch, "BS7")$false_sel))
    info[[lab]] <- data.frame(rep = r, lim = lim, rule = lab, c = ch$c, option = ch$opt, tune_fsel_max = ch$fsel_max,
      tune_correct = ch$tune_correct, primary = mean(SC[[lab]]$sel_correct), shortfall = mean(SC[[lab]]$sel_short),
      fsel_heldout = h, stringsAsFactors = FALSE)
  }
  for (lab in names(info)) {
    if (lab == "B2" || is.null(SC$B2)) { info[[lab]]$diff_B2 <- 0; info[[lab]]$diff_B2_mcse <- 0; info[[lab]]$short_diff_B2 <- 0 }
    else { p <- paired_sim_v4(list(a = SC[[lab]], b = SC$B2), "a", "b", "sel_correct", 1)
      q <- paired_sim_v4(list(a = SC[[lab]], b = SC$B2), "a", "b", "sel_short", 1)
      info[[lab]]$diff_B2 <- p$diff; info[[lab]]$diff_B2_mcse <- p$mcse_paired; info[[lab]]$short_diff_B2 <- q$diff }
    info[[lab]]$diff_B2_lo95 <- info[[lab]]$diff_B2 - 1.96 * info[[lab]]$diff_B2_mcse
    info[[lab]]$diff_B2_hi95 <- info[[lab]]$diff_B2 + 1.96 * info[[lab]]$diff_B2_mcse
    ROWS[[length(ROWS) + 1]] <- info[[lab]]
  }
}
D <- do.call(rbind, ROWS)
write.csv(f4(D), file.path(V4B, "c4_reps.csv"), row.names = FALSE)
nrep <- tapply(D$rep, paste(D$rule, D$lim), function(v) length(unique(v)))
S <- do.call(rbind, lapply(split(D, list(D$rule, D$lim), drop = TRUE), function(X) data.frame(rule = X$rule[1], lim = X$lim[1],
  n_tunings = nrow(X), options = paste(names(tb <- table(X$option)), tb, sep = ":", collapse = " "),
  c_mean = mean(X$c), c_sd = sd(X$c), primary_mean = mean(X$primary), primary_sd = sd(X$primary),
  shortfall_mean = mean(X$shortfall), shortfall_sd = sd(X$shortfall), diff_B2_mean = mean(X$diff_B2), diff_B2_sd = sd(X$diff_B2),
  diff_B2_min = min(X$diff_B2), diff_B2_max = max(X$diff_B2), mcse_paired_mean = mean(X$diff_B2_mcse),
  better_than_B2 = sum(X$diff_B2_lo95 > 0), fsel_heldout_max = max(X$fsel_heldout), stringsAsFactors = FALSE)))
write.csv(f4(S), file.path(V4B, "c4_sd.csv"), row.names = FALSE)
cat("Per repetition (limit 0.10): rep | design | option | c | primary | shortfall | held-out | diff vs B2 (paired 95%)\n")
X <- D[D$lim == 0.10, ]; X <- X[order(X$rule, X$rep), ]
for (i in seq_len(nrow(X))) cat(sprintf("| %d | %s | %s | %.4f | %.4f | %.4f | %.4f | %+.4f [%+.4f, %+.4f] |\n", X$rep[i], X$rule[i], X$option[i],
  X$c[i], X$primary[i], X$shortfall[i], X$fsel_heldout[i], X$diff_B2[i], X$diff_B2_lo95[i], X$diff_B2_hi95[i]))
cat("\nOver the tunings: design | limit | n | options | c mean (sd) | primary mean (sd) | shortfall mean (sd) | diff vs B2 mean (sd) [min, max] | mean paired MCSE | better than B2\n")
for (i in seq_len(nrow(S))) cat(sprintf("| %s | %.2f | %d | %s | %.4f (%.4f) | %.4f (%.4f) | %.4f (%.4f) | %+.4f (%.4f) [%+.4f, %+.4f] | %.4f | %d |\n",
  S$rule[i], S$lim[i], S$n_tunings[i], S$options[i], S$c_mean[i], S$c_sd[i], S$primary_mean[i], S$primary_sd[i], S$shortfall_mean[i],
  S$shortfall_sd[i], S$diff_B2_mean[i], S$diff_B2_sd[i], S$diff_B2_min[i], S$diff_B2_max[i], S$mcse_paired_mean[i], S$better_than_B2[i]))
cat(sprintf("C4_SUMM tunings=%d rows=%d\n", length(unique(D$rep)), nrow(D)))
