# combine_v3.R -- Step 7: joins the per-cell outputs of the six centers cells into
#   summary_centers_v3.csv, paired_centers_v3.csv, tuning_centers_v3.csv, rec_inputs_centers_v3.csv (centers/v3/)
# and prints the tables used in (chosen setting and c per cell, primary score / shortfall / held-out
# false selection, recommendation inputs, errors, net_fired).
# Usage: Rscript --no-init-file centers/v3/combine_v3.R
source("centers/v3/common_v3.R")
root <- file.path(V3B, "cells")
rd <- function(f) { X <- lapply(CELLS_V3$cell_id, function(c) { p <- file.path(root, c, f)
  if (file.exists(p)) { D <- read.csv(p, stringsAsFactors = FALSE, colClasses = c(lim = "character"))
    if (f != "tune_table.csv") D$lim[D$lim %in% c("0.05", "0.1", "0.10")] <- sprintf("%.2f", as.numeric(D$lim[D$lim %in% c("0.05", "0.1", "0.10")]))
    D } })
  do.call(rbind, X) }
S <- rd("summary.csv"); P <- rd("paired.csv"); T <- rd("tune_table.csv"); R <- rd("rec_inputs.csv")
write.csv(S, file.path(V3B, "summary_centers_v3.csv"), row.names = FALSE)
write.csv(P, file.path(V3B, "paired_centers_v3.csv"), row.names = FALSE)
write.csv(T, file.path(V3B, "tuning_centers_v3.csv"), row.names = FALSE)
write.csv(R, file.path(V3B, "rec_inputs_centers_v3.csv"), row.names = FALSE)
cat(sprintf("cells with summaries %d of %d\n", length(unique(S$cell_id)), nrow(CELLS_V3)))
# errors (failed trials) and net_fired (selection outside the package box; the Set B analogue of the safety net)
U <- S[!duplicated(S[, c("cell_id", "rule", "setting", "scen")]) & !grepl("^RAND_", S$scen), ]
fail_rows <- sum(U$failed, na.rm = TRUE)
netf <- sum(U$net_fired, na.rm = TRUE)
tune_err <- sum(vapply(list.files(file.path(V3B, "logs"), pattern = "^tune_.*log$", full.names = TRUE), function(f) {
  l <- grep("trial errors", readLines(f), value = TRUE); sum(as.numeric(sub(".*trial errors ", "", l))) }, 0))
cat(sprintf("trial errors: reporting %d, tuning %d; net_fired %d\n", fail_rows, tune_err, netf))
fail_rows <- fail_rows + tune_err
f3 <- function(x) sprintf("%.3f", x)
cat("\nChosen learning setting and c (limit 0.10; tuning max false selection, tuning correct):\n")
CH <- T[T$chosen & T$lim == 0.10, ]
for (i in seq_len(nrow(CH))) cat(sprintf("| %s | %s | %s | %.4f | %s | %s |\n", CH$cell_id[i], CH$design[i], CH$setting[i], CH$c[i],
                                        f3(CH$fsel_max[i]), f3(CH$tune_correct[i])))
cat("\nPer cell (limit 0.10): primary | shortfall | scenario mean | held-out max fsel | eligible | diff vs B2 (mcse) | status\n")
X <- R[R$lim == "0.10", ]
for (i in seq_len(nrow(X))) cat(sprintf("| %s | %s | %s | %s | %s | %s | %s | %+.3f (%.3f) | %s |\n", X$cell_id[i], X$rule[i], f3(X$primary[i]),
  f3(X$shortfall[i]), f3(X$scen_mean[i]), f3(X$fsel_heldout[i]), X$eligible[i], X$diff_fixed[i], X$diff_fixed_mcse[i],
  if (X$best[i] && X$tradeoff[i]) "best, trade-off" else if (X$best[i] && X$recommended[i]) "best, recommended" else if (X$best[i]) "best" else if (X$recommended[i]) "recommended" else if (X$tradeoff[i]) "trade-off" else "-"))
cat("\nMis-planned column (constants tuned at ICC 0.10, same size): primary | shortfall | held-out max fsel | status\n")
X <- R[R$lim == "misplanned", ]
for (i in seq_len(nrow(X))) cat(sprintf("| %s | %s | %s | %s | %s | %s |\n", X$cell_id[i], X$rule[i], f3(X$primary[i]), f3(X$shortfall[i]),
  f3(X$fsel_heldout[i]), if (X$best[i] && X$tradeoff[i]) "best, trade-off" else if (X$best[i]) "best" else if (X$recommended[i]) "recommended" else if (X$tradeoff[i]) "trade-off" else "-"))
cat(sprintf("\nV3_COMBINE cells=%d errors=%d net_fired=%d\n", length(unique(S$cell_id)), fail_rows, netf))
# limit flag: does the best / recommended set change when the limit moves to 0.05 or 0.20?
cat("\nLimit flag: best and recommended per limit\n")
for (cl in unique(R$cell_id)) {
  txt <- vapply(c("0.05", "0.10", "0.20", "misplanned"), function(ll) { X <- R[R$cell_id == cl & R$lim == ll, ]
    if (!nrow(X)) return("-")
    sprintf("best %s; rec {%s}; trade-off {%s}", paste(X$rule[X$best], collapse = ","), paste(X$rule[X$recommended], collapse = ","),
            paste(X$rule[X$tradeoff], collapse = ",")) }, "")
  flag <- length(unique(txt[1:3])) > 1
  cat(sprintf("| %s | %s | %s | %s | %s | flag %s |\n", cl, txt[1], txt[2], txt[3], txt[4], if (flag) "YES" else "no"))
}
