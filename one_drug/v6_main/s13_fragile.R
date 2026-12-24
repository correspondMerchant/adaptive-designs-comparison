## s13_fragile.R -- how close each result is to the bound (for information, not part of the recommendation). For every design with repeated tunings, the
## smallest lower end over F1, F2 and F1L: as decided; centred on the mean over the 10 tunings with the same half width; with
## K + 1 comparisons (F1L counted); and against which fixed designs the reported tuning gave the largest of the 10 differences.
O <- "one_drug/v6_main/out/"; L <- read.csv(paste0(O, "verdict_long_final.csv")); L <- L[!is.na(L$tau2), ]
R <- do.call(rbind, lapply(split(L, paste(L$cell_id, L$rule)), function(q) { mc <- q$mean_diff - (q$diff - q$lower); k1 <- q$diff - qt(1 - 0.025 / (q$K + 1), q$df) * sqrt(q$mcse^2 + q$tau2)
  data.frame(cell_id = q$cell_id[1], rule = q$rule[1], eligible = q$elig[1], lower = min(q$lower), against = q$versus[which.min(q$lower)], lower_mean_centred = min(mc), against_mean = q$versus[which.min(mc)], lower_K_plus_1 = min(k1),
    largest_of_tunings_against = paste(c(q$versus[abs(q$diff - q$max_diff) < 1e-12], if (!any(abs(q$diff - q$max_diff) < 1e-12)) "none"), collapse = "+")) }))
write.csv(R, paste0(O, "fragile_v6.csv"), row.names = FALSE); R[, c(4, 6, 8)] <- round(R[, c(4, 6, 8)], 4); options(width = 200); print(R, row.names = FALSE)
