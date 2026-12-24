## s2_screen.R -- step 2: differences of every adaptive design from F1, F2 and F1L on the curves with a goal, paired
## Monte Carlo standard errors, and the screen: interval with tau = 0 and the normal quantile above 0 against every
## eligible fixed design. Designs that pass need repeated tunings. K = number of designs other than F1 in the kind, as V5
## (F1L is a comparator, not counted). Writes out/s2_diffs.rds / .csv.
source("one_drug/v6_main/lib_v6a.R")
w <- readRDS(file.path(OUTA, "summary_v6a.rds")); Y <- readRDS(file.path(OUTA, "scored_rc.rds"))
R <- NULL
for (cid in CELLS$cell_id) { x <- w[w$cell_id == cid, ]; K <- sum(!x$rule %in% c("F1", "F1L")); z <- qnorm(1 - 0.025 / K)
  for (a in setdiff(x$rule, FIXED6)) for (f in FIXED6) { q <- dm6(Y[[cid]][[a]], Y[[cid]][[f]])
    R <- rbind(R, data.frame(cell = cid, design = a, versus = f, d = q[["d"]], m = q[["m"]], K = K, z = z, lo0 = q[["d"]] - z * q[["m"]],
      elig = x$eligible[x$rule == a], elig_fixed = x$eligible[x$rule == f])) } }
saveRDS(R, file.path(OUTA, "s2_diffs.rds")); write.csv(R, file.path(OUTA, "s2_diffs.csv"), row.names = FALSE)
cat("fixed designs not eligible:\n"); print(w[w$rule %in% FIXED6 & !w$eligible, c("cell_id", "rule")])
p <- aggregate(lo0 ~ cell + design + elig, R[R$elig_fixed, ], min); p <- p[p$lo0 > 0, ]; print(p[order(p$cell), ], row.names = FALSE)
v <- R[R$versus == "F1" & R$lo0 > 0 & R$elig, ]; cat("above F1 only by the screen:", paste(v$cell, v$design), "\n")
old <- read.csv(file.path(OD5, "out/o10_widened.csv")); e <- merge(R[R$versus == "F1", ], old, by = c("cell", "design"))
cat("vs o10_widened.csv: rows", nrow(e), "with |d| difference > 1e-6:", sum(abs(e$d.x - e$d.y) > 1e-6), "; |m| > 1e-6:", sum(abs(e$m.x - e$m.y) > 1e-6), "; K differs", sum(e$K.x != e$K.y), "\n")
write.csv(p, file.path(OUTA, "s2_need.csv"), row.names = FALSE)
