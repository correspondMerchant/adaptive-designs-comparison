## widen_o10.R -- widened intervals for the 23 kinds of trial of one drug,
## with the variance between tunings at 200 patients measured by item O10 instead of interpolated.
## Input: out/o9_widened.csv (difference d of every design from F1 on the V3 reporting curves with a goal, paired
##   MCSE m, max-t critical value of the kind from the single-tuning correlations, eligibility; it reproduces
##   one_drug/v4/out/o1/paired.csv) and out/o10_sd.csv (S^2 and P per number of patients). O9 outputs are read,
##   never written.
## Rule (main): tau2 = S^2 (divisor n - 1 = 5, no Monte Carlo error subtracted) of the kind's number of patients
##   (60: A02, 100: A05, 200: A08 = O10, 300: A11); interval d +/- z sqrt(m^2 + tau2), z = Bonferroni z(1 - 0.025/K),
##   K = number of designs other than F1 in the kind; better = lower end > 0.
## Also: better_maxt (same tau2, the max-t critical value crit_maxt of o9_widened.csv instead of z); better_Bsens
##   (Bonferroni z, tau2 = max(0, S^2 - P/2), sensitivity; P = mean over the 15 pairs of
##   tunings of the squared paired MCSE of the difference between two tunings' differences on the same curves).
## Check: with the interpolated 200-patient value (S^2(100) + S^2(300)) / 2 = 0.000269, the count must
##   be 6 of 23 (A07, A10, A11, A12, A20, A23) under both critical values.
## Adaptive design = every design except F1 and F2; a kind counts when an eligible
##   adaptive design is better (the paper's count; eligibility from one_drug/v3/out/summary_v3.csv, tuned).
## Writes out/o10_widened.csv and out/o10_counts.csv.
## Usage: Rscript --no-init-file one_drug/v5/widen_o10.R
OD5 <- "one_drug/v5"
w <- read.csv(file.path(OD5, "out", "o9_widened.csv"), stringsAsFactors = FALSE)
sdt <- read.csv(file.path(OD5, "out", "o10_sd.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(w) == 166, length(unique(w$cell)) == 23, setequal(sdt$N, c(60, 100, 200, 300)))
S2 <- setNames(sdt$tau2_S2, sdt$N); TB <- setNames(sdt$tau2_B, sdt$N)
interp200 <- (S2[["100"]] + S2[["300"]]) / 2
key <- as.character(w$N)
w$tau2 <- S2[key]; w$tau2_B <- TB[key]; w$z <- qnorm(1 - 0.025 / w$K)
se <- sqrt(w$mcse^2 + w$tau2); seB <- sqrt(w$mcse^2 + w$tau2_B)
out <- data.frame(cell = w$cell, design = w$design, d = w$difference, m = w$mcse, tau2 = w$tau2, z = w$z,
  lower = w$difference - w$z * se, upper = w$difference + w$z * se,
  better_bonf = ifelse(w$difference - w$z * se > 0, "yes", "no"),
  better_maxt = ifelse(w$difference - w$crit_maxt * se > 0, "yes", "no"),
  better_Bsens = ifelse(w$difference - w$z * seB > 0, "yes", "no"),
  N = w$N, K = w$K, adaptive = w$adaptive, eligible = w$eligible, crit_maxt = w$crit_maxt,
  lower_maxt = w$difference - w$crit_maxt * se, tau2_B = w$tau2_B, lower_Bsens = w$difference - w$z * seB,
  lower_unwidened_maxt = w$lower_unwidened, better_unwidened_maxt = w$better_unwidened,
  tau2_break_bonf = ifelse(w$difference > 0, (w$difference / w$z)^2 - w$mcse^2, NA_real_),
  tau2_break_maxt = ifelse(w$difference > 0, (w$difference / w$crit_maxt)^2 - w$mcse^2, NA_real_),
  stringsAsFactors = FALSE)
o <- out; for (k in c("d", "m", "tau2", "z", "lower", "upper", "crit_maxt", "lower_maxt", "tau2_B", "lower_Bsens",
                     "lower_unwidened_maxt", "tau2_break_bonf", "tau2_break_maxt")) o[[k]] <- round(o[[k]], 7)
write.csv(o, file.path(OD5, "out", "o10_widened.csv"), row.names = FALSE)
## counts
kinds_of <- function(yes, sel) sort(unique(out$cell[sel & yes]))
ad <- out$adaptive; el <- out$eligible
lo_with <- function(t200, crit = "bonf", tauv = S2) {
  t <- tauv[key]; if (!is.null(t200)) t[w$N == 200] <- t200
  zz <- if (crit == "bonf") w$z else w$crit_maxt
  w$difference - zz * sqrt(w$mcse^2 + t) > 0 }
variants <- list(
  list("Bonferroni, tau2 = S^2 by size, 200 from O10", out$better_bonf == "yes"),
  list("max-t, tau2 = S^2 by size, 200 from O10", out$better_maxt == "yes"),
  list("Bonferroni, tau2 = max(0, S^2 - P/2) by size (B's estimator; sensitivity)", out$better_Bsens == "yes"),
  list("unwidened max-t (single tuning, the V3/V4 verdict)", out$better_unwidened_maxt == "yes"),
  list("check: Bonferroni, tau2 = S^2, 200 interpolated", lo_with(interp200, "bonf")),
  list("check: max-t, tau2 = S^2, 200 interpolated", lo_with(interp200, "maxt")))
JA <- c("A07", "A10", "A11", "A12", "A20", "A23")
ct <- do.call(rbind, lapply(variants, function(v) {
  ke <- kinds_of(v[[2]], ad & el); ka <- kinds_of(v[[2]], ad)
  data.frame(variant = v[[1]], n_kinds = 23, eligible_adaptive_better = length(ke), kinds = paste(ke, collapse = " "),
    any_adaptive_better = length(ka), kinds_any = paste(ka, collapse = " "),
    stagewise_eligible_better = length(kinds_of(v[[2]], out$design == "stagewise" & el)),
    adaptive_rows_better = sum(v[[2]] & ad), adaptive_rows = sum(ad),
    vs_interpolated_gained = paste(setdiff(ke, JA), collapse = " "), vs_interpolated_lost = paste(setdiff(JA, ke), collapse = " "),
    stringsAsFactors = FALSE) }))
ct$tau2_200 <- c(S2[["200"]], S2[["200"]], TB[["200"]], 0, interp200, interp200)
write.csv(ct, file.path(OD5, "out", "o10_counts.csv"), row.names = FALSE)
options(width = 250)
cat(sprintf("tau2 = S^2: 60 %.6f, 100 %.6f, 200 %.6f (O10; interpolated %.6f), 300 %.6f\n", S2[["60"]], S2[["100"]], S2[["200"]],
            interp200, S2[["300"]]))
cat(sprintf("tau2_B = max(0, S^2 - P/2): 60 %.6f, 100 %.6f, 200 %.6f, 300 %.6f\n", TB[["60"]], TB[["100"]], TB[["200"]], TB[["300"]]))
print(ct[, c("variant", "eligible_adaptive_better", "kinds", "any_adaptive_better", "adaptive_rows_better", "vs_interpolated_gained", "vs_interpolated_lost")], row.names = FALSE)
chk <- ct$kinds[5] == paste(JA, collapse = " ") && ct$kinds[6] == paste(JA, collapse = " ")
cat(sprintf("check against the earlier count (6 of 23, %s) with the interpolated value: %s\n", paste(JA, collapse = " "), if (chk) "reproduced" else "NOT reproduced"))
## differing results between the Bonferroni and the max-t value
dd <- out[ad & el & out$better_bonf != out$better_maxt, ]
cat(sprintf("eligible adaptive rows where Bonferroni and max-t differ: %d\n", nrow(dd))); if (nrow(dd)) print(dd[, 1:11], row.names = FALSE)
s <- out[out$design == "stagewise" | (ad & el & (out$better_bonf == "yes" | out$better_unwidened_maxt == "yes")), ]
s <- s[order(s$cell, s$design), c("cell", "N", "design", "eligible", "d", "m", "tau2", "z", "lower", "lower_maxt", "lower_Bsens",
                                  "tau2_break_bonf", "better_unwidened_maxt", "better_bonf", "better_maxt", "better_Bsens")]
print(s, row.names = FALSE, digits = 4)
if (!chk) quit(status = 1)
