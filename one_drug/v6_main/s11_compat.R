## s11_compat.R -- final CSV files with the column names of V3 to V5, so that the table builders can read them:
##   out/summary_v6_final.csv   every column of summary_v3.csv (tuned rows), nine V3 designs and F1L. Rows of bqd, continual and F1L
##                              from one_drug/v6_bqd_continual, the others computed here; every value of a row whose selections did not
##                              change must equal summary_v3.csv.
##   out/paired_v6_final.csv    columns of paired_v3.csv, every design against F1 ("fixed"), F2 and F1L
##   out/widened_v6_final.csv   columns of o10_widened.csv, one row per design and fixed design, with df, n_tunings, mean_d
## and out/totals_v6a.csv (trials and trial hours of this folder). Usage: Rscript --no-init-file s11_compat.R
source("one_drug/v6_main/lib_v6a.R")
v3 <- read.csv(file.path(OD3, "out/summary_v3.csv"), stringsAsFactors = FALSE); v3 <- v3[v3$column == "tuned", ]; b <- read.csv(file.path(OUTB, "summary_v6.csv"), stringsAsFactors = FALSE)
w <- readRDS(file.path(OUTA, "summary_v6a_final.rds")); se <- function(x) sd(x) / sqrt(length(x)); HS <- c("S1", "S2", "S3", "S4", "S5", "S8")
one <- function(i) { r <- w[i, ]; if (r$rule %in% c("bqd", "continual", "F1L")) { q <- b[b$cell_id == r$cell_id & b$rule == r$rule, ]; return(q[intersect(names(v3), names(q))]) }
  o <- v3[v3$cell_id == r$cell_id & v3$rule == r$rule, ]; rk <- CELLS$runkey[CELLS$cell_id == r$cell_id]; v <- match(r$variant, SPEC3[[r$rule]]$variants)
  X <- lapply(setNames(REP_GROUPS3, REP_GROUPS3), function(g) readRDS(rep_file6(rk, r$rule, r$learn, g))); S <- lapply(X, function(x) score3(x, v, r$c)); s <- S$RC; g <- s$goal; gi <- X$RC$scal[, "goal_i"]; si <- which.min(abs(X$RC$levels - 0.6))
  F <- vapply(c("S0", "S6", "S7"), function(q) mean(S[[q]]$false_sel), 1); n <- o; n$c <- r$c; n$primary <- mean(s$correct_sel[g]); n$primary_mcse <- se(s$correct_sel[g]); n$low_goal <- mean(s$low[g]); n$high_goal <- mean(s$high[g]); n$none_goal <- mean(!s$sel[g])
  n$p3_goal <- mean(s$p3[g]); n$p3_all <- mean(s$p3); n$n_goal_curves <- sum(g); n$primary_below <- mean(s$correct_sel[g & gi < si]); n$primary_at <- mean(s$correct_sel[g & gi == si]); n$primary_above <- mean(s$correct_sel[g & gi > si])
  n$scen_mean <- mean(vapply(HS, function(t) mean(S[[t]]$correct_sel), 1)); n$max_false_held <- max(F); n$false_S0 <- F[[1]]; n$false_S6 <- F[[2]]; n$false_S7 <- F[[3]]; n$false_null_curves <- mean(s$false_sel[!g]); n }
R <- parallel::mclapply(seq_len(nrow(w)), one, mc.cores = 5, mc.preschedule = FALSE); nm <- Reduce(union, lapply(R, names)); R <- do.call(rbind, lapply(R, function(x) { for (k in setdiff(nm, names(x))) x[[k]] <- NA; x[nm] }))
f <- R[R$rule == "F1" & R$policy == "continue" & R$lim == 0.10 & R$tox_ratio == 1 & R$n_levels == 5, c("N", "ratio", "primary")]
R$fixed_equiv_N <- vapply(seq_len(nrow(R)), function(i) { q <- f[f$ratio == R$ratio[i], ]; q <- q[order(q$N), ]; x <- R$primary[i]; if (is.unsorted(q$primary) || x < min(q$primary) || x > max(q$primary)) NA_real_ else exp(approx(q$primary, log(q$N), xout = x, ties = "ordered")$y) }, 1)
stopifnot(all(abs(R$primary - w$primary) < 1e-9), all(R$eligible == w$eligible), setequal(names(R), names(v3)))
m <- merge(R, v3, by = c("cell_id", "rule"), suffixes = c("", ".v3")); m <- m[!m$rule %in% c("bqd", "continual"), ]; num <- setdiff(names(v3)[vapply(v3, is.numeric, TRUE)], "c"); dif <- vapply(seq_len(nrow(m)), function(i) any(vapply(num, function(k) { a <- m[[k]][i]; z <- m[[paste0(k, ".v3")]][i]; !(is.na(a) && is.na(z)) && !isTRUE(abs(a - z) < 1e-9) }, TRUE)), TRUE)
cat("rows", nrow(R), "| rows that differ from V3 in any number (without bqd and continual):", sum(dif), "|", paste(m$cell_id[dif], m$rule[dif]), "\n")
o <- R[names(v3)]; o$c <- num17(o$c); write.csv(o, file.path(OUTA, "summary_v6_final.csv"), row.names = FALSE)
Y <- readRDS(file.path(OUTA, "scored_rc_final.rds")); P <- NULL; for (cid in names(Y)) for (a in setdiff(names(Y[[cid]]), "F1")) for (f in setdiff(FIXED6, a)) { d <- dm6(Y[[cid]][[a]], Y[[cid]][[f]])
  P <- rbind(P, data.frame(cell_id = cid, rule = a, versus = if (f == "F1") "fixed" else f, versus_rule = f, n_pairs = length(Y[[cid]][[a]]), d_primary = d[["d"]], d_primary_mcse = d[["m"]], lo95 = d[["d"]] - 1.96 * d[["m"]], hi95 = d[["d"]] + 1.96 * d[["m"]])) }
write.csv(P, file.path(OUTA, "paired_v6_final.csv"), row.names = FALSE)
L <- read.csv(file.path(OUTA, "verdict_long_final.csv")); D <- read.csv(file.path(OUTA, "verdict_design_final.csv")); k <- match(paste(L$cell_id, L$rule), paste(D$cell_id, D$rule))
write.csv(data.frame(cell = L$cell_id, design = L$rule, versus = L$versus, d = L$diff, m = L$mcse, tau2 = L$tau2, z = L$crit, lower = L$lower, upper = L$upper, better_bonf = ifelse(D$better[k], "yes", "no"), N = D$N[k], K = L$K, adaptive = TRUE, eligible = L$elig, versus_eligible = L$elig_fixed, df = L$df,
  n_tunings = L$n_tunings, mean_d = L$mean_diff, lower_tau0 = L$lo_tau0), file.path(OUTA, "widened_v6_final.csv"), row.names = FALSE)
fs <- list.files(OUTA, "_(C0|C0n|C0t|TR|RC|S[0-9])\\.rds$", recursive = TRUE, full.names = TRUE); q <- do.call(rbind, parallel::mclapply(fs, function(f) { x <- readRDS(f); data.frame(phase = if (grepl("/tune/", f)) "tuning" else "reporting", rule = x$job$rule, start = if (grepl("_s0\\.[48]", f)) "0.4 or 0.8" else "0.6", trials = nrow(x$scal), hours = x$elapsed / 3600, errors = length(x$errors), net = sum(x$scal[, "net_fired"], na.rm = TRUE)) }, mc.cores = 5))
t <- aggregate(cbind(trials, hours, errors, net) ~ phase + rule + start, q, sum); write.csv(t, file.path(OUTA, "totals_v6a.csv"), row.names = FALSE); print(t, row.names = FALSE); cat("files", length(fs), "trials", sum(q$trials), "trial hours", round(sum(q$hours), 1), "errors", sum(q$errors), "\nCOMPAT_DONE\n")
