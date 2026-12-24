## analyse_large.R -- the sensitivity result. Setting and cutoff: tuning_choice_large_N100.rds (tune_large.R). Scores the 5,000
## reporting surfaces (2,046 with a goal pair) and the 11 numbered scenarios with the V6 scoring; the factorials and the
## reported version (key ewoc2) at the V6 choices (tuning_choice_2d_v6.rds) on the same seeds. Intervals: step 2 as in
## d2_2d_v6.R (K 4, t quantile, Satterthwaite df), tau^2 of the reported version from d2_2d_v6.csv; and tau = 0.
source("two_drugs/v6_large/lib_large.R")
LIM <- 0.05; K <- 4; zb <- qnorm(1 - 0.025 / K); V <- file.path(TV6, "out")
x <- readRDS(file.path(OUT6, "tuning_choice_large_N100.rds")); x <- x[abs(x$lim - LIM) < 1e-9, ]; stopifnot(nrow(x) == 1, x$learn == 1)
ch <- readRDS(file.path(V, "tuning_choice_2d_v6.rds")); ch <- ch[ch$N == 100 & abs(ch$lim - LIM) < 1e-9 & ch$kind == "tuned", ]
new <- function(g) { R <- rep_R2d3(g); f <- vapply(seq_len(R / CHUNK2D3), function(k) job_file2d6("rep", 100, "ewoc2v4", 1, g, k), "")
  stopifnot(all(file.exists(f))); r <- combine2d3(f); stopifnot(dim(r$st)[1] == R); r }
old <- function(rn, l, g) combine2d3(find_files2d("rep", 100, rn, l, g, rep_R2d3(g) / 500))
GR <- c("RC2", SETA3_REPORT_2D); se <- function(v) sd(v) / sqrt(length(v))
N <- lapply(setNames(nm = GR), new); SN <- lapply(N, score2d3, v = x$variant, c = x$c)
o <- function(rn) ch[ch$rule == rn, ]; O <- lapply(setNames(nm = GR), function(g) old("ewoc2", o("ewoc2")$learn, g)); SO <- lapply(O, score2d3, v = o("ewoc2")$variant, c = o("ewoc2")$c)
F3 <- score2d3(old("factorial", 1, "RC2"), o("factorial")$variant, o("factorial")$c); F5 <- score2d3(old("factorial5", 1, "RC2"), o("factorial5")$variant, o("factorial5")$c)
a <- SN$RC2; e <- SO$RC2; stopifnot(all(a$ok), identical(a$seed, e$seed), identical(a$seed, F3$seed), identical(a$seed, F5$seed)); w <- a$goal5; stopifnot(sum(w) == 2046, identical(w, F3$goal5), identical(w, e$goal5))
## the two versions share all data of a trial: only the final computation differs
cs <- c("seed", "share_unsafe", "duration", "n_meetings", "mean_resp", "n_enrolled", "n_eligible"); same <- vapply(GR, function(g) identical(N[[g]]$scal[, cs], O[[g]]$scal[, cs]) && identical(N[[g]]$lev, O[[g]]$lev), TRUE)
fs <- vapply(GR[-1], function(g) mean(SN[[g]]$false_sel), 1); held <- c("S6_2d", "T10"); mf <- max(fs[held]); un <- mean(a$share_unsafe)
unm <- vapply(GR[-1], function(g) mean(SN[[g]]$share_unsafe), 1)
cell <- data.frame(cell_id = "T100_005", version = "larger final computation", key = "ewoc2v4", setting = x$setting, variant = x$variant_name, c = x$c, maxF_tuning = x$maxF, correct_TR = x$correct_TR,
  primary = mean(a$correct_sel[w]), primary_mcse = se(a$correct_sel[w]), n_primary = sum(w), low_goal = mean(a$low[w]), high_goal = mean(a$high[w]), none_goal = mean(!a$sel[w]), unsafe_pair_goal = mean(a$sel_unsafe[w]),
  false_S0 = fs[["S0_2d"]], false_S6 = fs[["S6_2d"]], false_T10 = fs[["T10"]], max_false_held = mf, max_false_mcse = se(SN[[held[which.max(fs[held])]]]$false_sel), unsafe_curves = un, unsafe_scen_max = max(unm),
  eligible = mf <= LIM + 0.03 + 1e-12 && un <= LIM_UNSAFE3 + 1e-12, errors = sum(vapply(N, function(r) length(r$errors), 1L)), net_fired = sum(vapply(SN, function(s) sum(s$net) + sum(s$net_engine, na.rm = TRUE), 1)))
d2 <- read.csv(file.path(V, "d2_2d_v6.csv")); d2 <- d2[d2$cell_id == "T100_005" & d2$rule == "ewoc2", ]
iv <- function(ver, vs, y, b, t2) { d <- mean(y - b); m <- se(y - b); s2 <- m^2 + t2; df <- if (is.na(t2)) NA else s2^2 / (t2^2 / 5); cr <- if (is.na(t2)) NA else qt(1 - 0.025 / K, df)
  data.frame(version = ver, vs = vs, d = d, mcse = m, wins = sum(y & !b), losses = sum(!y & b), lo_tau0 = d - zb * m, hi_tau0 = d + zb * m, tau = sqrt(t2), df = df, crit = cr, lo = d - cr * sqrt(s2), hi = d + cr * sqrt(s2),
             lo95 = d - 1.96 * m, hi95 = d + 1.96 * m) }
A <- a$correct_sel[w]; E <- e$correct_sel[w]; B3 <- F3$correct_sel[w]; B5 <- F5$correct_sel[w]; t3 <- d2$tau2[d2$vs == "factorial"]; t5 <- d2$tau2[d2$vs == "factorial5"]
D <- rbind(iv("larger", "factorial", A, B3, t3), iv("larger", "factorial5", A, B5, t5), iv("larger", "reported version (ewoc2)", A, E, NA), iv("reported", "factorial", E, B3, t3), iv("reported", "factorial5", E, B5, t5))
stopifnot(all(abs(D$lo[4:5] - d2$lo[match(c("factorial", "factorial5"), d2$vs)]) < 1e-12), all(abs(D$d[4:5] - d2$d[match(c("factorial", "factorial5"), d2$vs)]) < 1e-12))   # the reported row is reproduced
write.csv(cell, file.path(OUT6, "cell_large.csv"), row.names = FALSE); write.csv(D, file.path(OUT6, "d2_large.csv"), row.names = FALSE)
sc <- data.frame(scenario = GR[-1], correct = vapply(GR[-1], function(g) mean(SN[[g]]$correct_sel), 1), correct_reported = vapply(GR[-1], function(g) mean(SO[[g]]$correct_sel), 1), false = fs, false_reported = vapply(GR[-1], function(g) mean(SO[[g]]$false_sel), 1),
                 unsafe = unm, mcse_correct = vapply(GR[-1], function(g) se(SN[[g]]$correct_sel), 1)); write.csv(sc, file.path(OUT6, "scenarios_large.csv"), row.names = FALSE)
j <- function(s) ifelse(is.na(s$sel_level), 0L, s$sel_level); ag <- c(all = mean(j(a) == j(e)), goal = mean(j(a)[w] == j(e)[w]))
## which part comes from the cutoff and which from the computation: each version also at the other cutoff
x2 <- function(r, c) mean(score2d3(r, x$variant, c)$correct_sel[w]); cross <- c(larger_own = mean(A), larger_at_reported_c = x2(N$RC2, o("ewoc2")$c), reported_at_larger_c = x2(O$RC2, x$c), reported_own = mean(E))
write.csv(data.frame(measure = c("same final pair, 5000 surfaces", "same final pair, goal surfaces", names(cross)), value = c(ag, cross)), file.path(OUT6, "versions_large.csv"), row.names = FALSE)
el <- sum(vapply(N, `[[`, 1, "elapsed")) / 3600
options(width = 220); print(t(cell), quote = FALSE); print(D, row.names = FALSE, digits = 4); print(sc, row.names = FALSE, digits = 3); print(ag); print(cross); print(same)
cat("full precision lower ends:", sprintf("%s vs %s %.6f;", D$version, D$vs, D$lo), "\n")
cat(sprintf("ANALYSE_LARGE trials=%d errors=%d net_fired=%d same_trial_data=%s core_hours=%.1f\n", sum(vapply(N, function(r) nrow(r$scal), 1L)), cell$errors, cell$net_fired, all(same), el))
