## summarize_o10.R -- item O10 summaries, as summarize_v5.R (item O9) for F1 and stagewise in A08 (200 patients,
## delay 0.25, continued enrollment, limit 0.10). For the V3 tuning (rep 0) and repetitions r = 1..5
## (out/tune/chosen_o10.csv) the chosen setting and c of each design is scored on the V3 reporting curves and scenarios
## of A08: saved V3 reporting trials re-scored where the chosen learning setting has them, else the V5 reporting trials
## run on the V3 seeds (out/rep/N200_r0.25_continue_t1_L5/).
## Writes
##   out/o10_summary.csv  cell x tuning x design, every summary measure of o9_summary.csv
##   out/o10_paired.csv   stagewise - F1 on the curves with a goal per tuning: difference, paired MCSE, paired 95%
##   out/o10_sd.csv       per number of patients (A02 60, A05 100, A08 200, A11 300) over the six tunings: the O9
##                        columns (mean, SD, range, variance S^2 with divisor 5, mean squared MCSE, tau2 = max(0, S^2 -
##                        mean MCSE^2), its unclipped value, tunings above 0) plus mean_pair_mcse2 = P, the mean over
##                        the 15 pairs of tunings of the squared paired MCSE of D_r - D_s on the same reporting curves,
##                        tau2_S2 = S^2 (used in the final results) and tau2_B = max(0, S^2 - P/2) (sensitivity).
##                        A02 and A11 are re-scored from the O9 choices, A05 from
##                        the O7 choices (one_drug/v4/out/tune/chosen_v4.csv), unrounded; each row is checked
##                        against o9_paired.csv / o7_paired.csv.
## Usage: Rscript --no-init-file one_drug/v5/summarize_o10.R [cores=6]
source("one_drug/v5/lib_o10.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "6"))
c3 <- cells3()
ch3 <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
ch4 <- read.csv(file.path(OD4, "out", "tune", "chosen_v4.csv"), stringsAsFactors = FALSE); ch4 <- ch4[ch4$item == "O7", ]
ch5 <- read.csv(file.path(OD5, "out", "tune", "chosen_v5.csv"), stringsAsFactors = FALSE)
ch10 <- read.csv(file.path(OD5, "out", "tune", "chosen_o10.csv"), stringsAsFactors = FALSE)
if (any(ch10$status == "tuning incomplete")) stop("O10 tuning incomplete")
od <- file.path(OD5, "out")
r4f <- function(d) { keep <- c("N", "ratio", "lim", "n_pairs", "K", "c", "rep", "n_curves", "n_goal_curves", "n_below", "n_at", "n_above")
  for (k in names(d)) if (is.numeric(d[[k]]) && !k %in% keep) d[[k]] <- round(d[[k]], 6); d }
wr <- function(d, nm) { write.csv(r4f(d), file.path(od, nm), row.names = FALSE); cat(sprintf("%s: %d rows\n", nm, nrow(d))) }
RULES <- c("F1", "stagewise")
## choice table and reporting directories of a base cell
CH <- list(A02 = ch5, A05 = ch4, A08 = ch10, A11 = ch5)
DIRS <- list(A02 = c(OD5, OD3), A05 = c(OD4, OD3), A08 = c(OD5, OD3), A11 = c(OD5, OD3))
one <- function(job, full = TRUE) {
  b <- job$base; r <- job$rep; rk0 <- c3$runkey[c3$cell_id == b]
  cid <- if (r == 0) b else sprintf("%sr%d", b, r); Y <- list(); rows <- list()
  for (rn in RULES) {
    k <- if (r == 0) ch3[ch3$cell_id == b & ch3$rule == rn, ] else CH[[b]][CH[[b]]$cell_id == cid & CH[[b]]$rule == rn, ]
    if (!nrow(k) || is.na(k$learn[1])) { message(cid, " ", rn, ": not tuned"); return(NULL) }
    grp <- if (full) REP_GROUPS3 else "RC"
    fs <- vapply(grp, function(g) rep_file_dirs(rk0, rn, k$learn[1], g, DIRS[[b]]), "")
    if (anyNA(fs)) { message(cid, " ", rn, ": reporting incomplete"); return(NULL) }
    sc <- setNames(lapply(fs, function(f) score4(readRDS(f), k$variant[1], k$c[1])), grp)
    if (full) {
      st_i <- which.min(abs(attr(sc$RC, "levels") - 0.6))
      rows[[rn]] <- cbind(data.frame(cell_id = b, N = c3$N[c3$cell_id == b], rep = r, tuning = cid, rule = rn,
        learn_name = k$learn_name[1], variant = k$variant_name[1], c = k$c[1], status = k$status[1], maxF_tune = k$maxF[1],
        correct_TR = k$correct_TR[1], reporting = if (grepl("/v5/", fs[["RC"]])) "new V5 reporting trials (V3 seeds)" else
          if (grepl("/v4/", fs[["RC"]])) "new V4 reporting trials (V3 seeds)" else "V3 reporting trials re-scored"),
        col_summary4(sc, st_i))
    }
    g <- sc$RC[sc$RC$ok & sc$RC$goal, ]; Y[[rn]] <- setNames(g$correct_sel, g$seed)
  }
  s <- Reduce(intersect, lapply(Y, names)); Y <- lapply(Y, function(y) y[s])
  p <- paired4(Y, "F1", FALSE)
  list(w = if (full) do.call(rbind, rows) else NULL, d = setNames(as.numeric(Y$stagewise) - as.numeric(Y$F1), s),
       p = cbind(data.frame(cell_id = b, rep = r, tuning = cid), p[, c("rule", "versus", "n_pairs", "diff", "mcse", "lo95", "hi95")]))
}
todo <- rbind(data.frame(base = "A08", rep = 0:5, full = TRUE),
              data.frame(base = rep(c("A02", "A05", "A11"), each = 6), rep = rep(0:5, 3), full = FALSE))
res <- parallel::mclapply(seq_len(nrow(todo)), function(i) one(todo[i, ], todo$full[i]), mc.cores = cores, mc.preschedule = FALSE)
if (any(vapply(res, function(x) is.null(x) || !is.list(x), TRUE))) { print(res[vapply(res, function(x) !is.list(x), TRUE)]); stop("O10 incomplete") }
a8 <- todo$base == "A08"
w <- do.call(rbind, lapply(res[a8], `[[`, "w")); p <- do.call(rbind, lapply(res[a8], `[[`, "p"))
wr(w, "o10_summary.csv"); wr(p, "o10_paired.csv")
## checks of the re-scored O9 and O7 differences
pall <- do.call(rbind, lapply(res, `[[`, "p"))
o9p <- read.csv(file.path(od, "o9_paired.csv"), stringsAsFactors = FALSE)
o7p <- read.csv(file.path(OD4, "out", "o7", "o7_paired.csv"), stringsAsFactors = FALSE); o7p <- o7p[o7p$rule == "stagewise", ]
dev9 <- with(merge(pall, o9p, by = c("cell_id", "rep")), max(abs(round(diff.x, 6) - diff.y), abs(round(mcse.x, 6) - mcse.y)))
x7 <- pall[pall$cell_id == "A05", ]; x7 <- x7[order(x7$rep), ]; o7p <- o7p[order(o7p$rep), ]
dev7 <- max(abs(round(x7$diff, 4) - o7p$diff), abs(round(x7$mcse, 4) - o7p$mcse))
cat(sprintf("check: re-scored A02/A11 vs o9_paired.csv largest deviation %.2g; A05 vs o7_paired.csv (4 decimals) %.2g\n", dev9, dev7))
if (dev9 > 1e-6 + 1e-12 || dev7 > 1e-4 + 1e-12) stop("re-scored differences do not reproduce O9 / O7")
## SD and variance terms per number of patients
sdrow <- function(cell) {
  ii <- which(todo$base == cell); d <- pall[pall$cell_id == cell, ]; d <- d[order(d$rep), ]
  Dl <- lapply(res[ii], `[[`, "d"); s <- names(Dl[[1]])
  if (!all(vapply(Dl, function(x) identical(names(x), s), TRUE))) stop("reporting curves differ between tunings: ", cell)
  n <- length(s); pr <- combn(length(Dl), 2)
  P <- mean(apply(pr, 2, function(ab) var(Dl[[ab[1]]] - Dl[[ab[2]]]) / n))
  S2 <- var(d$diff); M <- mean(d$mcse^2)
  data.frame(cell_id = cell, N = c3$N[c3$cell_id == cell],
             source = switch(cell, A08 = "O10 (this item)", A05 = "O7 choices, re-scored", "O9 choices, re-scored"),
             n_tunings = nrow(d), mean_diff = mean(d$diff), sd_diff = sd(d$diff), min_diff = min(d$diff), max_diff = max(d$diff),
             var_diff = S2, mean_mcse2 = M, tau2 = max(0, S2 - M), tau2_unclipped = S2 - M, n_above = sum(d$lo95 > 0),
             mean_pair_mcse2 = P, rho_reporting = 1 - P / (2 * M), tau2_S2 = S2, tau2_B = max(0, S2 - P / 2),
             tau2_B_unclipped = S2 - P / 2)
}
sdt <- do.call(rbind, lapply(c("A02", "A05", "A08", "A11"), sdrow))
if (any(sdt$n_tunings != 6)) stop("not six tunings in every cell")
write.csv(sdt, file.path(od, "o10_sd.csv"), row.names = FALSE); cat(sprintf("o10_sd.csv: %d rows\n", nrow(sdt)))
options(width = 220); print(p, row.names = FALSE, digits = 4); print(sdt, row.names = FALSE, digits = 4)
print(w[, c("tuning", "rule", "learn_name", "variant", "c", "primary", "reporting", "errors", "net_fired")], row.names = FALSE, digits = 4)
cat(sprintf("O10: A08 S^2 %.6g, tau2_B %.6g; errors %d, net_fired %d\n", sdt$var_diff[sdt$cell_id == "A08"],
            sdt$tau2_B[sdt$cell_id == "A08"], sum(w$errors), sum(w$net_fired)))
