## summarize_v5.R -- item O9 summaries (as item O7 of one_drug/v4/summarize_v4.R, for F1 and stagewise in A02
## and A11). For each cell and tuning (V3 = rep 0, and repetitions r = 1..5 of out/tune/chosen_v5.csv) the chosen
## setting and c of each design is scored on the V3 reporting curves and scenarios (V3 run key): saved V3 reporting
## trials re-scored where the chosen learning setting has them, else the V5 reporting trials (same V3 seeds).
## Writes out/o9_summary.csv (cell x tuning x design, every V3/V4 summary measure), out/o9_paired.csv (stagewise - F1
## on the curves with a goal per cell and tuning: difference, paired MCSE, paired 95%), out/o9_sd.csv (per cell over
## the six tunings: SD, mean, range of the difference, mean squared paired MCSE, tau^2 = max(0, variance - mean squared
## MCSE); A02, A11 from this item, A05 from one_drug/v4/out/o7/o7_paired.csv; and the pooled tau^2 over the
## three cells with equal weights).
## Usage: Rscript --no-init-file one_drug/v5/summarize_v5.R [cores=4]
source("one_drug/v5/lib_v5.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "4"))
c3 <- cells3(); c5 <- cells5()
ch3 <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
ch5 <- read.csv(file.path(OD5, "out", "tune", "chosen_v5.csv"), stringsAsFactors = FALSE)
od <- file.path(OD5, "out")
r4f <- function(d) { keep <- c("N", "ratio", "lim", "n_pairs", "K", "c", "rep", "n_curves", "n_goal_curves", "n_below", "n_at", "n_above")
  for (k in names(d)) if (is.numeric(d[[k]]) && !k %in% keep) d[[k]] <- round(d[[k]], 6); d }
wr <- function(d, nm) { write.csv(r4f(d), file.path(od, nm), row.names = FALSE); cat(sprintf("%s: %d rows\n", nm, nrow(d))) }
RULES <- c("F1", "stagewise")
one <- function(job) {
  b <- job$base; r <- job$rep; rk0 <- c3$runkey[c3$cell_id == b]
  cid <- if (r == 0) b else sprintf("%sr%d", b, r); Y <- list(); rows <- list()
  for (rn in RULES) {
    k <- if (r == 0) ch3[ch3$cell_id == b & ch3$rule == rn, ] else ch5[ch5$cell_id == cid & ch5$rule == rn, ]
    if (!nrow(k) || is.na(k$learn[1])) { message(cid, " ", rn, ": not tuned"); return(NULL) }
    sc <- load_col4(rk0, rn, k$learn[1], k$variant[1], k$c[1])
    if (is.null(sc)) { message(cid, " ", rn, ": reporting incomplete"); return(NULL) }
    st_i <- which.min(abs(attr(sc$RC, "levels") - 0.6))
    src <- rep_file4(rk0, rn, k$learn[1], "RC")
    rows[[rn]] <- cbind(data.frame(cell_id = b, N = c3$N[c3$cell_id == b], rep = r, tuning = cid, rule = rn,
      learn_name = k$learn_name[1], variant = k$variant_name[1], c = k$c[1], status = k$status[1], maxF_tune = k$maxF[1],
      correct_TR = k$correct_TR[1], reporting = if (grepl("/v5/", src)) "new V5 reporting trials (V3 seeds)" else "V3 reporting trials re-scored"),
      col_summary4(sc, st_i))
    g <- sc$RC[sc$RC$ok & sc$RC$goal, ]; Y[[rn]] <- setNames(g$correct_sel, g$seed)
  }
  s <- Reduce(intersect, lapply(Y, names)); Y <- lapply(Y, function(y) y[s])
  p <- paired4(Y, "F1", FALSE)
  list(w = do.call(rbind, rows), p = cbind(data.frame(cell_id = b, rep = r, tuning = cid), p[, c("rule", "versus", "n_pairs", "diff", "mcse", "lo95", "hi95")]))
}
todo <- expand.grid(rep = 0:5, base = c("A02", "A11"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(todo)), function(i) one(todo[i, ]), mc.cores = cores, mc.preschedule = FALSE)
if (any(vapply(res, is.null, TRUE))) stop("O9 incomplete")
w <- do.call(rbind, lapply(res, `[[`, "w")); p <- do.call(rbind, lapply(res, `[[`, "p"))
wr(w, "o9_summary.csv"); wr(p, "o9_paired.csv")
## SD over the six tunings
sdrow <- function(cell, d, src) data.frame(cell_id = cell, source = src, n_tunings = nrow(d), mean_diff = mean(d$diff),
  sd_diff = sd(d$diff), min_diff = min(d$diff), max_diff = max(d$diff), var_diff = var(d$diff), mean_mcse2 = mean(d$mcse^2),
  tau2 = max(0, var(d$diff) - mean(d$mcse^2)), tau2_unclipped = var(d$diff) - mean(d$mcse^2), n_above = sum(d$lo95 > 0))
o7 <- read.csv(file.path(OD4, "out", "o7", "o7_paired.csv"), stringsAsFactors = FALSE)
o7 <- o7[o7$rule == "stagewise", ]
sdt <- rbind(sdrow("A02", p[p$cell_id == "A02", ], "O9 (this item)"), sdrow("A05", o7, "O7 (one_drug/v4/out/o7/o7_paired.csv, 4 decimals)"),
             sdrow("A11", p[p$cell_id == "A11", ], "O9 (this item)"))
if (any(sdt$n_tunings != 6)) stop("not six tunings in every cell")
pool <- data.frame(cell_id = "pooled", source = "equal-weight mean of the three cells", n_tunings = sum(sdt$n_tunings),
  mean_diff = mean(sdt$mean_diff), sd_diff = sqrt(mean(sdt$var_diff)), min_diff = min(sdt$min_diff), max_diff = max(sdt$max_diff),
  var_diff = mean(sdt$var_diff), mean_mcse2 = mean(sdt$mean_mcse2), tau2 = mean(sdt$tau2),
  tau2_unclipped = mean(sdt$tau2_unclipped), n_above = sum(sdt$n_above))
sdt <- rbind(sdt, pool)
wr(sdt, "o9_sd.csv")
options(width = 200); print(p, row.names = FALSE, digits = 4); print(sdt, row.names = FALSE, digits = 4)
cat(sprintf("O9: pooled tau^2 %.6g (tau %.4f); errors %d, net_fired %d\n", pool$tau2, sqrt(pool$tau2), sum(w$errors), sum(w$net_fired)))
