## widen_v5.R -- item O9, widened intervals. For every one of the 23 one-drug kinds of trial and every design other
## than F1 at its V3 chosen constants, the max-t simultaneous 95% interval of the paired difference from F1 on the
## reporting curves with a goal, as paired4 of lib_v4_ext.R (the one_drug/v4/out/o1/paired.csv rows), with
## the variance of each difference increased by the pooled tau^2 of out/o9_sd.csv; the correlation matrix of the
## differences is unchanged, so the max-t critical value is that of paired4 (20,000 normal draws, seed 1).
## The differences are recomputed from the saved V3 reporting trials (unrounded); each row is checked against
## o1/paired.csv (diff, mcse, lo_maxt, hi_maxt to 4 decimals). Without tau^2 the intervals are those of paired.csv.
## tau2_break: the tau^2 at which the widened lower bound reaches 0 ((difference / crit)^2 - mcse^2; NA if the
## difference is not above 0), so a row is "better" exactly when tau^2 < tau2_break.
## Writes out/o9_widened.csv and out/o9_widened_counts.csv.
## Adaptive design = every design except the fixed designs F1 and F2 (F2 = fixed design with one interim analysis),
## as the one-drug count of the paper; counts are given for all
## adaptive designs and for the eligible ones (eligible column of one_drug/v3/out/summary_v3.csv, tuned
## column), the latter being the paper's count.
## Usage: Rscript --no-init-file one_drug/v5/widen_v5.R [cores=4] [tau2=<value>; default from out/o9_sd.csv]
##        [tag=<suffix of the output file names>, for sensitivity runs]
source("one_drug/v5/lib_v5.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "4")); tag <- arg("tag", "")
sdf <- file.path(OD5, "out", "o9_sd.csv")
tau2 <- as.numeric(arg("tau2", NA))
if (is.na(tau2)) { s <- read.csv(sdf, stringsAsFactors = FALSE); tau2 <- s$tau2[s$cell_id == "pooled"] }
cat(sprintf("widen_v5: pooled tau^2 = %.6g\n", tau2))
c3 <- cells3()
ch3 <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
summ <- read.csv(file.path(OD3, "out", "summary_v3.csv"), stringsAsFactors = FALSE); summ <- summ[summ$column == "tuned", ]
o1 <- read.csv(file.path(OD4, "out", "o1", "paired.csv"), stringsAsFactors = FALSE)
FIXED <- c("F1", "F2")
one <- function(i) {
  cl <- c3[i, ]; Y <- list()
  for (rn in strsplit(cl$rules, ";")[[1]]) {
    k <- ch3[ch3$cell_id == cl$cell_id & ch3$rule == rn, ]
    if (!nrow(k) || is.na(k$learn[1])) next
    sc <- load_col4(cl$runkey, rn, k$learn[1], k$variant[1], k$c[1], groups = "RC")
    if (is.null(sc)) { message(cl$cell_id, " ", rn, ": reporting trials missing"); next }
    g <- sc$RC[sc$RC$ok & sc$RC$goal, ]; Y[[rn]] <- data.frame(seed = g$seed, y = g$correct_sel)
  }
  seeds <- Reduce(intersect, lapply(Y, `[[`, "seed"))
  Yl <- lapply(Y, function(d) d$y[match(seeds, d$seed)])
  p <- paired4(Yl, "F1")                                   # exactly the o1/paired.csv computation
  oth <- p$rule; K <- length(oth)
  D <- sapply(oth, function(j) as.numeric(Yl[[j]]) - as.numeric(Yl$F1)); D <- matrix(D, ncol = K)
  n <- nrow(D); V <- cov(D) / n; s <- sqrt(diag(V)); R <- V / outer(s, s); R[!is.finite(R)] <- 0; diag(R) <- 1
  ## widened: covariance with diagonal s^2 + tau^2 and the same correlation R; max-t critical value from R
  sw <- sqrt(s^2 + tau2)
  e <- eigen(R, symmetric = TRUE); A <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), K) %*% t(e$vectors)
  set.seed(1); Z <- matrix(rnorm(20000 * K), 20000, K) %*% A
  crit <- unname(quantile(apply(abs(Z), 1, max), 0.95))
  ref <- o1[o1$cell_id == cl$cell_id, ]; ref <- ref[match(oth, ref$rule), ]
  chk <- max(abs(round(p$diff, 4) - ref$diff), abs(round(p$mcse, 4) - ref$mcse), abs(round(p$lo_maxt, 4) - ref$lo_maxt),
             abs(round(p$hi_maxt, 4) - ref$hi_maxt), abs(round(crit, 4) - round(ref$crit_maxt, 4)), na.rm = FALSE)
  el <- summ$eligible[match(paste(cl$cell_id, oth), paste(summ$cell_id, summ$rule))]
  data.frame(cell = cl$cell_id, N = cl$N, ratio = cl$ratio, policy = cl$policy, lim = cl$lim, design = oth,
             adaptive = !oth %in% FIXED, eligible = as.logical(el), n_pairs = n, K = K, difference = p$diff,
             mcse = p$mcse, se_widened = sw, crit_maxt = crit, lower = p$diff - crit * sw, upper = p$diff + crit * sw,
             better = ifelse(p$diff - crit * sw > 0, "yes", "no"), lower_unwidened = p$lo_maxt,
             better_unwidened = ifelse(p$lo_maxt > 0, "yes", "no"), check_vs_o1 = chk,
             tau2_break = ifelse(p$diff > 0, pmax(0, (p$diff / crit)^2 - s^2), NA_real_))
}
res <- parallel::mclapply(seq_len(nrow(c3)), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(res, function(x) !is.data.frame(x), TRUE); if (any(bad)) { print(res[bad]); stop("widen_v5: a cell failed") }
w <- do.call(rbind, res)
cat(sprintf("rows %d (o1/paired.csv %d); largest deviation from o1/paired.csv after rounding to 4 decimals: %.2g\n",
            nrow(w), nrow(o1), max(w$check_vs_o1)))
if (nrow(w) != nrow(o1) || max(w$check_vs_o1) > 1e-4 + 1e-12) stop("widen_v5: does not reproduce o1/paired.csv")
w$tau2 <- tau2
out <- w; for (k in c("difference", "mcse", "se_widened", "crit_maxt", "lower", "upper", "lower_unwidened", "tau2_break")) out[[k]] <- round(out[[k]], 7)
write.csv(out, file.path(OD5, "out", paste0("o9_widened", tag, ".csv")), row.names = FALSE)
kinds <- function(d) sort(unique(d$cell))
cnt <- function(sel, col) kinds(w[sel & w[[col]] == "yes", ])
rows <- list(
  list("some adaptive design better (eligible, as the paper)", w$adaptive & w$eligible),
  list("some adaptive design better (all adaptive designs)", w$adaptive),
  list("LAGO design on stages (stagewise) better (eligible)", w$design == "stagewise" & w$eligible),
  list("LAGO design on stages (stagewise) better (all)", w$design == "stagewise"))
ct <- do.call(rbind, lapply(rows, function(r) {
  a <- cnt(r[[2]], "better_unwidened"); b <- cnt(r[[2]], "better")
  data.frame(count = r[[1]], tau2 = tau2, n_kinds = 23, unwidened = length(a), widened = length(b),
             kinds_widened = paste(b, collapse = " "), kinds_lost = paste(setdiff(a, b), collapse = " ")) }))
write.csv(ct, file.path(OD5, "out", paste0("o9_widened_counts", tag, ".csv")), row.names = FALSE)
options(width = 220); print(ct, row.names = FALSE)
nb <- w[w$adaptive & w$better_unwidened == "yes", ]
cat(sprintf("adaptive rows better unwidened %d, widened %d (of %d adaptive rows)\n", nrow(nb), sum(w$adaptive & w$better == "yes"), sum(w$adaptive)))
