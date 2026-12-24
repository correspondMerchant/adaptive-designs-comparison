## repro_2d_v6.R -- before any V6 run: the V6 library reruns the first n saved trials of every design that V6 runs again
## and compares statistics, per-pair rows, per-trial columns and seeds with identical (rule time excepted). For the two
## factorials and LAGO the engine's own selection may differ (order of pairs), so rec_i and what depends on it are listed.
## stagewise6 is also run with the V4 (unrounded) order put back: then its statistics at eligible pairs must equal V4.
## Seconds per trial give the estimate of core-hours. Usage: Rscript --no-init-file repro_2d_v6.R [n=20] [cores=12]
source("two_drugs/v6/lib_2d_v6.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 20)); cores <- as.integer(arg("cores", 12))
X <- rbind(
  data.frame(rule = "ewoc2v4", learn = 1:2, group = "TR2", N = 200, phase = "tune_r1", off = 21e6),
  data.frame(rule = "ewoc2v4", learn = 1:2, group = "C0s_2d", N = 200, phase = "tune_r2", off = 22e6),
  data.frame(rule = "ewoc2", learn = 1:2, group = "TR2", N = 100, phase = "tune", off = 0),
  data.frame(rule = "cei", learn = 1:6, group = "TR2", N = 200, phase = "tune", off = 0),
  data.frame(rule = "cei", learn = c(2, 4), group = "C0_2d", N = 200, phase = "tune", off = 0),
  data.frame(rule = "cei", learn = c(2, 4), group = "TR2", N = 100, phase = "tune", off = 0),
  data.frame(rule = "factorial", learn = 1, group = "TR2", N = 200, phase = "tune_r1", off = 21e6),
  data.frame(rule = "factorial5", learn = 1, group = "TR2", N = 200, phase = "tune_r2", off = 22e6),
  data.frame(rule = "factorial5", learn = 1, group = "RC2", N = 100, phase = "rep", off = 0),
  data.frame(rule = "stagewise4", learn = c(7, 8), group = "RC2", N = 100, phase = "rep", off = 0),
  data.frame(rule = "stagewise6", learn = c(7, 8), group = "RC2", N = 200, phase = "rep", off = 0))
one <- function(i) {
  x <- X[i, ]; out <- file.path(OUT6, "repro", sprintf("%s_L%d_%s_N%d_%s.rds", x$rule, x$learn, x$group, x$N, x$phase))
  if (file.exists(out)) file.remove(out)
  ru <- load_rule2d3(x$rule); src <- x$rule
  if (x$rule == "stagewise6") { src <- "stagewise4"; ru$env$goal_order_v6 <- function(L) order(rowSums(L), abs(L[, 1] - L[, 2]), L[, 1]) }
  r <- run_job2d3(list(phase = "repro", rule = x$rule, learn = x$learn, group = x$group, chunk = 1, R = n, N = x$N, out = out, off = x$off), ru)
  f0 <- find_files2d(x$phase, x$N, src, x$learn, x$group, if (x$phase == "rep") 10 else 2)[1]; s <- readRDS(f0); k <- seq_len(n)
  a <- s$st[k, , , drop = FALSE]; b <- r$st; el <- s$lev[k, "elig", ] == 1 & s$lev[k, "open", ] == 1
  if (x$rule == "stagewise6") for (q in 1:2) { u <- b[, , q]; u[!el] <- NA; b[, , q] <- u }
  cn <- setdiff(colnames(s$scal), "t_rule"); dif <- cn[!vapply(cn, function(q) identical(r$scal[, q], s$scal[k, q]), TRUE)]
  ## the goal label may move only between pairs of equal total dose, to the one that the rounded order puts first
  L5 <- levels2_grid(5); g1 <- r$scal[, "goal5_i"]; g0 <- s$scal[k, "goal5_i"]; w <- which(!(is.na(g1) & is.na(g0)) & g1 != g0)
  rk <- order(pair_order6(L5)); lab <- length(w) == 0 || all(abs(rowSums(L5)[g1[w]] - rowSums(L5)[g0[w]]) < 1e-9 & rk[g1[w]] < rk[g0[w]])
  stopifnot(identical(is.na(g1), is.na(g0)), lab); dif <- setdiff(dif, "goal_i")
  data.frame(x[, 1:5], goal_labels_moved = length(w), trials = n, st_same = identical(b, a), lev_same = identical(r$lev, s$lev[k, , , drop = FALSE]),
             scal_same = !length(setdiff(dif, "goal5_i")), scal_diff = paste(dif, collapse = " "), errors = length(r$errors),
             s_per_trial = r$ms_per_trial / 1000, s_saved = s$ms_per_trial / 1000, saved = identity(dirname(f0)))
}
R <- parallel::mclapply(rev(seq_len(nrow(X))), one, mc.cores = cores, mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, TRUE); if (any(bad)) { print(R[bad]); stop("repro failed") }
R <- do.call(rbind, rev(R)); write.csv(R, file.path(OUT6, "repro_2d_v6.csv"), row.names = FALSE)
options(width = 220); print(R, row.names = FALSE, digits = 3)
cat(sprintf("REPRO_2D_V6 cases=%d all_same=%s errors=%d\n", nrow(R), all(R$st_same & R$lev_same & R$scal_same), sum(R$errors)))
