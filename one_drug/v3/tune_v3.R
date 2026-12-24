## tune_v3.R -- per-cell tuning from the saved tuning statistics.
## For every cell (limit lim), rule, learning setting and analysis variant: the final cut-off c is the most
## permissive value in the rule's range at which the maximum false selection over the null set {C0, C0n, C0t} is
## <= lim (an exact search over the sorted per-trial thresholds, equivalent to bisection on the step function);
## then the mean correct selection on the 1000 tuning curves (TR) at that c. Winner: highest TR correct selection
## among the settings with mean unsafe share on TR <= 0.20 (ties: lower max false selection, then the earlier
## learning setting / variant). Fallback: if no setting meets the unsafe-share limit, the
## highest TR correct selection among the settings meeting the false-selection limit, flagged "unsafe-share limit
## not met". If no setting reaches the false-selection limit even at the strictest c of the range, the setting
## with the lowest maximum false selection (ties: higher TR correct), flagged "false-selection limit not met".
## Output <out>/tune/tune_table_v3.csv (every setting) and <out>/tune/chosen_v3.csv (one row per cell x rule).
## Usage: Rscript --no-init-file one_drug/v3/tune_v3.R [out=out] [cells=all] [cores=8]
source("one_drug/v3/lib_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
out <- file.path(OD3, arg("out", "out")); cores <- as.integer(arg("cores", "8"))
cells <- cells3(); wc <- arg("cells", "all"); if (wc != "all") cells <- cells[cells$cell_id %in% strsplit(wc, ",")[[1]], ]
LIM_UNSAFE <- 0.20

## most permissive c in [lo, hi] with max false selection <= lim; thr: list over null curves of per-trial thresholds
find_c3 <- function(rn, thr, lim, lo, hi) {
  mf <- function(c) max(vapply(thr, function(t) fsel_at3(rn, t, c), 1))
  if (mf(lo) <= lim + 1e-12) return(list(c = lo, maxF = mf(lo), bound = "range end (loosest)"))
  cand <- sort(unique(c(unlist(thr), hi)))
  cand <- cand[is.finite(cand) & cand > lo & cand <= hi]
  if (rn == "bqd") cand <- sort(unique(c(cand, cand + 1e-9)))     # bqd: selection iff stat > c
  ## monotone: binary search for the first candidate with mf <= lim
  a <- 1L; b <- length(cand)
  if (!length(cand) || mf(cand[b]) > lim + 1e-12) return(list(c = hi, maxF = mf(hi), bound = "range end (strictest), limit not met"))
  while (a < b) { m <- (a + b) %/% 2L; if (mf(cand[m]) <= lim + 1e-12) b <- m else a <- m + 1L }
  list(c = cand[a], maxF = mf(cand[a]), bound = "")
}

one_key <- function(rk) {
  cl <- cells[cells$runkey == rk, ]
  rows <- list()
  for (rn in unique(unlist(strsplit(cl$rules, ";")))) {
    sp <- SPEC3[[rn]]
    for (l in seq_along(sp$learn)) {
      fs <- vapply(TUNE_GROUPS3, function(g) job_out3(out, "tune", rk, rn, l, g), "")
      if (!all(file.exists(fs))) { rows[[length(rows) + 1L]] <- data.frame(runkey = rk, rule = rn, learn = l, missing = TRUE); next }
      rs <- lapply(fs, function(f) mask_closed3(readRDS(f))); names(rs) <- TUNE_GROUPS3
      nerr <- sum(vapply(rs, function(r) length(r$errors), 1L))
      unsafe <- mean(rs$TR$scal[, "share_unsafe"], na.rm = TRUE)
      unsafe_all <- mean(unlist(lapply(rs, function(r) r$scal[, "share_unsafe"])), na.rm = TRUE)
      ms <- sum(vapply(rs, function(r) r$elapsed, 1)) / sum(vapply(rs, function(r) nrow(r$scal), 1)) * 1000
      for (v in seq_along(sp$variants)) {
        rg <- c_range3(rn, v)
        thr <- lapply(rs[SETA3_NULLSET], function(r) thr3(rn, r$st, v))
        for (lim in unique(cl$lim)) {
          fc <- find_c3(rn, thr, lim, rg[1], rg[2])
          sc <- score3(rs$TR, v, fc$c)
          fn <- vapply(SETA3_NULLSET, function(g) fsel_at3(rn, thr[[g]], fc$c), 1)
          rows[[length(rows) + 1L]] <- data.frame(runkey = rk, rule = rn, learn = l, learn_name = names(sp$learn)[l],
            variant = v, variant_name = sp$variants[v], lim = lim, c = fc$c, c_bound = fc$bound, maxF = fc$maxF,
            F_C0 = fn[1], F_C0n = fn[2], F_C0t = fn[3], correct_TR = mean(sc$correct_sel),
            correct_TR_mcse = sd(sc$correct_sel) / sqrt(nrow(sc)), sel_TR = mean(sc$sel), low_TR = mean(sc$low),
            high_TR = mean(sc$high), p3_TR = mean(sc$p3), unsafe_TR = unsafe, unsafe_all = unsafe_all,
            n_errors = nerr, net_TR = sum(sc$net), ms_per_trial = ms, missing = FALSE)
        }
      }
    }
  }
  do.call(rbind, lapply(rows, function(r) { for (k in setdiff(c("learn_name", "variant", "variant_name", "lim", "c",
    "c_bound", "maxF", "F_C0", "F_C0n", "F_C0t", "correct_TR", "correct_TR_mcse", "sel_TR", "low_TR", "high_TR", "p3_TR",
    "unsafe_TR", "unsafe_all", "n_errors", "net_TR", "ms_per_trial"), names(r))) r[[k]] <- NA; r }))
}
keys <- unique(cells$runkey)
tab <- do.call(rbind, parallel::mclapply(keys, one_key, mc.cores = min(cores, length(keys)), mc.preschedule = FALSE))
dir.create(file.path(out, "tune"), showWarnings = FALSE, recursive = TRUE)
write.csv(tab, file.path(out, "tune", "tune_table_v3.csv"), row.names = FALSE)
ch <- list()
for (i in seq_len(nrow(cells))) for (rn in strsplit(cells$rules[i], ";")[[1]]) {
  t <- tab[tab$runkey == cells$runkey[i] & tab$rule == rn & !tab$missing & tab$lim == cells$lim[i], ]
  if (!nrow(t) || any(tab$missing[tab$runkey == cells$runkey[i] & tab$rule == rn])) {
    ch[[length(ch) + 1L]] <- data.frame(cell_id = cells$cell_id[i], runkey = cells$runkey[i], rule = rn, status = "tuning incomplete")
    next }
  okF <- t$c_bound != "range end (strictest), limit not met"
  okU <- t$unsafe_TR <= LIM_UNSAFE + 1e-12
  status <- "limits met"; pool <- t[okF & okU, ]
  if (!nrow(pool)) { pool <- t[okF, ]; status <- sprintf("unsafe-share limit not met (share %.3f)", min(t$unsafe_TR)) }
  if (nrow(pool)) pool <- pool[order(-pool$correct_TR, pool$maxF, pool$learn, pool$variant), ]
  else {
    ## : no setting meets the false-selection limit -> the lowest false selection, flagged
    pool <- t[order(t$maxF, -t$correct_TR, t$learn, t$variant), ]; status <- "false-selection limit not met"
  }
  w <- pool[1, ]
  ch[[length(ch) + 1L]] <- cbind(data.frame(cell_id = cells$cell_id[i], status = status, n_settings = nrow(t),
                                            n_meet = sum(okF & okU)), w)
}
chosen <- do.call(rbind, lapply(ch, function(r) { for (k in setdiff(names(ch[[which.max(vapply(ch, ncol, 1L))]]), names(r))) r[[k]] <- NA; r }))
write.csv(chosen, file.path(out, "tune", "chosen_v3.csv"), row.names = FALSE)
options(width = 220)
print(chosen[, intersect(c("cell_id", "rule", "learn_name", "variant_name", "c", "maxF", "correct_TR", "unsafe_TR", "status"),
                         names(chosen))], row.names = FALSE, digits = 3)
cat(sprintf("tune_v3: %d settings x variants x limits, %d cell x rule rows, %d incomplete, %d trial errors\n", nrow(tab),
            nrow(chosen), sum(chosen$status == "tuning incomplete"), sum(tab$n_errors, na.rm = TRUE)))
