## tune_v4.R -- tuning from saved tuning statistics, as one_drug/v3/tune_v3.R (same search for c, same winner
## and fallback rules), for two uses:
##   mode=o3  item O3: the saved V3 tuning trials of every V3 cell, null set {C0, C0n} only (the toxic null C0t left
##            out). Output out/o3/tune_table_o3.csv and out/o3/chosen_o3.csv (the winner over all learning settings and
##            variants under this tuning) and out/o3/v3setting_o3.csv (c for the V3 chosen learning setting and
##            variant under this tuning, which is what item O3 re-scores).
##   mode=v4  the V4 tuning trials (items O4, O5, O7, O8; cells of out/cells_v4.csv), null set {C0, C0n, C0t} as V3.
##            Output out/tune/tune_table_v4.csv and out/tune/chosen_v4.csv (one row per V4 cell x rule).
## Usage: Rscript --no-init-file one_drug/v4/tune_v4.R mode=o3|v4 [cores=3]
## tune_v5.R -- copy of tune_v4.R; V5 change: mode v5 (default) tunes the V5 tuning trials (cells of
##   one_drug/v5/out/cells_v5.csv) with the V3 null set and writes out/tune/tune_table_v5.csv, chosen_v5.csv.
## Usage: Rscript --no-init-file one_drug/v5/tune_v5.R [mode=v5] [cores=3]
source("one_drug/v5/lib_v5.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
mode <- arg("mode", "v5"); cores <- as.integer(arg("cores", "3"))
LIM_UNSAFE <- 0.20
if (mode != "v5") stop("tune_v5.R: only mode=v5 (the V4 modes are in one_drug/v4/tune_v4.R)")
NULLS <- SETA3_NULLSET; tdir <- file.path(OD5, "out"); cells <- cells5()
od <- file.path(OD5, "out", "tune")
GROUPS <- c(NULLS, "TR")
## copy of find_c3 (tune_v3.R): most permissive c in [lo, hi] with max false selection over the nulls <= lim
find_c3 <- function(rn, thr, lim, lo, hi) {
  mf <- function(c) max(vapply(thr, function(t) fsel_at3(rn, t, c), 1))
  if (mf(lo) <= lim + 1e-12) return(list(c = lo, maxF = mf(lo), bound = "range end (loosest)"))
  cand <- sort(unique(c(unlist(thr), hi)))
  cand <- cand[is.finite(cand) & cand > lo & cand <= hi]
  if (rn == "bqd") cand <- sort(unique(c(cand, cand + 1e-9)))
  a <- 1L; b <- length(cand)
  if (!length(cand) || mf(cand[b]) > lim + 1e-12) return(list(c = hi, maxF = mf(hi), bound = "range end (strictest), limit not met"))
  while (a < b) { m <- (a + b) %/% 2L; if (mf(cand[m]) <= lim + 1e-12) b <- m else a <- m + 1L }
  list(c = cand[a], maxF = mf(cand[a]), bound = "")
}
## rows of the tuning table for one run key and the rules / limits of its cells
one_key <- function(rk) {
  cl <- cells[cells$runkey == rk, ]; rows <- list()
  for (rn in unique(unlist(strsplit(cl$rules, ";")))) {
    sp <- SPEC3[[rn]]
    for (l in seq_along(sp$learn)) {
      fs <- vapply(GROUPS, function(g) job_out3(tdir, "tune", rk, rn, l, g), "")
      if (!all(file.exists(fs))) { rows[[length(rows) + 1L]] <- data.frame(runkey = rk, rule = rn, learn = l, missing = TRUE); next }
      rs <- lapply(fs, function(f) mask_closed3(readRDS(f))); names(rs) <- GROUPS
      nerr <- sum(vapply(rs, function(r) length(r$errors), 1L))
      unsafe <- mean(rs$TR$scal[, "share_unsafe"], na.rm = TRUE)
      el <- sum(vapply(rs, function(r) r$elapsed, 1))
      for (v in seq_along(sp$variants)) {
        rg <- c_range3(rn, v)
        thr <- lapply(rs[NULLS], function(r) thr3(rn, r$st, v))
        for (lim in unique(cl$lim)) {
          fc <- find_c3(rn, thr, lim, rg[1], rg[2])
          sc <- score3(rs$TR, v, fc$c)
          fn <- vapply(NULLS, function(g) fsel_at3(rn, thr[[g]], fc$c), 1)
          r <- data.frame(runkey = rk, rule = rn, learn = l, learn_name = names(sp$learn)[l], variant = v,
            variant_name = sp$variants[v], lim = lim, c = fc$c, c_bound = fc$bound, maxF = fc$maxF,
            correct_TR = mean(sc$correct_sel), correct_TR_mcse = sd(sc$correct_sel) / sqrt(nrow(sc)), unsafe_TR = unsafe,
            n_errors = nerr, net_TR = sum(sc$net), elapsed = el, missing = FALSE)
          for (g in NULLS) r[[paste0("F_", g)]] <- fn[[g]]
          rows[[length(rows) + 1L]] <- r
        }
      }
    }
  }
  nm <- Reduce(union, lapply(rows, names))
  do.call(rbind, lapply(rows, function(r) { for (k in setdiff(nm, names(r))) r[[k]] <- NA; r[nm] }))
}
keys <- unique(cells$runkey)
tab <- do.call(rbind, parallel::mclapply(keys, one_key, mc.cores = min(cores, length(keys)), mc.preschedule = FALSE))
dir.create(od, showWarnings = FALSE, recursive = TRUE)
## winner per cell x rule (as tune_v3.R)
pick <- function(t) {
  okF <- t$c_bound != "range end (strictest), limit not met"; okU <- t$unsafe_TR <= LIM_UNSAFE + 1e-12
  status <- "limits met"; pool <- t[okF & okU, ]
  if (!nrow(pool)) { pool <- t[okF, ]; status <- sprintf("unsafe-share limit not met (share %.3f)", min(t$unsafe_TR)) }
  if (nrow(pool)) pool <- pool[order(-pool$correct_TR, pool$maxF, pool$learn, pool$variant), ]
  else { pool <- t[order(t$maxF, -t$correct_TR, t$learn, t$variant), ]; status <- "false-selection limit not met" }
  cbind(data.frame(status = status, n_settings = nrow(t), n_meet = sum(okF & okU)), pool[1, ])
}
ch <- list()
for (i in seq_len(nrow(cells))) for (rn in strsplit(cells$rules[i], ";")[[1]]) {
  t <- tab[tab$runkey == cells$runkey[i] & tab$rule == rn & !tab$missing & tab$lim == cells$lim[i], ]
  if (!nrow(t) || any(tab$missing[tab$runkey == cells$runkey[i] & tab$rule == rn])) {
    ch[[length(ch) + 1L]] <- data.frame(cell_id = cells$cell_id[i], item = cells$item[i], runkey = cells$runkey[i], rule = rn,
                                        status = "tuning incomplete"); next }
  ch[[length(ch) + 1L]] <- cbind(data.frame(cell_id = cells$cell_id[i], item = cells$item[i]), pick(t))
}
nm <- Reduce(union, lapply(ch, names))
chosen <- do.call(rbind, lapply(ch, function(r) { for (k in setdiff(nm, names(r))) r[[k]] <- NA; r[nm] }))
if (mode == "o3") {
  write.csv(tab, file.path(od, "tune_table_o3.csv"), row.names = FALSE)
  write.csv(chosen, file.path(od, "chosen_o3.csv"), row.names = FALSE)
  v3 <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
  vs <- do.call(rbind, lapply(seq_len(nrow(v3)), function(i) {
    k <- v3[i, ]; lim <- cells$lim[cells$cell_id == k$cell_id]
    t <- tab[tab$runkey == k$runkey & tab$rule == k$rule & tab$learn == k$learn & tab$variant == k$variant & tab$lim == lim & !tab$missing, ]
    w <- chosen[chosen$cell_id == k$cell_id & chosen$rule == k$rule, ]
    data.frame(cell_id = k$cell_id, runkey = k$runkey, rule = k$rule, learn = k$learn, learn_name = k$learn_name,
               variant = k$variant, variant_name = k$variant_name, lim = lim, c_v3 = k$c, maxF_v3 = k$maxF, c_o3 = t$c,
               maxF_o3 = t$maxF, F_C0 = t$F_C0, F_C0n = t$F_C0n, c_bound_o3 = t$c_bound, correct_TR_v3 = k$correct_TR,
               correct_TR_o3 = t$correct_TR, winner_learn = w$learn, winner_learn_name = w$learn_name,
               winner_variant_name = w$variant_name, winner_c = w$c, winner_correct_TR = w$correct_TR,
               other_setting_wins = w$learn != k$learn | w$variant != k$variant)
  }))
  write.csv(vs, file.path(od, "v3setting_o3.csv"), row.names = FALSE)
  cat(sprintf("tune_v4 o3: %d table rows, %d chosen rows; another setting would win in %d of %d cell x design rows\n",
              nrow(tab), nrow(chosen), sum(vs$other_setting_wins), nrow(vs)))
} else {
  write.csv(tab, file.path(od, "tune_table_v5.csv"), row.names = FALSE)
  write.csv(chosen, file.path(od, "chosen_v5.csv"), row.names = FALSE)
  options(width = 200)
  print(chosen[, intersect(c("cell_id", "rule", "learn_name", "variant_name", "c", "maxF", "correct_TR", "status"), names(chosen))],
        row.names = FALSE, digits = 3)
  cat(sprintf("tune_v5 v5: %d table rows, %d chosen rows, %d incomplete, trial errors %d\n", nrow(tab), nrow(chosen),
              sum(chosen$status == "tuning incomplete"), sum(tab$n_errors, na.rm = TRUE)))
}
