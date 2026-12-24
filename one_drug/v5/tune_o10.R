## tune_o10.R -- tuning of item O10: copy of tune_v5.R (mode v5: same search for c, same winner and fallback rules,
## V3 null set C0, C0n, C0t) on the cells of out/cells_o10.csv. Writes out/tune/tune_table_o10.csv, chosen_o10.csv.
## Usage: Rscript --no-init-file one_drug/v5/tune_o10.R [cores=5]
source("one_drug/v5/lib_o10.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "5"))
LIM_UNSAFE <- 0.20
NULLS <- SETA3_NULLSET; tdir <- file.path(OD5, "out"); cells <- cells_o10()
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
write.csv(tab, file.path(od, "tune_table_o10.csv"), row.names = FALSE)
write.csv(chosen, file.path(od, "chosen_o10.csv"), row.names = FALSE)
options(width = 200)
print(chosen[, intersect(c("cell_id", "rule", "learn_name", "variant_name", "c", "maxF", "correct_TR", "status"), names(chosen))],
      row.names = FALSE, digits = 3)
cat(sprintf("tune_o10: %d table rows, %d chosen rows, %d incomplete, trial errors %d\n", nrow(tab), nrow(chosen),
            sum(chosen$status == "tuning incomplete"), sum(tab$n_errors, na.rm = TRUE)))
