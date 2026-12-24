## tune_2d_v3.R -- step 5 analysis: for each cell (N x limit), design, learning setting
## and analysis variant, the final cut-off c is found by bisection on the saved statistics so that the maximum false
## selection over the tuning null set {C0_2d, C0s_2d} (1000 trials each) equals the limit (+-0.005) or is as close
## below as the cut-off allows; then the (setting, variant) with the highest mean correct selection on the 1000 tuning
## surfaces wins, among those with mean unsafe share <= 0.20 on the tuning surfaces (fallback as:
## settings meeting the false-selection limit, highest correct selection, flagged; else the lowest false selection).
## Ties: higher correct, then lower max false, then the earlier setting / variant.
## Output: out/tuning_all_2d_v3.csv (every setting x variant x cell), out/tuning_choice_2d_v3.csv (chosen per cell and
## design, plus the V2.3 setting rescored at its own c for the mis-planned column).
## Usage: Rscript --no-init-file two_drugs/v3/tune_2d_v3.R
source("two_drugs/v3/lib_2d_v3.R")
cells <- cells2d3()
files_of <- function(phase, N, rn, l, g, R) {
  nch <- (R + CHUNK2D3 - 1L) %/% CHUNK2D3
  vapply(seq_len(nch), function(ch) job_file2d3(phase, N, rn, l, g, ch), "")
}
load_group <- function(phase, N, rn, l, g, R) {
  f <- files_of(phase, N, rn, l, g, R)
  if (!all(file.exists(f))) return(NULL)
  combine2d3(f)
}
## thresholds of a job (per trial) for variant v
thr_job <- function(res, v) {
  cn <- dimnames(res$st)[[3]]; n <- dim(res$st)[1]
  vapply(seq_len(n), function(i) {
    if (is.na(res$scal[i, "seed"])) return(NA_real_)
    st <- matrix(res$st[i, , ], ncol = length(cn), dimnames = list(NULL, cn))
    lv <- matrix(res$lev[i, , ], nrow = length(LEVROWS2D3), dimnames = list(LEVROWS2D3, NULL))
    thr2d3(res$job$rule, st, lv, v) }, 1)
}
rows <- list(); miss <- character(0)
for (N in c(100L, 200L)) for (rn in RULES2D3) {
  sp <- SPEC2D[[rn]]
  for (l in seq_along(sp$learn)) {
    nulls <- lapply(SETA3_NULLSET_2D, function(g) load_group("tune", N, rn, l, g, 1000L))
    tr <- load_group("tune", N, rn, l, "TR2", 1000L)
    if (any(vapply(nulls, is.null, TRUE)) || is.null(tr)) { miss <- c(miss, sprintf("N%d %s L%d", N, rn, l)); next }
    errs <- sum(vapply(c(nulls, list(tr)), function(x) length(x$errors), 1L))
    nfire <- sum(vapply(c(nulls, list(tr)), function(x) sum(x$scal[, "net_fired"], na.rm = TRUE), 1))
    for (v in seq_along(sp$variants)) {
      thr <- lapply(nulls, thr_job, v = v)
      for (lim in c(0.10, 0.05, 0.20)) {
        b <- bisect_c2d3(lapply(thr, function(t) t[!is.na(t)]), lim, c_range2d(rn, v))
        s <- score2d3(tr, v, b$c)
        fs <- vapply(seq_along(nulls), function(k) { q <- score2d3(nulls[[k]], v, b$c); mean(q$false_sel[q$ok]) }, 1)
        rows[[length(rows) + 1]] <- data.frame(N = N, lim = lim, rule = rn, learn = l, setting = names(sp$learn)[l], variant = v,
          variant_name = sp$variants[v], c = b$c, c_at = b$at, maxF = max(fs), F_C0 = fs[1], F_C0s = fs[2],
          correct_TR = mean(s$correct_sel[s$ok]), correct_TR_mcse = sd(s$correct_sel[s$ok]) / sqrt(sum(s$ok)),
          sel_TR = mean(s$sel[s$ok]), low_TR = mean(s$low[s$ok]), high_TR = mean(s$high[s$ok]),
          unsafe_TR = mean(s$share_unsafe[s$ok]), unsafe_null = mean(c(nulls[[1]]$scal[, "share_unsafe"], nulls[[2]]$scal[, "share_unsafe"]), na.rm = TRUE),
          net_rescored = sum(s$net), net_engine = nfire, errors = errs, n_TR = sum(s$ok), stringsAsFactors = FALSE)
      }
    }
  }
}
if (length(miss)) cat("missing tuning files for:", paste(miss, collapse = "; "), "\n")
tab <- do.call(rbind, rows)
tab$meets_F <- tab$maxF <= tab$lim + 0.005 + 1e-12
tab$meets_U <- tab$unsafe_TR <= LIM_UNSAFE3 + 1e-12
write.csv(tab, file.path(OUT3, "tuning_all_2d_v3.csv"), row.names = FALSE)
ch <- list()
for (N in c(100L, 200L)) for (lim in c(0.10, 0.05, 0.20)) for (rn in RULES2D3) {
  x <- tab[tab$N == N & tab$lim == lim & tab$rule == rn, ]
  if (!nrow(x)) next
  o <- function(d) d[order(-d$correct_TR, d$maxF, d$learn, d$variant), ][1, ]
  if (any(x$meets_F & x$meets_U)) { p <- o(x[x$meets_F & x$meets_U, ]); st <- "limits met" }
  else if (any(x$meets_F)) { p <- o(x[x$meets_F, ]); st <- "unsafe-share limit not met" }
  else { p <- x[order(x$maxF, -x$correct_TR, x$learn, x$variant), ][1, ]; st <- "false-selection limit not met" }
  p$status <- st; p$n_settings <- nrow(x); p$n_meet <- sum(x$meets_F & x$meets_U); p$kind <- "tuned"
  p$cell_id <- cells$cell_id[cells$N == N & abs(cells$lim - lim) < 1e-9]
  ch[[length(ch) + 1]] <- p
}
choice <- do.call(rbind, ch)
## the V2.3 setting, variant and cut-off (mis-planned column; one row per N, reported at every limit of that N)
mp <- list()
for (N in c(100L, 200L)) for (rn in RULES2D3) {
  sp <- SPEC2D[[rn]]; x <- tab[tab$N == N & tab$rule == rn & tab$learn == sp$v23$learn & tab$variant == sp$v23$variant & tab$lim == 0.10, ]
  if (!nrow(x)) next
  nulls <- lapply(SETA3_NULLSET_2D, function(g) load_group("tune", N, rn, sp$v23$learn, g, 1000L))
  tr <- load_group("tune", N, rn, sp$v23$learn, "TR2", 1000L)
  s <- score2d3(tr, sp$v23$variant, sp$v23$c)
  fs <- vapply(nulls, function(r) { q <- score2d3(r, sp$v23$variant, sp$v23$c); mean(q$false_sel[q$ok]) }, 1)
  y <- x[1, ]; y$c <- sp$v23$c; y$c_at <- "V2.3 value"; y$maxF <- max(fs); y$F_C0 <- fs[1]; y$F_C0s <- fs[2]
  y$correct_TR <- mean(s$correct_sel[s$ok]); y$sel_TR <- mean(s$sel[s$ok]); y$low_TR <- mean(s$low[s$ok]); y$high_TR <- mean(s$high[s$ok])
  y$status <- "V2.3 constants (mis-planned column)"; y$kind <- "v23"; y$lim <- NA; y$cell_id <- sprintf("T%d", N)
  y$n_settings <- NA; y$n_meet <- NA; y$meets_F <- NA; y$meets_U <- NA
  mp[[length(mp) + 1]] <- y
}
choice <- rbind(choice, do.call(rbind, mp))
write.csv(choice, file.path(OUT3, "tuning_choice_2d_v3.csv"), row.names = FALSE)
op <- options(width = 200)
print(choice[, c("cell_id", "rule", "kind", "setting", "variant_name", "c", "maxF", "correct_TR", "unsafe_TR", "status")],
      row.names = FALSE, digits = 3)
cat(sprintf("TUNE_2D_V3 rows=%d choices=%d errors=%d net_engine=%d net_rescored=%d missing=%d\n", nrow(tab), nrow(choice),
            sum(tab$errors[!duplicated(paste(tab$N, tab$rule, tab$learn))]),
            sum(tab$net_engine[!duplicated(paste(tab$N, tab$rule, tab$learn))]), sum(tab$net_rescored), length(miss)))
