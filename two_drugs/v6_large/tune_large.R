## tune_2d_v6.R -- V6: files of V6, V5, V4 or V3 (find_files2d), corrected order of pairs in the score, min3=no drops the minimum of three
## observed patients, choices also saved as rds.
## Header of the file it was copied from:
## tune_2d_v4.R -- tuning analysis of V4 runs (copy of two_drugs/v3/tune_2d_v3.R, edited): for each N x limit,
## design (rules=) and learning setting found in out/<phase>/, c by bisection on the saved statistics (null set C0_2d,
## C0s_2d), winner = highest mean correct selection on the tuning surfaces among settings meeting both limits (same
## fallback and ties as V3). Writes out/tuning_all_<name>.csv and out/tuning_choice_<name>.csv (cell_id as V3).
## Usage: Rscript --no-init-file two_drugs/v4/tune_2d_v4.R rules=stagewise4 name=t1 [phase=tune] [Ns=100,200]
##        [learns=1-2-3] (only these learning settings)
## V5: copy of two_drugs/v4/tune_2d_v4.R using lib_2d_v5.R: tuning files from two_drugs/v5/out/<phase>
## first, else two_drugs/v4/out/<phase>; writes two_drugs/v5/out/tuning_{all,choice}_<name>.csv.
source("two_drugs/v6_large/lib_large.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
rules <- strsplit(arg("rules", ""), ",")[[1]]; name <- arg("name", "x"); phase <- arg("phase", "tune")
Ns <- as.integer(strsplit(arg("Ns", "100,200"), ",")[[1]]); lsel <- arg("learns", "")
for (rn in grep("^ewoc2f[0-9]+$", rules, value = TRUE)) add_ewoc2_f4(as.numeric(sub("ewoc2f", "", rn)))
cells <- cells2d3(); MIN3 <- !identical(arg("min3", "yes"), "no")
load_group <- function(N, rn, l, g) {
  f <- find_files2d(phase, N, rn, l, g, 2)
  if (is.null(f)) return(NULL)
  combine2d3(f)
}
thr_job <- function(res, v) {
  cn <- dimnames(res$st)[[3]]; n <- dim(res$st)[1]
  vapply(seq_len(n), function(i) {
    if (is.na(res$scal[i, "seed"])) return(NA_real_)
    st <- matrix(res$st[i, , ], ncol = length(cn), dimnames = list(NULL, cn))
    lv <- matrix(res$lev[i, , ], nrow = length(LEVROWS2D3), dimnames = list(LEVROWS2D3, NULL))
    thr2d3(res$job$rule, st, lv, v) }, 1)
}
rows <- list(); miss <- character(0)
for (N in Ns) for (rn in rules) {
  sp <- SPEC2D[[rn]]
  ls <- if (nzchar(lsel)) as.integer(strsplit(lsel, "-")[[1]]) else if (rn == "ewoc2v4") 1:2 else seq_along(sp$learn)   # the two settings of V3 to V5
  for (l in ls) {
    nulls <- lapply(SETA3_NULLSET_2D, function(g) load_group(N, rn, l, g))
    tr <- load_group(N, rn, l, "TR2")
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
write.csv(tab, file.path(OUT6, sprintf("tuning_all_%s.csv", name)), row.names = FALSE)
ch <- list()
for (N in Ns) for (lim in c(0.10, 0.05, 0.20)) for (rn in rules) {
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
write.csv(choice, file.path(OUT6, sprintf("tuning_choice_%s.csv", name)), row.names = FALSE)
saveRDS(choice, file.path(OUT6, sprintf("tuning_choice_%s.rds", name)))   # cutoffs at full precision
op <- options(width = 200)
print(choice[, c("cell_id", "rule", "setting", "variant_name", "c", "c_at", "maxF", "correct_TR", "unsafe_TR", "status")],
      row.names = FALSE, digits = 3)
cat(sprintf("TUNE_2D_V6 %s rows=%d choices=%d errors=%d net_engine=%d net_rescored=%d missing=%d\n", name, nrow(tab), nrow(choice),
            sum(tab$errors[!duplicated(paste(tab$N, tab$rule, tab$learn))]),
            sum(tab$net_engine[!duplicated(paste(tab$N, tab$rule, tab$learn))]), sum(tab$net_rescored), length(miss)))
