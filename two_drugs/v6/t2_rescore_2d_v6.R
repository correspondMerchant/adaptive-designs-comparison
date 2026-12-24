## t2_rescore_2d_v6.R -- V6: reads the V6 choices, corrected order, writes t2_*_2d_v6<tag>.csv (rule label stagewise4 = key stagewise6).
## Header of the file it was copied from:
## t2_rescore_2d_v4.R -- V4 item T2 (rescoring only).
## From the saved reporting trials (V3: two_drugs/v3/out/rep, read only; V4 designs: two_drugs/v4/out/rep),
## per cell x design x kind (tuned = the cell's tuned choice; v23 = the V2.3 constants):
##   out/t2_categories_2d_v4.csv  selection categories on the reporting surfaces with a 5 x 5 goal (RC2) and per
##       numbered scenario: none / below (safe, true response < 0.50) / correct / above (safe, > 0.60) / unsafe (true
##       toxicity > 0.30); they add to 1. Also per group: correct selection with MCSE, false selection with MCSE,
##       share of patients on unsafe pairs, proportion of trials selecting an unsafe pair, confirmed selection
##       (selection and the one-sided final test z > qnorm(0.975)).
##   out/t2_design_2d_v4.csv      one row per cell x design x kind: primary, unsafe exposure (surfaces; mean and largest
##       over the numbered scenarios S0_2d-S6_2d, T7-T10), correct per goal scenario with MCSE, false selection in
##       S0_2d, S6_2d, T10, final test (rejection rate in S0_2d; confirmed selection and confirmed correct selection on
##       the surfaces with a goal), number of learning settings and analysis variants tuned.
##   out/t2_paired_2d_v4.csv      paired differences of the primary score from BOTH fixed factorials (3 x 3 and 5 x 5):
##       mean of the per-surface differences (4 decimals), paired 95%, Bonferroni (over the non-fixed tuned designs of
##       the cell) and max-t simultaneous 95% intervals (20,000 N(0, R) draws, seed 1). The family is the tuned designs
##       of the cell other than the comparator; v23 rows get the paired 95% interval only.
## Usage: Rscript --no-init-file two_drugs/v4/t2_rescore_2d_v4.R [choice=extra_choice.csv...] [tag=]
## V5: copy of two_drugs/v4/t2_rescore_2d_v4.R using lib_2d_v5.R; outputs out/t2_*_2d_v5<tag>.csv under
## two_drugs/v5. Changes: trials from the V5 files first, then V4, then V3; Ns= keeps only these N;
## replace=stagewise:stagewise4,ewoc2:ewoc2v4 drops the V3 tuned rows of the old design in the cells where the extra
## choice files have tuned rows of the new key (so each cell's family is the five designs of the recommendation rule:
## the two factorials, the corrected stagewise, one ewoc2 version and cei); without replace= as V4. nlearn=ewoc2v4:2
## sets the number of learning settings tuned shown for a key (default: all settings of the key).
## Usage: Rscript --no-init-file two_drugs/v5/t2_rescore_2d_v5.R choice=a.csv,b.csv [replace=...] [Ns=200] [tag=]
source("two_drugs/v6/lib_2d_v6.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
tag <- arg("tag", ""); extra <- arg("choice", "")
choice <- readRDS(file.path(OUT6, "tuning_choice_2d_v6.rds")); choice$rule <- choice$key; choice$src <- "V6"
for (f in setdiff(strsplit(extra, ",")[[1]], "")) {
  e <- read.csv(f, stringsAsFactors = FALSE); e$src <- basename(f)
  choice <- rbind(choice[, intersect(names(choice), names(e))], e[, intersect(names(choice), names(e))])
}
for (m in setdiff(strsplit(arg("replace", ""), ",")[[1]], "")) {
  ab <- strsplit(m, ":")[[1]]
  cn <- choice$cell_id[choice$rule == ab[2] & choice$kind == "tuned"]
  if (!length(cn)) stop("no tuned rows of ", ab[2])
  choice <- choice[!(choice$rule == ab[1] & choice$kind == "tuned" & choice$cell_id %in% cn), ]
}
Ns <- as.integer(strsplit(arg("Ns", "100,200"), ",")[[1]]); choice <- choice[choice$N %in% Ns, ]
for (rn in unique(grep("^ewoc2f[0-9]+$", choice$rule, value = TRUE))) add_ewoc2_f4(as.numeric(sub("ewoc2f", "", rn)))
GOALSC <- c(paste0("S", 1:5, "_2d"), "T7", "T8", "T9")
NULLSC <- c("S0_2d", "S6_2d", "T10")
NUMSC <- SETA3_REPORT_2D
groups <- c("RC2", NUMSC)
cache <- new.env()
get_run <- function(N, rn, l, g) {
  key <- sprintf("%d_%s_%d_%s", N, rn, l, g)
  if (!is.null(cache[[key]])) return(cache[[key]])
  nch <- (rep_R2d3(g) + CHUNK2D3 - 1L) %/% CHUNK2D3
  f <- find_files2d("rep", N, rn, l, g, nch); if (is.null(f)) return(NULL)
  r <- combine2d3(f); cache[[key]] <- r; r
}
## score with the five categories (lev rows cls 0/1/2 and unsafe)
score4 <- function(r, v, c) {
  s <- score2d3(r, v, c)
  j <- s$sel_level
  un <- vapply(seq_along(j), function(i) if (is.na(j[i])) NA_real_ else r$lev[i, "unsafe", j[i]], 1)
  cl <- vapply(seq_along(j), function(i) if (is.na(j[i])) NA_real_ else r$lev[i, "cls", j[i]], 1)
  s$cat_unsafe <- s$sel & !is.na(un) & un == 1
  s$cat_below <- s$sel & !s$cat_unsafe & !is.na(cl) & cl == 0
  s$cat_correct <- s$sel & !is.na(cl) & cl == 1
  s$cat_above <- s$sel & !s$cat_unsafe & !is.na(cl) & cl == 2
  s$cat_none <- !s$sel
  s
}
cells <- cells2d3()
crow <- list(); drow <- list(); per <- list(); miss <- character(0)
nl0 <- list(); for (s in setdiff(strsplit(arg("nlearn", ""), ",")[[1]], "")) { ab <- strsplit(s, ":")[[1]]; nl0[[ab[1]]] <- as.integer(ab[2]) }
nl <- function(rn) nl0[[rn]] %||% length(SPEC2D[[rn]]$learn); nv <- function(rn) length(SPEC2D[[rn]]$variants)
se <- function(x) sd(x) / sqrt(length(x))
for (i in seq_len(nrow(choice))) {
  x <- choice[i, ]; N <- as.integer(x$N); rn <- x$rule; l <- as.integer(x$learn); v <- as.integer(x$variant); c0 <- as.numeric(x$c)
  if (is.null(SPEC2D[[rn]])) { miss <- c(miss, paste("no spec", rn)); next }
  cids <- if (x$kind == "tuned") x$cell_id else cells$cell_id[cells$N == N]
  ms <- list()
  for (g in groups) {
    r <- get_run(N, rn, l, g)
    if (is.null(r)) { miss <- c(miss, sprintf("N%d %s L%d %s", N, rn, l, g)); next }
    s <- score4(r, v, c0); s <- s[s$ok, ]
    s$err <- length(r$errors)
    ms[[g]] <- s
  }
  if (length(ms) < length(groups)) next
  for (cid in cids) {
    cl <- cells[cells$cell_id == cid, ]
    for (g in groups) {
      s <- ms[[g]]; sg <- if (g == "RC2") s[s$goal5, ] else s
      per[[paste(cid, rn, x$kind, g, sep = "|")]] <- s
      crow[[length(crow) + 1]] <- data.frame(cell_id = cid, N = N, lim = cl$lim, rule = rn, kind = x$kind, setting = x$setting,
        variant = x$variant_name, c = c0, group = g, R = nrow(s), n_scored = nrow(sg),
        none = mean(sg$cat_none), below = mean(sg$cat_below), correct = mean(sg$cat_correct), above = mean(sg$cat_above),
        unsafe = mean(sg$cat_unsafe), correct_mcse = se(sg$cat_correct), sel_unsafe_pair = mean(sg$cat_unsafe),
        false_sel = mean(s$false_sel), false_sel_mcse = se(s$false_sel), share_unsafe = mean(s$share_unsafe),
        confirmed_sel = mean(sg$cgo), confirmed_correct = mean(sg$cgo & sg$cat_correct),
        net_fired = sum(s$net) + sum(s$net_engine, na.rm = TRUE), errors = s$err[1], stringsAsFactors = FALSE)
    }
    rc <- ms$RC2; rcg <- rc[rc$goal5, ]
    su <- vapply(NUMSC, function(g) mean(ms[[g]]$share_unsafe), 1)
    row <- data.frame(cell_id = cid, N = N, lim = cl$lim, rule = rn, kind = x$kind, setting = x$setting,
      variant = x$variant_name, c = c0, primary = mean(rcg$cat_correct), primary_mcse = se(rcg$cat_correct),
      cat_none = mean(rcg$cat_none), cat_below = mean(rcg$cat_below), cat_correct = mean(rcg$cat_correct),
      cat_above = mean(rcg$cat_above), cat_unsafe = mean(rcg$cat_unsafe),
      unsafe_exposure_surfaces = mean(rc$share_unsafe), unsafe_exposure_scen_mean = mean(su),
      unsafe_exposure_scen_max = max(su), unsafe_exposure_scen_argmax = NUMSC[which.max(su)],
      false_S0 = mean(ms$S0_2d$false_sel), false_S6 = mean(ms$S6_2d$false_sel), false_T10 = mean(ms$T10$false_sel),
      final_test_reject_S0 = mean(ms$S0_2d$cgo), confirmed_sel_goal = mean(rcg$cgo),
      confirmed_correct_goal = mean(rcg$cgo & rcg$cat_correct),
      n_learning_settings = if (x$kind == "tuned") nl(rn) else 1L, n_variants = if (x$kind == "tuned") nv(rn) else 1L,
      errors = sum(vapply(ms, function(s) s$err[1], 1)), net_fired = sum(vapply(ms, function(s) sum(s$net) + sum(s$net_engine, na.rm = TRUE), 1)),
      src = x$src, stringsAsFactors = FALSE)
    for (g in GOALSC) { row[[paste0("correct_", g)]] <- mean(ms[[g]]$cat_correct); row[[paste0("mcse_", g)]] <- se(ms[[g]]$cat_correct) }
    for (g in NUMSC) row[[paste0("unsafe_pair_", g)]] <- mean(ms[[g]]$cat_unsafe)
    drow[[length(drow) + 1]] <- row
  }
}
cat_tab <- do.call(rbind, crow); des <- do.call(rbind, drow)
## paired differences from both factorials
maxt_crit <- function(D) {
  if (ncol(D) == 1) return(qnorm(0.975))
  Rm <- suppressWarnings(cor(D)); Rm[!is.finite(Rm)] <- 0; diag(Rm) <- 1
  ev <- eigen(Rm, symmetric = TRUE); A <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), ncol(D))
  set.seed(1); Z <- matrix(rnorm(20000 * ncol(D)), 20000) %*% t(A)
  unname(quantile(apply(abs(Z), 1, max), 0.95))
}
prow <- list()
for (cid in unique(des$cell_id)) for (ref in c("factorial", "factorial5")) {
  b <- per[[paste(cid, ref, "tuned", "RC2", sep = "|")]]
  if (is.null(b)) next
  w <- b$goal5
  fam <- des$rule[des$cell_id == cid & des$kind == "tuned" & des$rule != ref]
  D <- sapply(fam, function(rn) { a <- per[[paste(cid, rn, "tuned", "RC2", sep = "|")]]; stopifnot(identical(a$seed, b$seed))
    as.numeric(a$cat_correct[w]) - as.numeric(b$cat_correct[w]) })
  D <- matrix(D, ncol = length(fam), dimnames = list(NULL, fam))
  m <- colMeans(D); s <- apply(D, 2, sd) / sqrt(nrow(D))
  kb <- qnorm(1 - 0.025 / length(fam)); km <- maxt_crit(D)
  for (j in seq_along(fam)) prow[[length(prow) + 1]] <- data.frame(cell_id = cid, rule = fam[j], kind = "tuned", vs = ref,
    d = round(m[j], 4), mcse = round(s[j], 4), lo95 = round(m[j] - 1.96 * s[j], 4), hi95 = round(m[j] + 1.96 * s[j], 4),
    k_family = length(fam), bonf_crit = round(kb, 4), lo_bonf = round(m[j] - kb * s[j], 4), hi_bonf = round(m[j] + kb * s[j], 4),
    maxt_crit = round(km, 4), lo_maxt = round(m[j] - km * s[j], 4), hi_maxt = round(m[j] + km * s[j], 4), n = nrow(D))
  for (rn in des$rule[des$cell_id == cid & des$kind == "v23"]) {
    a <- per[[paste(cid, rn, "v23", "RC2", sep = "|")]]; stopifnot(identical(a$seed, b$seed))
    d <- as.numeric(a$cat_correct[w]) - as.numeric(b$cat_correct[w]); mm <- mean(d); ss <- sd(d) / sqrt(length(d))
    prow[[length(prow) + 1]] <- data.frame(cell_id = cid, rule = rn, kind = "v23", vs = ref, d = round(mm, 4), mcse = round(ss, 4),
      lo95 = round(mm - 1.96 * ss, 4), hi95 = round(mm + 1.96 * ss, 4), k_family = NA, bonf_crit = NA, lo_bonf = NA, hi_bonf = NA,
      maxt_crit = NA, lo_maxt = NA, hi_maxt = NA, n = length(d))
  }
}
paired <- do.call(rbind, prow)
num <- vapply(cat_tab, is.numeric, TRUE); cat_tab[num] <- lapply(cat_tab[num], round, 4)
num <- vapply(des, is.numeric, TRUE); des[num] <- lapply(des[num], round, 4)
## the rule column keeps the label stagewise4 of the V4 and V5 files, so that the table builders can read it
lab6 <- function(d) { d$key <- d$rule; d$rule[d$rule == "stagewise6"] <- "stagewise4"; d }
cat_tab <- lab6(cat_tab); des <- lab6(des); paired <- lab6(paired)
write.csv(cat_tab, file.path(OUT6, paste0("t2_categories_2d_v6", tag, ".csv")), row.names = FALSE)
write.csv(des, file.path(OUT6, paste0("t2_design_2d_v6", tag, ".csv")), row.names = FALSE)
write.csv(paired, file.path(OUT6, paste0("t2_paired_2d_v6", tag, ".csv")), row.names = FALSE)
## check: the five categories add to 1
chk <- max(abs(cat_tab$none + cat_tab$below + cat_tab$correct + cat_tab$above + cat_tab$unsafe - 1))
op <- options(width = 200)
print(des[des$kind == "tuned", c("cell_id", "rule", "primary", "cat_none", "cat_below", "cat_above", "cat_unsafe",
  "unsafe_exposure_scen_max", "false_S0", "false_S6", "false_T10", "final_test_reject_S0", "confirmed_correct_goal")], row.names = FALSE)
if (length(miss)) cat("missing:", length(miss), head(miss, 5), "\n")
cat(sprintf("T2 rows=%d categories_sum_maxdev=%.2g errors=%d net_fired=%d missing=%d\n", nrow(des), chk, sum(des$errors),
            sum(des$net_fired), length(miss)))
