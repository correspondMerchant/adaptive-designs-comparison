## summarize_2d_v6.R -- V6: reads the V6 choices (tuning_choice_2d_v6.rds: V6 tuning of every design in the corrected order, and the V2.3
## constants), scores in the corrected order, writes *_2d_v6<tag>.csv. better_than_fixed is still the paired 95% interval;
## the V6 results are in d2_2d_v6.csv and rec_2d_v6.csv.
## Header of the file it was copied from:
## summarize_2d_v3.R -- step 7 (also used by the smoke test): per cell and design, the reporting measures at the
## chosen (learning setting, variant, c) and for the V2.3 constants (mis-planned column), from the saved reporting
## runs; paired differences against the fixed design and against the cell's best; the recommendation inputs.
## Inputs: out/tuning_choice_2d_v3.csv, out/rep/N<N>/<rule>_L<l>_<group>_cNN.rds. phase=smoke reads out/smoke/.
## Outputs (out/ or out/smoke/): summary_2d_v3.csv (one row per cell x design x kind x group, V2.3 column names where
## they exist + cell_id, N, ratio, policy, lim, tox_ratio, n_levels, centers, icc, stages), cell_2d_v3.csv (one row per
## cell x design x kind: primary score, scenario mean, held-out max false, unsafe, meetings, duration, P(phase III),
## strata, eligible), paired_2d_v3.csv (vs fixed and vs best, primary score and per scenario).
## Fixed design of the two-drug set: the 3 x 3 factorial (the comparator a team would run); the 5 x 5 factorial is
## also reported. Eligibility (section 4): held-out max false over S6_2d, T10 <= lim + 0.03 and unsafe share <= 0.20.
## Usage: Rscript --no-init-file two_drugs/v3/summarize_2d_v3.R [phase=rep]
## V4: copy of two_drugs/v3/summarize_2d_v3.R. The V3 choice is read and, for each design named in replace=
## (e.g. replace=stagewise:stagewise4,ewoc2:ewoc2v4), the V3 rows of the old design are replaced by the tuned rows of
## the new key from the V4 choice files choice=out/a.csv,out/b.csv (V2.3 rows of the old design are kept). The new key
## is reported under the old design's name, so the recommendation rule (rec_rows_2d_v4.R) sees five designs. Trials:
## V4 files (out/rep) first, else V3 files. Outputs out/summary_2d_v4<tag>.csv, cell_2d_v4<tag>.csv, paired_2d_v4<tag>.csv.
## Usage: Rscript --no-init-file two_drugs/v4/summarize_2d_v4.R choice=... replace=... tag=_x [Ns=100,200]
## V5: copy of two_drugs/v4/summarize_2d_v4.R using lib_2d_v5.R; outputs out/summary_2d_v5<tag>.csv,
## cell_2d_v5<tag>.csv, paired_2d_v5<tag>.csv under two_drugs/v5. Changes: choice files may be absolute paths
## (else relative to two_drugs/v5); trials are read from the V5 files first, then V4, then V3; cells=a,b keeps
## only these cells; pool=elig adds, in the held-out scenarios S6_2d and T10, the V5 eligibility trials
## (out/elig/N<N>/<key>_L<l>_<g>_cNN.rds, new seeds) of a design key and learning setting to its 2000 reporting
## trials (8000 in all), where those files exist; paired differences in a scenario use the seeds both designs share;
## the cell rows also give the MCSE and the number of trials of the false selection in S6_2d and T10.
## Usage: Rscript --no-init-file two_drugs/v5/summarize_2d_v5.R choice=... replace=... tag=_x [Ns=200]
##        [cells=T200_005,T200_010] [pool=elig]
source("two_drugs/v6/lib_2d_v6.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- "rep"; tag <- arg("tag", "")
OUTP <- OUT6
pool <- arg("pool", ""); keep_cells <- setdiff(strsplit(arg("cells", ""), ",")[[1]], "")
FIXED <- "factorial"
HELD <- c("S6_2d", "T10")                      #  (two drugs)
GOALSC <- c(paste0("S", 1:5, "_2d"), "T7", "T8", "T9")
choice <- readRDS(file.path(OUT6, "tuning_choice_2d_v6.rds"))
Ns <- as.integer(strsplit(arg("Ns", "100,200"), ",")[[1]])
rep_map <- setdiff(strsplit(arg("replace", ""), ",")[[1]], "")
newc <- do.call(rbind, lapply(setdiff(strsplit(arg("choice", ""), ",")[[1]], ""), function(f) {
  e <- read.csv(if ((grepl("^/", f) || file.exists(f))) f else file.path(TD5, f), stringsAsFactors = FALSE); e[, intersect(names(choice), names(e))] }))
for (m in rep_map) {
  ab <- strsplit(m, ":")[[1]]; old <- ab[1]; new <- ab[2]
  nr <- newc[newc$rule == new & newc$kind == "tuned", ]
  if (!nrow(nr)) stop("no tuned rows of ", new)
  nr$key <- new; nr$rule <- old
  choice <- rbind(choice[!(choice$rule == old & choice$kind == "tuned" & choice$cell_id %in% nr$cell_id), names(nr)], nr)
}
choice <- choice[choice$N %in% Ns, ]
if (length(keep_cells)) choice <- choice[choice$kind != "tuned" | choice$cell_id %in% keep_cells, ]
groups_R <- function(g) rep_R2d3(g)
files_of <- function(N, rn, l, g) {
  R <- groups_R(g); nch <- (R + CHUNK2D3 - 1L) %/% CHUNK2D3
  find_files2d(phase, N, rn, l, g, nch) %||% "none"
}
## with pool=elig: the eligibility trials of the held-out scenarios are added to the reporting trials (only in the
## cells of pool_cells=, default T200_010)
pool_cells <- strsplit(arg("pool_cells", "T200_010"), ",")[[1]]
files_pool <- function(N, rn, l, g, f, cid) {
  if (!nzchar(pool) || !(g %in% HELD) || !(cid %in% pool_cells)) return(f)
  fe <- sort(Sys.glob(file.path(OUT5, pool, sprintf("N%d", as.integer(N)), sprintf("%s_L%d_%s_c*.rds", rn, as.integer(l), g))))
  unique(c(f, fe))
}
cache <- new.env()
get_run <- function(N, rn, l, g, cid = "") {
  pk <- nzchar(pool) && g %in% HELD && cid %in% pool_cells
  key <- sprintf("%d_%s_%d_%s_%s", N, rn, l, g, if (pk) "pool" else "")
  if (!is.null(cache[[key]])) return(cache[[key]])
  f <- files_of(N, rn, l, g); if (!all(file.exists(f))) return(NULL)
  f <- files_pool(N, rn, l, g, f, cid)
  r <- combine2d3(f); cache[[key]] <- r; r
}
mm <- function(v) c(mean(v), sd(v) / sqrt(length(v)))
cells <- cells2d3()
srows <- list(); crows <- list(); per_trial <- list(); miss <- character(0)
groups <- c("RC2", SETA3_REPORT_2D)
for (i in seq_len(nrow(choice))) {
  x <- choice[i, ]; N <- as.integer(x$N); rn <- x$rule; rk <- x$key; l <- as.integer(x$learn); v <- as.integer(x$variant); c0 <- as.numeric(x$c)
  cids <- if (x$kind == "tuned") x$cell_id else intersect(cells$cell_id[cells$N == N], choice$cell_id[choice$kind == "tuned"])
  for (cid in cids) {
    cl <- cells[cells$cell_id == cid, ]
    ms <- list()
    for (g in groups) {
      r <- get_run(N, rk, l, g, cid)
      if (is.null(r)) { miss <- c(miss, sprintf("%s %s L%d %s", cid, rk, l, g)); next }
      s <- score2d3(r, v, c0); s <- s[s$ok, ]
      if (g == "RC2") s$goal_used <- s$goal5 else s$goal_used <- s$goal
      key <- paste(cid, rn, x$kind, g, sep = "|"); per_trial[[key]] <- s
      sg <- if (g == "RC2") s[s$goal5, ] else s
      row <- data.frame(cell_id = cid, N = N, ratio = 0.25, policy = "continue", lim = cl$lim, tox_ratio = 1, n_levels = 25,
        centers = NA, icc = NA, stages = NA, rule = rn, kind = x$kind, learn = l, setting = x$setting, variant = x$variant_name,
        c = c0, scenario = g, R = nrow(s), n_goal = sum(sg$goal_used | g != "RC2"),
        sel = mean(sg$sel), sel_correct = mean(sg$correct_sel), sel_correct_mcse = sd(sg$correct_sel) / sqrt(nrow(sg)),
        sel_low = mean(sg$low), sel_high = mean(sg$high), sel_unsafe = mean(sg$sel_unsafe), sel_none = mean(!sg$sel),
        false_sel = mean(s$false_sel), false_sel_mcse = sd(s$false_sel) / sqrt(nrow(s)), p3 = mean(sg$p3), cgo = mean(sg$cgo),
        share_unsafe = mean(s$share_unsafe), n_meetings = mean(s$n_meetings), duration = mean(s$duration),
        mean_resp = mean(s$mean_resp), net_fired = sum(s$net) + sum(s$net_engine, na.rm = TRUE), errors = length(r$errors),
        stringsAsFactors = FALSE)
      srows[[length(srows) + 1]] <- row; ms[[g]] <- row
    }
    if (length(ms) < length(groups)) next
    rc <- per_trial[[paste(cid, rn, x$kind, "RC2", sep = "|")]]; rcg <- rc[rc$goal5, ]
    tot <- rowSums(levels2_grid(5))[rcg$goal5_i]
    strat <- function(k) { w <- switch(k, below = tot < 1.2 - 1e-9, at = abs(tot - 1.2) < 1e-9, above = tot > 1.2 + 1e-9); mean(rcg$correct_sel[w]) }
    crows[[length(crows) + 1]] <- data.frame(cell_id = cid, N = N, lim = cl$lim, rule = rn, kind = x$kind, learn = l,
      setting = x$setting, variant = x$variant_name, c = c0, tuning_status = x$status,
      primary = mean(rcg$correct_sel), primary_mcse = sd(rcg$correct_sel) / sqrt(nrow(rcg)), n_primary = nrow(rcg),
      low_goal = mean(rcg$low), high_goal = mean(rcg$high), none_goal = mean(!rcg$sel), p3_goal = mean(rcg$p3),
      false_curves_nogoal = mean(rc$sel[!rc$goal5]),
      scen_mean = mean(vapply(GOALSC, function(g) ms[[g]]$sel_correct, 1)),
      scen_mean_S = mean(vapply(paste0("S", 1:5, "_2d"), function(g) ms[[g]]$sel_correct, 1)),
      scen_mean_T = mean(vapply(c("T7", "T8", "T9"), function(g) ms[[g]]$sel_correct, 1)),
      max_false_held = max(vapply(HELD, function(g) ms[[g]]$false_sel, 1)), false_S0 = ms$S0_2d$false_sel,
      false_S6 = ms$S6_2d$false_sel, false_T10 = ms$T10$false_sel,
      false_S6_mcse = ms$S6_2d$false_sel_mcse, false_T10_mcse = ms$T10$false_sel_mcse, n_S6 = ms$S6_2d$R, n_T10 = ms$T10$R,
      unsafe_curves = ms$RC2$share_unsafe, unsafe_scen = mean(vapply(SETA3_REPORT_2D, function(g) ms[[g]]$share_unsafe, 1)),
      meetings = ms$RC2$n_meetings, duration = ms$RC2$duration,
      strat_below = strat("below"), strat_at = strat("at"), strat_above = strat("above"),
      T7 = ms$T7$sel_correct, T8 = ms$T8$sel_correct, T9 = ms$T9$sel_correct,
      errors = sum(vapply(ms, `[[`, 1, "errors")), net_fired = sum(vapply(ms, `[[`, 1, "net_fired")), stringsAsFactors = FALSE)
  }
}
summ <- do.call(rbind, srows); cw <- do.call(rbind, crows)
cw$elig_false <- cw$max_false_held <= cw$lim + 0.03 + 1e-12
cw$elig_unsafe <- cw$unsafe_curves <= LIM_UNSAFE3 + 1e-12
cw$eligible <- cw$elig_false & cw$elig_unsafe
## paired differences (same seeds): primary score (surfaces with a goal) and each goal scenario
pd <- list()
pair_d <- function(a, b) { d <- a - b; c(mean(d), sd(d) / sqrt(length(d))) }
for (cid in unique(cw$cell_id)) {
  tc <- cw[cw$cell_id == cid & cw$kind == "tuned", ]
  el <- tc[tc$eligible, ]
  best <- if (nrow(el)) el$rule[which.max(el$primary)] else NA
  cw$best[cw$cell_id == cid] <- best
  for (k in c("tuned", "v23")) for (rn in unique(cw$rule[cw$cell_id == cid & cw$kind == k])) for (ref in c("fixed", "fixed5", "best")) {
    rr <- switch(ref, fixed = FIXED, fixed5 = "factorial5", best = best)
    if (is.na(rr)) next
    a <- per_trial[[paste(cid, rn, k, "RC2", sep = "|")]]; b <- per_trial[[paste(cid, rr, "tuned", "RC2", sep = "|")]]
    if (is.null(a) || is.null(b)) next
    stopifnot(identical(a$seed, b$seed))
    w <- a$goal5
    dd <- pair_d(a$correct_sel[w], b$correct_sel[w])
    row <- data.frame(cell_id = cid, rule = rn, kind = k, vs = ref, ref_rule = rr, measure = "primary", d = dd[1], mcse = dd[2],
                      lo95 = dd[1] - 1.96 * dd[2], hi95 = dd[1] + 1.96 * dd[2], n = sum(w))
    for (g in c(GOALSC, SETA3_HELDOUT_NULL_2D)) {
      a2 <- per_trial[[paste(cid, rn, k, g, sep = "|")]]; b2 <- per_trial[[paste(cid, rr, "tuned", g, sep = "|")]]
      if (is.null(a2) || is.null(b2)) next
      if (!identical(a2$seed, b2$seed)) {          # pooled trials: pair on the seeds both designs have
        sh <- intersect(a2$seed, b2$seed); a2 <- a2[match(sh, a2$seed), ]; b2 <- b2[match(sh, b2$seed), ] }
      stopifnot(identical(a2$seed, b2$seed))
      m <- if (g %in% SETA3_HELDOUT_NULL_2D) "false_sel" else "correct_sel"
      dd2 <- pair_d(as.numeric(a2[[m]]), as.numeric(b2[[m]]))
      row <- rbind(row, data.frame(cell_id = cid, rule = rn, kind = k, vs = ref, ref_rule = rr, measure = paste(m, g),
                                   d = dd2[1], mcse = dd2[2], lo95 = dd2[1] - 1.96 * dd2[2], hi95 = dd2[1] + 1.96 * dd2[2], n = nrow(a2)))
    }
    pd[[length(pd) + 1]] <- row
  }
}
paired <- do.call(rbind, pd)
## recommended (section 4): best + eligible designs whose paired 95% interval vs the best lies above -0.03
cw$recommended <- FALSE; cw$better_than_fixed <- NA
for (i in seq_len(nrow(cw))) if (cw$kind[i] == "tuned") {
  pb <- paired[paired$cell_id == cw$cell_id[i] & paired$rule == cw$rule[i] & paired$kind == "tuned" & paired$vs == "best" & paired$measure == "primary", ]
  pf <- paired[paired$cell_id == cw$cell_id[i] & paired$rule == cw$rule[i] & paired$kind == "tuned" & paired$vs == "fixed" & paired$measure == "primary", ]
  cw$recommended[i] <- isTRUE(cw$eligible[i]) && nrow(pb) == 1 && (cw$rule[i] == cw$best[i] || pb$lo95 > -0.03)
  if (nrow(pf) == 1 && cw$rule[i] != FIXED) cw$better_than_fixed[i] <- pf$lo95 > 0
}
cw$key <- choice$key[match(paste(cw$rule, cw$kind, cw$N, cw$learn, cw$c), paste(choice$rule, choice$kind, choice$N, choice$learn, choice$c))]
write.csv(summ, file.path(OUTP, paste0("summary_2d_v6", tag, ".csv")), row.names = FALSE)
write.csv(cw, file.path(OUTP, paste0("cell_2d_v6", tag, ".csv")), row.names = FALSE)
write.csv(paired, file.path(OUTP, paste0("paired_2d_v6", tag, ".csv")), row.names = FALSE)
op <- options(width = 220)
print(cw[cw$kind == "tuned", c("cell_id", "rule", "key", "setting", "variant", "c", "primary", "primary_mcse", "scen_mean", "max_false_held",
             "unsafe_curves", "eligible", "recommended", "better_than_fixed")], row.names = FALSE, digits = 3)
if (length(miss)) cat("missing:", length(miss), "group runs, e.g.", head(miss, 3), "\n")
cat(sprintf("SUMMARY_2D_V6%s cells=%d rows=%d errors=%d net_fired=%d missing=%d\n", tag, length(unique(cw$cell_id)),
            nrow(cw), sum(cw$errors), sum(cw$net_fired), length(miss)))
