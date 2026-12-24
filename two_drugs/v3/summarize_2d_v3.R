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
source("two_drugs/v3/lib_2d_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
phase <- arg("phase", "rep")
OUTP <- if (phase == "rep") OUT3 else file.path(OUT3, phase)
FIXED <- "factorial"
HELD <- c("S6_2d", "T10")                      #  (two drugs)
GOALSC <- c(paste0("S", 1:5, "_2d"), "T7", "T8", "T9")
choice <- read.csv(file.path(if (phase == "rep") OUT3 else OUTP, "tuning_choice_2d_v3.csv"), stringsAsFactors = FALSE)
groups_R <- function(g) if (phase == "rep") rep_R2d3(g) else as.integer(arg("R", 200))
files_of <- function(N, rn, l, g) {
  R <- groups_R(g); nch <- (R + CHUNK2D3 - 1L) %/% CHUNK2D3
  f <- vapply(seq_len(nch), function(ch) job_file2d3(phase, N, rn, l, g, ch), "")
  f
}
cache <- new.env()
get_run <- function(N, rn, l, g) {
  key <- sprintf("%d_%s_%d_%s", N, rn, l, g)
  if (!is.null(cache[[key]])) return(cache[[key]])
  f <- files_of(N, rn, l, g); if (!all(file.exists(f))) return(NULL)
  r <- combine2d3(f); cache[[key]] <- r; r
}
mm <- function(v) c(mean(v), sd(v) / sqrt(length(v)))
cells <- cells2d3()
srows <- list(); crows <- list(); per_trial <- list(); miss <- character(0)
groups <- c("RC2", SETA3_REPORT_2D)
for (i in seq_len(nrow(choice))) {
  x <- choice[i, ]; N <- as.integer(x$N); rn <- x$rule; l <- as.integer(x$learn); v <- as.integer(x$variant); c0 <- as.numeric(x$c)
  cids <- if (x$kind == "tuned") x$cell_id else intersect(cells$cell_id[cells$N == N], choice$cell_id[choice$kind == "tuned"])
  for (cid in cids) {
    cl <- cells[cells$cell_id == cid, ]
    ms <- list()
    for (g in groups) {
      r <- get_run(N, rn, l, g)
      if (is.null(r)) { miss <- c(miss, sprintf("%s %s L%d %s", cid, rn, l, g)); next }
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
write.csv(summ, file.path(OUTP, "summary_2d_v3.csv"), row.names = FALSE)
write.csv(cw, file.path(OUTP, "cell_2d_v3.csv"), row.names = FALSE)
write.csv(paired, file.path(OUTP, "paired_2d_v3.csv"), row.names = FALSE)
op <- options(width = 220)
print(cw[, c("cell_id", "rule", "kind", "setting", "variant", "c", "primary", "primary_mcse", "scen_mean", "max_false_held",
             "unsafe_curves", "meetings", "p3_goal", "eligible", "recommended")], row.names = FALSE, digits = 3)
if (length(miss)) cat("missing:", length(miss), "group runs, e.g.", head(miss, 3), "\n")
cat(sprintf("SUMMARY_2D_V3 phase=%s cells=%d rows=%d errors=%d net_fired=%d missing=%d\n", phase, length(unique(cw$cell_id)),
            nrow(cw), sum(cw$errors), sum(cw$net_fired), length(miss)))
