## mis3_2d_v6.R -- made by mk_mis3_v6.py. Header of the V3 file:
## mis3_2d.R -- two drugs, "planned in the main setting" column.
## Column "mis3": each design's chosen V3 constants of the planning cell T100_010 (out/tuning_choice_2d_v3.csv:
## learning setting, variant, c) applied at T200_010 (N 200, delay 0.25, continue, limit 0.10); T100_010 itself is
## kept as the reference row (equal to its tuned row). If the N 200 reporting files of that learning setting exist in
## two_drugs/v3/out/rep/N200 (all 12 groups, all chunks), they are re-scored at T100_010's (variant, c); otherwise one job
## per missing chunk is written to two_drugs/v3/out/jobs_mis3.csv (outputs out/rep_mis3/N200) for run_jobs_2d_v3.R.
## mode=plan   writes mis3/plan_mis3_2d.csv and two_drugs/v3/out/jobs_mis3.csv.
## mode=check  re-scoring check: per design, the first 200 reporting surfaces at N 200 rerun with the T100_010
##             learning setting and (where the rule has the constant) its variant and c in the tune; the saved
##             statistics must be identical and the engine's selection must equal the re-scored one.
##             ewoc2's recommend has a fixed cut, so only the statistics are compared for it.
## mode=summary writes two_drugs/v3/out/summary_mis3_2d_v3.csv (columns of cell_2d_v3.csv + flags of
##             section 4 applied to this column) and two_drugs/v3/out/paired_mis3_2d_v3.csv (vs the mis3 3 x 3 factorial
##             "fixed", vs the mis3 5 x 5 "fixed5", vs the best eligible mis3 design "best", vs the same design tuned
##             in the cell "tuned_self"; primary and per scenario).
## Usage: Rscript --no-init-file misplanned/mis3_2d.R mode=plan|check|summary [cores=6]
source("two_drugs/v6/lib_2d_v6.R")
MIS3 <- "misplanned"
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
mode <- "summary"; cores <- as.integer(arg("cores", "6"))
PLAN_CELL <- "T100_010"; TARGETS <- c("T100_010", "T200_010")
FIXED <- "factorial"; HELD <- c("S6_2d", "T10"); GOALSC <- c(paste0("S", 1:5, "_2d"), "T7", "T8", "T9")
NAMES <- c(factorial = "factorial 3x3", factorial5 = "factorial 5x5", stagewise = "stagewise", ewoc2 = "ewoc2", cei = "cei")
choice <- readRDS(file.path(OUT6, "tuning_choice_2d_v6.rds"))
cells <- cells2d3()
pc <- choice[choice$kind == "tuned" & choice$cell_id == PLAN_CELL, ]
groups <- c("RC2", SETA3_REPORT_2D)
files_of <- function(phase, N, rn, l, g) { R <- rep_R2d3(g); nch <- (R + CHUNK2D3 - 1L) %/% CHUNK2D3
  find_files2d(phase, N, rn, l, g, nch) %||% "none" }

if (mode == "plan") {
  plan <- list(); jobs <- list()
  for (cid in TARGETS) { cl <- cells[cells$cell_id == cid, ]
    for (i in seq_len(nrow(pc))) { x <- pc[i, ]
      have <- all(vapply(groups, function(g) all(file.exists(files_of("rep", cl$N, x$rule, x$learn, g))), TRUE))
      src <- if (have) "rep" else "rep_mis3"
      if (!have) for (g in groups) { R <- rep_R2d3(g); f <- files_of("rep_mis3", cl$N, x$rule, x$learn, g)
        for (ch in seq_along(f)) jobs[[length(jobs) + 1L]] <- data.frame(phase = "rep_mis3", rule = x$rule, learn = x$learn,
          group = g, chunk = ch, R = R, R_chunk = min(CHUNK2D3, R - (ch - 1L) * CHUNK2D3), N = cl$N, out = f[ch], est_s = NA) }
      plan[[length(plan) + 1L]] <- data.frame(cell_id = cid, N = cl$N, rule = x$rule, learn = x$learn, setting = x$setting,
        variant = x$variant, variant_name = x$variant_name, c = x$c, source = src, stringsAsFactors = FALSE) } }
  plan <- do.call(rbind, plan); jobs <- if (length(jobs)) do.call(rbind, jobs) else
    data.frame(phase = character(0), rule = character(0), learn = integer(0), group = character(0), chunk = integer(0),
               R = integer(0), R_chunk = integer(0), N = integer(0), out = character(0), est_s = numeric(0))
  write.csv(plan, file.path(MIS3, "plan_mis3_2d.csv"), row.names = FALSE)
  write.csv(jobs, file.path(OUT3, "jobs_mis3.csv"), row.names = FALSE)
  print(plan, row.names = FALSE, digits = 4)
  cat(sprintf("MIS3_2D plan: %d rows, %d re-scored from out/rep, %d jobs written to out/jobs_mis3.csv\n", nrow(plan),
              sum(plan$source == "rep"), nrow(jobs)))
}

if (mode == "check") {
  NCHK <- 200L
  one <- function(i) { x <- pc[i, ]; rn <- x$rule; l <- as.integer(x$learn); v <- as.integer(x$variant); c0 <- as.numeric(x$c)
    stored <- readRDS(files_of("rep", 200L, rn, l, "RC2")[1]); sc <- score2d3(stored, v, c0)[seq_len(NCHK), ]
    exact <- rn != "ewoc2"
    tune <- tune_for2d3(rn, l, if (exact) v else SPEC2D[[rn]]$v23$variant, if (exact) c0 else NULL)
    rule <- rule_for2d3(load_rule2d3(rn), rn, tune); cfg <- cfg2d3(rn, 200L); cfg$tune <- tune
    gr <- group2d3("RC2", seq_len(NCHK)); same <- 0L; mis <- 0L; nsel <- 0L; err <- 0L
    for (k in seq_len(NCHK)) { s <- gr$seeds[k]
      r <- tryCatch(run_trial_v2(rule, gr$truth(s), cfg, s), error = function(e) conditionMessage(e))
      if (is.character(r)) { err <- err + 1L; next }
      a <- attr(r, "v3stat"); old <- matrix(stored$st[k, , ], ncol = dim(stored$st)[3])
      if (isTRUE(all.equal(unname(as.matrix(a)), unname(old), tolerance = 0))) same <- same + 1L
      if (exact) { eng <- if (isTRUE(r$sel == 1) || isTRUE(r$sel)) r$rec_i else NA_integer_; j <- sc$sel_level[k]
        if (!identical(as.integer(j), as.integer(eng))) mis <- mis + 1L; nsel <- nsel + !is.na(eng) } }
    data.frame(rule = rn, setting = x$setting, variant = x$variant_name, c = c0, n = NCHK, stat_identical = same,
               selection_check = exact, n_selected_engine = if (exact) nsel else NA, n_selected_rescored = sum(sc$sel),
               mismatch = if (exact) mis else NA, errors = err) }
  res <- do.call(rbind, parallel::mclapply(seq_len(nrow(pc)), one, mc.cores = cores, mc.preschedule = FALSE))
  write.csv(res, file.path(MIS3, "check_rescore_mis3_2d.csv"), row.names = FALSE)
  print(res, row.names = FALSE, digits = 4)
  cat(sprintf("CHECK_RESCORE_MIS3_2D designs=%d trials=%d stat_not_identical=%d selection_mismatches=%d\n", nrow(res),
              sum(res$n), sum(res$n - res$stat_identical), sum(res$mismatch, na.rm = TRUE)))
}

if (mode == "summary") {
  plan <- do.call(rbind, lapply(TARGETS, function(cid) data.frame(cell_id = cid, pc[, c("rule", "learn", "setting", "variant", "variant_name", "c")], source = "rep")))
  cache <- new.env()
  get_run <- function(phase, N, rn, l, g) { key <- paste(phase, N, rn, l, g)
    if (!is.null(cache[[key]])) return(cache[[key]])
    f <- files_of(phase, N, rn, l, g); if (!all(file.exists(f))) return(NULL)
    r <- combine2d3(f); cache[[key]] <- r; r }
  measures <- function(cid, N, lim, phase, rn, l, v, c0) {
    ms <- list(); pt <- list()
    for (g in groups) { r <- get_run(phase, N, rn, l, g); if (is.null(r)) return(NULL)
      s <- score2d3(r, v, c0); s <- s[s$ok, ]; pt[[g]] <- s
      sg <- if (g == "RC2") s[s$goal5, ] else s
      ms[[g]] <- list(sel_correct = mean(sg$correct_sel), false_sel = mean(s$false_sel), share_unsafe = mean(s$share_unsafe),
                      n_meetings = mean(s$n_meetings), duration = mean(s$duration), errors = length(r$errors),
                      net = sum(s$net) + sum(s$net_engine, na.rm = TRUE), n = nrow(s)) }
    rc <- pt$RC2; rcg <- rc[rc$goal5, ]; tot <- rowSums(levels2_grid(5))[rcg$goal5_i]
    strat <- function(w) mean(rcg$correct_sel[w])
    row <- data.frame(primary = mean(rcg$correct_sel), primary_mcse = sd(rcg$correct_sel) / sqrt(nrow(rcg)), n_primary = nrow(rcg),
      low_goal = mean(rcg$low), high_goal = mean(rcg$high), none_goal = mean(!rcg$sel), p3_goal = mean(rcg$p3),
      false_curves_nogoal = mean(rc$sel[!rc$goal5]),
      scen_mean = mean(vapply(GOALSC, function(g) ms[[g]]$sel_correct, 1)),
      scen_mean_S = mean(vapply(paste0("S", 1:5, "_2d"), function(g) ms[[g]]$sel_correct, 1)),
      scen_mean_T = mean(vapply(c("T7", "T8", "T9"), function(g) ms[[g]]$sel_correct, 1)),
      max_false_held = max(vapply(HELD, function(g) ms[[g]]$false_sel, 1)), false_S0 = ms$S0_2d$false_sel,
      false_S6 = ms$S6_2d$false_sel, false_T10 = ms$T10$false_sel, unsafe_curves = ms$RC2$share_unsafe,
      unsafe_scen = mean(vapply(SETA3_REPORT_2D, function(g) ms[[g]]$share_unsafe, 1)),
      meetings = ms$RC2$n_meetings, duration = ms$RC2$duration,
      strat_below = strat(tot < 1.2 - 1e-9), strat_at = strat(abs(tot - 1.2) < 1e-9), strat_above = strat(tot > 1.2 + 1e-9),
      T7 = ms$T7$sel_correct, T8 = ms$T8$sel_correct, T9 = ms$T9$sel_correct,
      errors = sum(vapply(ms, `[[`, 1, "errors")), net_fired = sum(vapply(ms, `[[`, 1, "net")),
      trials = sum(vapply(ms, `[[`, 1, "n")))
    list(row = row, pt = pt) }
  pair_rows <- function(cid, rn, vs, rr, A, B) {
    w <- A$RC2$goal5; stopifnot(identical(A$RC2$seed, B$RC2$seed))
    d <- as.numeric(A$RC2$correct_sel[w]) - as.numeric(B$RC2$correct_sel[w])
    out <- data.frame(cell_id = cid, rule = rn, kind = "mis3", vs = vs, ref_rule = rr, measure = "primary", d = mean(d),
                      mcse = sd(d) / sqrt(length(d)), n = length(d))
    for (g in c(GOALSC, SETA3_HELDOUT_NULL_2D)) { a <- A[[g]]; b <- B[[g]]; stopifnot(identical(a$seed, b$seed))
      m <- if (g %in% SETA3_HELDOUT_NULL_2D) "false_sel" else "correct_sel"
      dd <- as.numeric(a[[m]]) - as.numeric(b[[m]])
      out <- rbind(out, data.frame(cell_id = cid, rule = rn, kind = "mis3", vs = vs, ref_rule = rr, measure = paste(m, g),
                                   d = mean(dd), mcse = sd(dd) / sqrt(length(dd)), n = length(dd))) }
    out$lo95 <- out$d - 1.96 * out$mcse; out$hi95 <- out$d + 1.96 * out$mcse; out }
  t0 <- proc.time()[["elapsed"]]
  cw <- list(); pd <- list()
  for (cid in TARGETS) { cl <- cells[cells$cell_id == cid, ]; p <- plan[plan$cell_id == cid, ]
    M <- list(); TS <- list(); rows <- list()
    for (i in seq_len(nrow(p))) { x <- p[i, ]
      tc <- choice[choice$kind == "tuned" & choice$cell_id == cid & choice$rule == x$rule, ]
      m <- measures(cid, cl$N, cl$lim, x$source, tc$key, x$learn, x$variant, x$c); stopifnot(!is.null(m))
      tu <- measures(cid, cl$N, cl$lim, "rep", tc$key, tc$learn, tc$variant, tc$c)
      M[[x$rule]] <- m$pt; TS[[x$rule]] <- tu$pt
      rows[[length(rows) + 1L]] <- cbind(data.frame(cell_id = cid, N = cl$N, ratio = cl$ratio, policy = cl$policy, lim = cl$lim,
        tox_ratio = 1, n_levels = 25, centers = NA, icc = NA, stages = NA, rule = x$rule, kind = "mis3", learn = x$learn,
        setting = x$setting, variant = x$variant_name, c = x$c, tuning_status = "T100_010 V6 constants", trial_source = x$source),
        m$row, data.frame(tuned_setting = tc$setting, tuned_variant = tc$variant_name, tuned_c = tc$c,
                          tuned_primary = tu$row$primary, tuned_max_false_held = tu$row$max_false_held)) }
    w <- do.call(rbind, rows)
    w$elig_false <- w$max_false_held <= w$lim + 0.03 + 1e-12; w$elig_unsafe <- w$unsafe_curves <= LIM_UNSAFE3 + 1e-12
    w$eligible <- w$elig_false & w$elig_unsafe
    best <- if (any(w$eligible)) w$rule[w$eligible][which.max(w$primary[w$eligible])] else NA
    w$best <- best
    for (rn in w$rule) {
      pd[[length(pd) + 1L]] <- pair_rows(cid, rn, "fixed", FIXED, M[[rn]], M[[FIXED]])
      pd[[length(pd) + 1L]] <- pair_rows(cid, rn, "fixed5", "factorial5", M[[rn]], M[["factorial5"]])
      if (!is.na(best)) pd[[length(pd) + 1L]] <- pair_rows(cid, rn, "best", best, M[[rn]], M[[best]])
      pd[[length(pd) + 1L]] <- pair_rows(cid, rn, "tuned_self", rn, M[[rn]], TS[[rn]]) }
    cw[[cid]] <- w }
  paired <- do.call(rbind, pd); cw <- do.call(rbind, cw)
  g1 <- function(cid, rn, vs, col) { x <- paired[paired$cell_id == cid & paired$rule == rn & paired$vs == vs & paired$measure == "primary", col]; if (length(x)) x[1] else NA_real_ }
  for (col in c("d", "lo95")) for (vs in c("fixed", "best", "tuned_self"))
    cw[[paste0(if (col == "d") "d_vs_" else "lo95_vs_", vs)]] <- mapply(g1, cw$cell_id, cw$rule, MoreArgs = list(vs = vs, col = col))
  cw$recommended <- cw$eligible & !is.na(cw$best) & (cw$rule == cw$best | (!is.na(cw$lo95_vs_best) & cw$lo95_vs_best > -0.03))
  cw$better_than_fixed <- ifelse(cw$rule == FIXED, NA, cw$lo95_vs_fixed > 0)
  cw$rec_list <- vapply(cw$cell_id, function(cid) { r <- cw[cw$cell_id == cid & cw$recommended, ]
    paste(r$rule[order(r$meetings, -r$primary)], collapse = ";") }, "")
  write.csv(cw, file.path(OUT6, "summary_mis3_2d_v6.csv"), row.names = FALSE)
  write.csv(paired, file.path(OUT6, "paired_mis3_2d_v6.csv"), row.names = FALSE)
  op <- options(width = 220)
  print(cw[, c("cell_id", "rule", "setting", "variant", "c", "primary", "primary_mcse", "tuned_primary", "d_vs_tuned_self",
               "max_false_held", "unsafe_curves", "meetings", "eligible", "recommended", "better_than_fixed")], row.names = FALSE, digits = 3)
  cat(sprintf("SUMMARY_MIS3_2D cells=%d rows=%d trials=%d errors=%d net_fired=%d %.1f min\n", length(unique(cw$cell_id)), nrow(cw),
              sum(cw$trials), sum(cw$errors), sum(cw$net_fired), (proc.time()[["elapsed"]] - t0) / 60))
}
