## summarize_mis3.R -- one drug, "planned in the main setting" column.
## Column "mis3": each design's chosen V3 constants of the planning cell A05 (learning setting, variant, c), applied
## in A01-A12 (continue, limit 0.10, 5 levels), A21, A22 (toxicity sooner) and A13 (pause, delay 0.25). Trials come
## from out/rep (existing reporting rds of that learning setting) or out/rep_mis3 (new runs, same seeds); every trial
## is scored at A05's (variant, c) from the saved statistics (score3 of lib_v3.R).
## Outputs:
##   one_drug/v3/out/summary_mis3_v3.csv   one row per cell x design: the columns of the tuned rows of summary_v3.csv
##                                     (primary, MCSE, held-out max false selection, unsafe share, meetings,
##                                     duration...) plus the recommendation flags of
##                                     applied to this column (eligible, best, recommended, better_than_fixed), and
##                                     tuned_primary (the design tuned in that cell) with the paired loss.
##   one_drug/v3/out/paired_mis3_v3.csv    paired differences on the reporting curves with a goal (and the scenario
##                                     mean): mis3 design vs mis3 fixed design F1 (versus "fixed"), vs the best
##                                     eligible mis3 design (versus "best"), and mis3 vs the same design tuned in the
##                                     cell (versus "tuned_self").
## Usage: Rscript --no-init-file misplanned/summarize_mis3.R [cores=8]
source("one_drug/v3/lib_v3.R")
MIS3 <- file.path(ROOT3, "misplanned")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "8"))
out <- file.path(OD3, "out")
plan <- read.csv(file.path(MIS3, "plan_mis3_one_drug.csv"), stringsAsFactors = FALSE)
chosen <- read.csv(file.path(out, "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
cells <- cells3()
TOL_TRANSFER <- 0.03; LIM_UNSAFE <- 0.20; DELTA <- 0.03
GOALS <- c("S1", "S2", "S3", "S4", "S5", "S8")
mcse <- function(x) if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_
load_scored <- function(phase, rk, rn, l, g, v, c) {
  f <- job_out3(out, phase, rk, rn, l, g)
  if (!file.exists(f)) return(NULL)
  r <- readRDS(f); s <- score3(r, v, c)
  s$seed <- r$scal[, "seed"]; s$share_unsafe <- r$scal[, "share_unsafe"]; s$duration <- r$scal[, "duration"]
  s$n_meetings <- r$scal[, "n_meetings"]; s$mean_resp <- r$scal[, "mean_resp"]
  s$goal_i <- r$scal[, "goal_i"]; s$n_err <- length(r$errors)
  attr(s, "levels") <- r$levels; attr(s, "elapsed") <- r$elapsed
  s
}
measures <- function(s) {
  s <- s[s$ok, , drop = FALSE]
  data.frame(n = nrow(s), sel_correct = mean(s$correct_sel), sel_correct_mcse = mcse(as.numeric(s$correct_sel)),
             sel_low = mean(s$low), sel_high = mean(s$high), sel_none = mean(!s$sel), false_sel = mean(s$false_sel),
             p3 = mean(s$p3), share_unsafe = mean(s$share_unsafe), duration = mean(s$duration),
             n_meetings = mean(s$n_meetings), net_fired = sum(s$net))
}
one_col <- function(cl, rn, phase, k) {
  sc <- lapply(setNames(REP_GROUPS3, REP_GROUPS3), function(g) load_scored(phase, cl$runkey, rn, k$learn, g, k$v, k$c))
  if (any(vapply(sc, is.null, TRUE))) return(NULL)
  lev <- attr(sc$RC, "levels"); st_i <- which.min(abs(lev - 0.6)); rc <- sc$RC
  sub <- list(RC_all = rc, RC_goal = rc[rc$goal, ], RC_null = rc[!rc$goal, ],
              RC_goal_below = rc[rc$goal & rc$goal_i < st_i, ], RC_goal_at = rc[rc$goal & rc$goal_i == st_i, ],
              RC_goal_above = rc[rc$goal & rc$goal_i > st_i, ])
  sub <- c(sub, sc[SETA2_SCENARIOS])
  m <- do.call(rbind, lapply(names(sub), function(g) cbind(data.frame(truth = g), measures(sub[[g]]))))
  g <- function(t, col) m[[col]][m$truth == t]
  fs <- c(S0 = g("S0", "false_sel"), S6 = g("S6", "false_sel"), S7 = g("S7", "false_sel"))
  row <- data.frame(primary = g("RC_goal", "sel_correct"), primary_mcse = g("RC_goal", "sel_correct_mcse"),
    low_goal = g("RC_goal", "sel_low"), high_goal = g("RC_goal", "sel_high"), none_goal = g("RC_goal", "sel_none"),
    p3_goal = g("RC_goal", "p3"), p3_all = g("RC_all", "p3"), n_goal_curves = g("RC_goal", "n"),
    primary_below = g("RC_goal_below", "sel_correct"), primary_at = g("RC_goal_at", "sel_correct"),
    primary_above = g("RC_goal_above", "sel_correct"),
    scen_mean = mean(vapply(GOALS, function(t) g(t, "sel_correct"), 1)),
    max_false_held = max(fs), false_S0 = fs[["S0"]], false_S6 = fs[["S6"]], false_S7 = fs[["S7"]],
    false_null_curves = g("RC_null", "false_sel"), unsafe_curves = g("RC_all", "share_unsafe"),
    unsafe_scen = mean(vapply(SETA2_SCENARIOS, function(t) g(t, "share_unsafe"), 1)),
    meetings = g("RC_all", "n_meetings"), duration = g("RC_all", "duration"),
    duration_scen = mean(vapply(SETA2_SCENARIOS, function(t) g(t, "duration"), 1)),
    errors = sum(vapply(sc, function(s) s$n_err[1], 1)),
    net_fired = sum(m$net_fired[m$truth %in% c("RC_all", SETA2_SCENARIOS)]),
    trials = sum(vapply(sc, nrow, 1L)))
  list(row = row, rc = rc[, c("seed", "ok", "goal", "correct_sel")],
       scen = lapply(sc[GOALS], function(s) s[, c("seed", "ok", "correct_sel")]))
}
pair <- function(A, B) {
  mm <- merge(A$rc, B$rc, by = "seed", suffixes = c(".a", ".b")); mm <- mm[mm$ok.a & mm$ok.b & mm$goal.a, ]
  d <- as.numeric(mm$correct_sel.a) - as.numeric(mm$correct_sel.b)
  ds <- rowMeans(sapply(GOALS, function(t) {
    x <- merge(A$scen[[t]], B$scen[[t]], by = "seed", suffixes = c(".a", ".b"))
    as.numeric(x$correct_sel.a) - as.numeric(x$correct_sel.b) }))
  data.frame(n_pairs = length(d), d_primary = mean(d), d_primary_mcse = mcse(d), lo95 = mean(d) - 1.96 * mcse(d),
             hi95 = mean(d) + 1.96 * mcse(d), d_scen = mean(ds), d_scen_mcse = mcse(ds))
}
one_cell <- function(cid) {
  cl <- cells[cells$cell_id == cid, ]; p <- plan[plan$cell_id == cid, ]
  rows <- list(); tr <- list(); tself <- list()
  for (i in seq_len(nrow(p))) {
    rn <- p$rule[i]
    k <- list(learn = p$learn[i], v = p$variant[i], c = p$c[i])
    x <- one_col(cl, rn, p$source[i], k)
    if (is.null(x)) { rows[[length(rows) + 1L]] <- data.frame(cell_id = cid, rule = rn, complete = FALSE); next }
    ## the same design tuned in this cell (its own chosen constants; trials in out/rep)
    ch <- chosen[chosen$cell_id == cid & chosen$rule == rn, ]
    tu <- if (nrow(ch)) one_col(cl, rn, "rep", list(learn = ch$learn[1], v = ch$variant[1], c = ch$c[1])) else NULL
    tr[[rn]] <- x; tself[[rn]] <- tu
    rows[[length(rows) + 1L]] <- cbind(data.frame(cell_id = cid, N = cl$N, ratio = cl$ratio, policy = cl$policy,
      lim = cl$lim, tox_ratio = cl$tox_ratio, n_levels = cl$nlev, centers = NA, icc = NA, stages = NA, what = cl$what,
      rule = rn, column = "mis3", complete = TRUE, status = "A05 V3 constants", learn = k$learn,
      learn_name = p$learn_name[i], variant = p$variant_name[i], c = k$c, trial_source = p$source[i]), x$row,
      data.frame(tuned_learn_name = if (nrow(ch)) ch$learn_name[1] else NA, tuned_variant = if (nrow(ch)) ch$variant_name[1] else NA,
                 tuned_c = if (nrow(ch)) ch$c[1] else NA, tuned_primary = if (!is.null(tu)) tu$row$primary else NA,
                 tuned_max_false_held = if (!is.null(tu)) tu$row$max_false_held else NA))
  }
  w <- do.call(rbind, lapply(rows, function(r) { for (k in setdiff(names(rows[[which.max(vapply(rows, ncol, 1L))]]), names(r))) r[[k]] <- NA; r }))
  w$elig_false <- w$max_false_held <= w$lim + TOL_TRANSFER + 1e-12
  w$elig_unsafe <- w$unsafe_curves <= LIM_UNSAFE + 1e-12
  fxd <- w$duration[w$rule == "F1"]
  w$elig_duration <- if (cl$policy == "pause" && length(fxd)) w$duration <= 1.5 * fxd + 1e-9 else TRUE
  w$eligible <- w$complete & w$elig_false & w$elig_unsafe & w$elig_duration
  best <- if (any(w$eligible)) w$rule[w$eligible][which.max(w$primary[w$eligible])] else NA
  w$best <- best
  pd <- list()
  for (rn in names(tr)) {
    if (rn != "F1") pd[[length(pd) + 1L]] <- cbind(data.frame(cell_id = cid, rule = rn, column = "mis3", versus = "fixed", versus_rule = "F1"), pair(tr[[rn]], tr$F1))
    if (!is.na(best) && rn != best) pd[[length(pd) + 1L]] <- cbind(data.frame(cell_id = cid, rule = rn, column = "mis3", versus = "best", versus_rule = best), pair(tr[[rn]], tr[[best]]))
    if (!is.null(tself[[rn]])) pd[[length(pd) + 1L]] <- cbind(data.frame(cell_id = cid, rule = rn, column = "mis3", versus = "tuned_self", versus_rule = rn), pair(tr[[rn]], tself[[rn]]))
  }
  pd <- do.call(rbind, pd)
  gp <- function(rn, vs, col) { x <- pd[pd$rule == rn & pd$versus == vs, col]; if (length(x)) x[1] else NA_real_ }
  w$d_vs_fixed <- vapply(w$rule, gp, 1, vs = "fixed", col = "d_primary"); w$d_vs_fixed_lo95 <- vapply(w$rule, gp, 1, vs = "fixed", col = "lo95")
  w$d_vs_best <- vapply(w$rule, gp, 1, vs = "best", col = "d_primary"); w$d_vs_best_lo95 <- vapply(w$rule, gp, 1, vs = "best", col = "lo95")
  w$d_vs_tuned <- vapply(w$rule, gp, 1, vs = "tuned_self", col = "d_primary"); w$d_vs_tuned_mcse <- vapply(w$rule, gp, 1, vs = "tuned_self", col = "d_primary_mcse")
  w$recommended <- w$eligible & !is.na(best) & (w$rule == best | (!is.na(w$d_vs_best_lo95) & w$d_vs_best_lo95 > -DELTA))
  w$better_than_fixed <- ifelse(w$rule == "F1", NA, !is.na(w$d_vs_fixed_lo95) & w$d_vs_fixed_lo95 > 0)
  rec <- w[w$recommended, ]; rec <- rec[order(rec$meetings, -rec$primary), ]
  w$rec_list <- paste(rec$rule, collapse = ";")
  w$no_design_note <- if (!any(w$eligible)) sprintf("no design keeps false selection near the limit at this size (smallest held-out false selection %.3f, %s)",
                                                    min(w$max_false_held, na.rm = TRUE), w$rule[which.min(w$max_false_held)]) else ""
  list(wide = w, paired = pd)
}
cids <- unique(plan$cell_id)
t0 <- proc.time()[["elapsed"]]
res <- parallel::mclapply(cids, function(cid) tryCatch(one_cell(cid), error = function(e) { message("cell ", cid, ": ", conditionMessage(e)); NULL }),
                          mc.cores = min(cores, length(cids)), mc.preschedule = FALSE)
bad <- cids[vapply(res, is.null, TRUE)]
res <- res[!vapply(res, is.null, TRUE)]
bind <- function(k) { x <- lapply(res, `[[`, k); nm <- Reduce(union, lapply(x, names))
  do.call(rbind, lapply(x, function(d) { for (cc in setdiff(nm, names(d))) d[[cc]] <- NA; d[nm] })) }
wide <- bind("wide"); paired <- bind("paired")
wide <- wide[order(match(wide$cell_id, cids), match(wide$rule, RULES3_ALL)), ]
write.csv(wide, file.path(out, "summary_mis3_v3.csv"), row.names = FALSE)
write.csv(paired, file.path(out, "paired_mis3_v3.csv"), row.names = FALSE)
options(width = 230)
print(wide[, c("cell_id", "rule", "trial_source", "primary", "primary_mcse", "tuned_primary", "d_vs_tuned", "max_false_held",
               "unsafe_curves", "meetings", "eligible", "recommended", "better_than_fixed")], row.names = FALSE, digits = 3)
cat(sprintf("SUMMARIZE_MIS3 cells=%d rows=%d incomplete=%d failed_cells=%s trials=%d errors=%d net_fired=%d %.1f min\n",
            length(res), nrow(wide), sum(!wide$complete), paste(bad, collapse = ",") , sum(wide$trials, na.rm = TRUE),
            sum(wide$errors, na.rm = TRUE), sum(wide$net_fired, na.rm = TRUE), (proc.time()[["elapsed"]] - t0) / 60))
