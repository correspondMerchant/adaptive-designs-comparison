## summarize_v3.R -- reporting summaries of the V3 one-drug cells.
## For every cell x rule, two columns of constants: "tuned" (the cell's own chosen learning setting, variant and c
## from tune/chosen_v3.csv) and, in continue cells, "misplanned" (the V2.3 main-cell learning setting, variant and
## c). The reporting trials of a learning setting are scored at that (variant, c) from the saved statistics.
## Outputs in <out>/:
##   summary_long_v3.csv  cell x rule x column x truth (RC_all, RC_goal, RC_null, RC_goal_below/at/above (goal
##                        level below / at / above the start dose 0.6), S0-S8): n, sel_correct, sel_low, sel_high,
##                        sel_none, false_sel, correct, p3, share_unsafe, duration, n_meetings, mean_resp, net_fired,
##                        errors, with MCSE of the shares.
##   summary_v3.csv       one row per cell x rule x column, the recommendation inputs: primary (mean correct
##                        selection over the reporting curves with a goal) and its MCSE, low/high on those curves,
##                        P(phase III success) over them, scenario mean over S1-S5 and S8, max false selection over
##                        S0/S6/S7 (held-out nulls), false selection on the null curves, unsafe share (curves; and
##                        S0-S8), meetings, duration, stratified primary, constants, eligibility flags.
##   paired_v3.csv        paired differences in correct selection on the curves with a goal (tuned columns):
##                        each rule vs the fixed design F1 and vs the best eligible rule of the cell; mean, MCSE,
##                        95% interval; also for the scenario mean.
## Usage: Rscript --no-init-file one_drug/v3/summarize_v3.R [out=out] [cells=all] [cores=8]
source("one_drug/v3/lib_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
out <- file.path(OD3, arg("out", "out")); cores <- as.integer(arg("cores", "8"))
cells <- cells3(); wc <- arg("cells", "all"); if (wc != "all") cells <- cells[cells$cell_id %in% strsplit(wc, ",")[[1]], ]
chosen <- read.csv(file.path(out, "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
TOL_TRANSFER <- 0.03; LIM_UNSAFE <- 0.20; DELTA <- 0.03

mcse <- function(x) if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_
## per-trial score of one group at (v, c) with the scalar columns
load_scored <- function(rk, rn, l, g, v, c) {
  f <- job_out3(out, "rep", rk, rn, l, g)
  if (!file.exists(f)) return(NULL)
  r <- readRDS(f); s <- score3(r, v, c)
  s$seed <- r$scal[, "seed"]; s$share_unsafe <- r$scal[, "share_unsafe"]; s$duration <- r$scal[, "duration"]
  s$n_meetings <- r$scal[, "n_meetings"]; s$mean_resp <- r$scal[, "mean_resp"]
  s$goal_i <- r$scal[, "goal_i"]; s$n_err <- length(r$errors)
  attr(s, "levels") <- r$levels
  s
}
measures <- function(s) {
  s <- s[s$ok, , drop = FALSE]; n <- nrow(s)
  data.frame(n = n, sel_correct = mean(s$correct_sel), sel_correct_mcse = mcse(as.numeric(s$correct_sel)),
             sel_low = mean(s$low), sel_high = mean(s$high), sel_none = mean(!s$sel), false_sel = mean(s$false_sel),
             false_sel_mcse = mcse(as.numeric(s$false_sel)), correct = mean(s$correct), p3 = mean(s$p3),
             share_unsafe = mean(s$share_unsafe), duration = mean(s$duration), n_meetings = mean(s$n_meetings),
             mean_resp = mean(s$mean_resp), net_fired = sum(s$net))
}

one_cell <- function(i) {
  cl <- cells[i, ]; rk <- cl$runkey; long <- list(); wide <- list(); trials <- list()
  for (rn in strsplit(cl$rules, ";")[[1]]) {
    ch <- chosen[chosen$cell_id == cl$cell_id & chosen$rule == rn, ]
    cols <- list()
    if (nrow(ch) && !is.na(ch$learn[1])) cols$tuned <- list(learn = ch$learn[1], v = ch$variant[1], c = ch$c[1], status = ch$status[1])
    if (isTRUE(cl$misplanned)) { p <- SPEC3[[rn]]$v23; cols$misplanned <- list(learn = p$learn, v = p$variant, c = p$c, status = "V2.3 main-cell constants") }
    for (cn in names(cols)) {
      k <- cols[[cn]]
      sc <- lapply(setNames(REP_GROUPS3, REP_GROUPS3), function(g) load_scored(rk, rn, k$learn, g, k$v, k$c))
      if (any(vapply(sc, is.null, TRUE))) { wide[[length(wide) + 1L]] <- data.frame(cell_id = cl$cell_id, rule = rn, column = cn, complete = FALSE); next }
      lev <- attr(sc$RC, "levels"); st_i <- which.min(abs(lev - 0.6))
      rc <- sc$RC
      sub <- list(RC_all = rc, RC_goal = rc[rc$goal, ], RC_null = rc[!rc$goal, ],
                  RC_goal_below = rc[rc$goal & rc$goal_i < st_i, ], RC_goal_at = rc[rc$goal & rc$goal_i == st_i, ],
                  RC_goal_above = rc[rc$goal & rc$goal_i > st_i, ])
      sub <- c(sub, sc[SETA2_SCENARIOS])
      m <- do.call(rbind, lapply(names(sub), function(g) cbind(data.frame(truth = g), measures(sub[[g]]))))
      nerr <- sum(vapply(sc, function(s) s$n_err[1], 1))
      long[[length(long) + 1L]] <- cbind(data.frame(cell_id = cl$cell_id, rule = rn, column = cn, learn = k$learn,
        learn_name = names(SPEC3[[rn]]$learn)[k$learn], variant = SPEC3[[rn]]$variants[k$v], c = k$c), m)
      g <- function(t, col) m[[col]][m$truth == t]
      fs_held <- c(S0 = g("S0", "false_sel"), S6 = g("S6", "false_sel"), S7 = g("S7", "false_sel"))
      wide[[length(wide) + 1L]] <- data.frame(cell_id = cl$cell_id, N = cl$N, ratio = cl$ratio, policy = cl$policy,
        lim = cl$lim, tox_ratio = cl$tox_ratio, n_levels = cl$nlev, centers = NA, icc = NA, stages = NA, what = cl$what,
        rule = rn, column = cn, complete = TRUE, status = k$status, learn = k$learn,
        learn_name = names(SPEC3[[rn]]$learn)[k$learn], variant = SPEC3[[rn]]$variants[k$v], c = k$c,
        primary = g("RC_goal", "sel_correct"), primary_mcse = g("RC_goal", "sel_correct_mcse"),
        low_goal = g("RC_goal", "sel_low"), high_goal = g("RC_goal", "sel_high"), none_goal = g("RC_goal", "sel_none"),
        p3_goal = g("RC_goal", "p3"), p3_all = g("RC_all", "p3"), n_goal_curves = g("RC_goal", "n"),
        primary_below = g("RC_goal_below", "sel_correct"), primary_at = g("RC_goal_at", "sel_correct"),
        primary_above = g("RC_goal_above", "sel_correct"),
        scen_mean = mean(vapply(c("S1", "S2", "S3", "S4", "S5", "S8"), function(t) g(t, "sel_correct"), 1)),
        max_false_held = max(fs_held), false_S0 = fs_held[["S0"]], false_S6 = fs_held[["S6"]], false_S7 = fs_held[["S7"]],
        false_null_curves = g("RC_null", "false_sel"),
        unsafe_curves = g("RC_all", "share_unsafe"),
        unsafe_scen = mean(vapply(SETA2_SCENARIOS, function(t) g(t, "share_unsafe"), 1)),
        meetings = g("RC_all", "n_meetings"), duration = g("RC_all", "duration"),
        duration_scen = mean(vapply(SETA2_SCENARIOS, function(t) g(t, "duration"), 1)),
        errors = nerr, net_fired = sum(m$net_fired[m$truth %in% c("RC_all", SETA2_SCENARIOS)]))
      trials[[paste(rn, cn)]] <- list(rc = rc[, c("seed", "ok", "goal", "correct_sel")],
        scen = lapply(sc[c("S1", "S2", "S3", "S4", "S5", "S8")], function(s) s[, c("seed", "ok", "correct_sel")]))
    }
  }
  w <- do.call(rbind, lapply(wide, function(r) { for (k in setdiff(names(wide[[which.max(vapply(wide, ncol, 1L))]]), names(r))) r[[k]] <- NA; r }))
  ## eligibility (section 4): held-out max false <= lim + 0.03, unsafe share <= 0.20, pause: duration <= 1.5 x fixed
  w$elig_false <- w$max_false_held <= w$lim + TOL_TRANSFER + 1e-12
  w$elig_unsafe <- w$unsafe_curves <= LIM_UNSAFE + 1e-12
  fx <- w$duration[w$rule == "F1" & w$column == "tuned"]
  w$elig_duration <- if (cl$policy == "pause" && length(fx)) w$duration <= 1.5 * fx + 1e-9 else TRUE
  w$eligible <- w$complete & w$elig_false & w$elig_unsafe & w$elig_duration
  ## paired differences (tuned columns): vs F1 and vs the best eligible
  tu <- w[w$column == "tuned" & w$complete, ]
  best <- if (any(tu$eligible)) tu$rule[tu$eligible][which.max(tu$primary[tu$eligible])] else NA
  pd <- list()
  pair <- function(a, b, ref) {
    A <- trials[[paste(a, "tuned")]]; B <- trials[[paste(b, "tuned")]]
    if (is.null(A) || is.null(B)) return(NULL)
    mm <- merge(A$rc, B$rc, by = "seed", suffixes = c(".a", ".b")); mm <- mm[mm$ok.a & mm$ok.b & mm$goal.a, ]
    d <- as.numeric(mm$correct_sel.a) - as.numeric(mm$correct_sel.b)
    ds <- rowMeans(sapply(c("S1", "S2", "S3", "S4", "S5", "S8"), function(t) {
      x <- merge(A$scen[[t]], B$scen[[t]], by = "seed", suffixes = c(".a", ".b"))
      as.numeric(x$correct_sel.a) - as.numeric(x$correct_sel.b) }))
    data.frame(cell_id = cl$cell_id, rule = a, versus = ref, versus_rule = b, n_pairs = length(d), d_primary = mean(d),
               d_primary_mcse = mcse(d), lo95 = mean(d) - 1.96 * mcse(d), hi95 = mean(d) + 1.96 * mcse(d),
               d_scen = mean(ds), d_scen_mcse = mcse(ds))
  }
  for (rn in tu$rule) {
    if (rn != "F1") pd[[length(pd) + 1L]] <- pair(rn, "F1", "fixed")
    if (!is.na(best) && rn != best) pd[[length(pd) + 1L]] <- pair(rn, best, "best")
  }
  list(long = do.call(rbind, long), wide = w, paired = do.call(rbind, pd))
}
res <- parallel::mclapply(seq_len(nrow(cells)), function(i) tryCatch(one_cell(i), error = function(e) {
  message("cell ", cells$cell_id[i], ": ", conditionMessage(e)); NULL }), mc.cores = min(cores, nrow(cells)), mc.preschedule = FALSE)
res <- res[!vapply(res, is.null, TRUE)]
bind <- function(k) { x <- lapply(res, `[[`, k); x <- x[!vapply(x, is.null, TRUE)]
  if (!length(x)) return(NULL); nm <- Reduce(union, lapply(x, names))
  do.call(rbind, lapply(x, function(d) { for (cc in setdiff(nm, names(d))) d[[cc]] <- NA; d[nm] })) }
long <- bind("long"); wide <- bind("wide"); paired <- bind("paired")
## fixed-design sample size with the same primary score (log N interpolation over F1 at N 60-300, same delay and
## policy, continue cells at limit 0.10)
fx <- wide[wide$rule == "F1" & wide$column == "tuned" & wide$policy == "continue" & wide$lim == 0.10 & wide$tox_ratio == 1 &
           wide$n_levels == 5 & wide$complete, c("N", "ratio", "primary")]
wide$fixed_equiv_N <- vapply(seq_len(nrow(wide)), function(i) {
  f <- fx[fx$ratio == wide$ratio[i], ]; f <- f[order(f$N), ]
  if (nrow(f) < 2 || is.na(wide$primary[i]) || is.unsorted(f$primary)) return(NA_real_)
  x <- wide$primary[i]
  if (x < min(f$primary) || x > max(f$primary)) return(NA_real_)    # outside N 60-300: no extrapolation
  exp(approx(f$primary, log(f$N), xout = x, ties = "ordered")$y) }, 1)
write.csv(long, file.path(out, "summary_long_v3.csv"), row.names = FALSE)
write.csv(wide, file.path(out, "summary_v3.csv"), row.names = FALSE)
if (!is.null(paired)) write.csv(paired, file.path(out, "paired_v3.csv"), row.names = FALSE)
options(width = 230)
print(wide[wide$column == "tuned", intersect(c("cell_id", "rule", "learn_name", "variant", "c", "primary", "primary_mcse",
  "scen_mean", "max_false_held", "unsafe_curves", "meetings", "eligible", "errors", "net_fired"), names(wide))],
  row.names = FALSE, digits = 3)
cat(sprintf("summarize_v3: %d cells, %d rows (%d incomplete), errors %d, net_fired %d\n", length(res), nrow(wide),
            sum(!wide$complete), sum(wide$errors, na.rm = TRUE), sum(wide$net_fired, na.rm = TRUE)))
