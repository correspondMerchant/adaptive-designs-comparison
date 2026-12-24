## lib_v5_ext.R -- copy of one_drug/v4/lib_v4_ext.R. V5 changes: repetition offset REP_BASE5 + 1e6 r with
##   REP_BASE5 = 30e6 (item O9); its tuning curves cached in one_drug/v5/out/ with the base in the file name;
##   reporting files looked up in the V5 output, then the V3 output; cells5. The V4 header follows.
## lib_v4_ext.R -- V4 additions to the one-drug trial engine. Sourced at the
## end of lib_v4.R. Nothing here changes a V3 trial: the V3 rules, engine, seeds and scoring are used as they are.
##   New designs: F1L (fixed allocation with the LAGO final rule, designs/v4/F1L_v4.R; re-scored as stagewise)
##     and F1d5 (the fixed design F1 run on the five doses 0.2..., 1.0 in the ten-dose cell; scored with the goal
##     judged at the ten doses: item O8).
##   Job fields added (all optional; V3 jobs have none): start (planned start dose, cfg$start; default 0.6), rep
##     (tuning repetition r: seed offset 20e6 + 1e6 r for the tuning nulls and the tuning curves), curves ("v3" or
##     "alt": the reporting curves from random_truth_alt, item O6), goal_nlev (levels at which the goal is judged).
##   score4: score3 plus the split of a "high" selection into effective above the window (safe) and unsafe, the
##     window variants [0.50, 0.65] and [0.50, 0.70], the confirmed go (final test) and the per-trial truths.

## ------------------------------------------------------------------ rules and specs
RULE_FILES3 <- c(RULE_FILES3, F1L = "F1L_v4.R", F1d5 = "F1F2_v3.R")
RULE_OBJ3 <- c(RULE_OBJ3, F1L = "rule_A_F1L", F1d5 = "rule_A_F1")
load_rule3 <- function(rn) {
  e <- new.env(parent = globalenv())
  e$source <- function(file, ...) sys.source(if (file.exists(file)) file else file.path(ROOT3, file), envir = e)
  owd <- setwd(ROOT3); on.exit(setwd(owd))
  f <- if (rn == "F1L") file.path(RULES4, RULE_FILES3[[rn]]) else file.path(RULES3, RULE_FILES3[[rn]])
  sys.source(f, envir = e)
  get(RULE_OBJ3[[rn]], envir = e)
}
SPEC3$F1L <- list(learn = list(fixed_lago = list(n_stages = 1, spread = 0, rec_conf = 0.5, use_placebo = TRUE)),
  variants = "wald", c_name = "rec_conf (lowest candidate with eta_hat - qnorm(rec_conf) se >= logit 0.50; as stagewise)",
  c_range = c(0.2, 0.9999), v23 = list(learn = 1, variant = 1, c = 0.5), paper = list(learn = 1, variant = 1, c = 0.5))
SPEC3$F1d5 <- modifyList(SPEC3$F1, list(c_name = "margin m (as F1; five of the ten doses)"))
RULES4_ALL <- c(RULES3_ALL, "F1L")

## ------------------------------------------------------------------ truths
## O6: second distribution of random curves. As random_truth (engine/drugs/truth_v2.R) with the same ten uniforms,
## except ED50 U(0.3, 1.5), maximum effect E U(0, 0.35), placebo U(0.20, 0.35).
random_truth_alt <- function(seed) {
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  u <- runif(10)
  sig <- u[1] < 0.5
  p0 <- 0.20 + 0.15 * u[2]; E <- 0.35 * u[3]; ed50 <- 0.3 + 1.2 * u[4]; h <- if (sig) 1 + 3 * u[5] else 1
  pk <- u[6] < 0.20; dpk <- 0.3 + 0.5 * u[7]; dl <- 0.3 + 0.7 * u[8]
  cross <- 0.6 + 0.9 * u[9]
  base <- function(d) E * (d^h / (ed50^h + d^h)) / (1 / (ed50^h + 1))
  f <- if (!pk) function(d) p0 + base(d) else function(d) p0 + base(d) * (1 - dl * pmax(0, d - dpk) / (1 - dpk))
  list(name = sprintf("Ralt%d", seed), key = "random_alt", two = FALSE,
       desc = sprintf("%s p0=%.3f E=%.3f ED50=%.3f h=%.2f%s tox30=%.3f", if (sig) "sigEmax" else "Emax", p0, E, ed50, h,
                      if (pk) sprintf(" peak d=%.2f drop=%.2f", dpk, dl) else "", cross),
       p_pl = p0, p_resp = f, p_tox = tox_logistic(cross), rho_rt = 0,
       par = c(sig = sig, p0 = p0, E = E, ed50 = ed50, h = h, peak = pk, d_pk = dpk, delta = dl, tox30 = cross))
}
## V5: base of the repetition offset (item O9: 30e6; with 20e6 the V4 item O7 trials are reproduced)
REP_BASE5 <- 30e6
off_rep4 <- function(rep) { rep <- as.integer(rep %||% 0L); if (is.na(rep) || rep == 0L) 0 else REP_BASE5 + 1e6 * rep }
.lev_of <- function(nlev) if (as.integer(nlev) == 10L) SETA3_LEVELS10 else SETA2_LEVELS
## tuning curves of repetition rep (rep 0 = the V3 curves): the first 1000 curves random_truth(BASE_RC3 + off + k + 8e6)
## with a goal at the levels
tune_curves_rep4 <- function(nlev, rep = 0L) {
  if (off_rep4(rep) == 0) return(tune_curves_cached(nlev))
  f <- file.path(OD5, "out", sprintf("tune_curves_L%d_off%dM_rep%d.rds", as.integer(nlev), as.integer(REP_BASE5 / 1e6), as.integer(rep)))
  if (file.exists(f)) return(readRDS(f))
  lev <- .lev_of(nlev); off <- off_rep4(rep); ks <- integer(0); k <- 0L
  while (length(ks) < 1000L) { k <- k + 1L
    if (!is.na(truth_info(random_truth(BASE_RC3 + off + k + 8e6), lev)$goal_i)) ks <- c(ks, k) }
  tmp <- paste0(f, ".tmp", Sys.getpid()); saveRDS(ks, tmp); file.rename(tmp, f); ks
}
.nz <- function(x, d) if (is.null(x) || length(x) == 0 || is.na(x[1]) || identical(x[1], "")) d else x[1]
group4 <- function(g, R, nlev, rep = 0L, curves = "v3") {
  off <- off_rep4(rep)
  if (g %in% SETA3_NULLSET) { tr <- get_truth_v2(g); return(list(seeds = BASE3_NULL + off + seq_len(R), truth = function(s) tr)) }
  if (g == "TR") { ks <- tune_curves_rep4(nlev, rep)[seq_len(R)]
    return(list(seeds = BASE3_TR + off + ks, truth = function(s) random_truth(s - BASE3_TR + BASE_RC3 + 8e6), curve = ks)) }
  if (g == "RC" && identical(curves, "alt"))
    return(list(seeds = BASE3_RC + seq_len(R), truth = function(s) random_truth_alt(s + 11e6), curve = seq_len(R)))
  group3(g, R, nlev)
}
cfg4 <- function(job) {
  cfg <- cfg3(job)
  st <- suppressWarnings(as.numeric(.nz(job$start, NA))); if (!is.na(st)) cfg$start <- st
  cfg
}

## ------------------------------------------------------------------ one job (as run_job3, with the V4 fields)
run_job4 <- function(job, rule = NULL) {
  if (file.exists(job$out)) return(invisible("exists"))
  rn <- job$rule; sp <- SPEC3[[rn]]
  rule <- rule %||% load_rule3(rn)
  cfg <- cfg4(job); cfg$tune <- sp$learn[[as.integer(job$learn)]]
  if (rn == "stagewise") rule <- rule$make(modifyList(rule$defaults, cfg$tune))
  gnl <- as.integer(.nz(job$goal_nlev, job$nlev))
  gr <- group4(job$group, as.integer(job$R), gnl, .nz(job$rep, 0L), .nz(job$curves, "v3"))
  L <- length(cfg$levels); nv <- length(sp$variants)
  n <- length(gr$seeds)
  st <- array(NA_real_, c(n, max(nv, 2L), L)); lv <- array(NA_real_, c(n, 5L, L))
  sc <- matrix(NA_real_, n, length(SCAL3), dimnames = list(NULL, SCAL3)); errs <- character(0)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) {
    s <- gr$seeds[i]
    r <- tryCatch(run_trial_v2(rule, gr$truth(s), cfg, s), error = function(e) conditionMessage(e))
    if (is.character(r)) { errs <- c(errs, sprintf("seed %.0f: %s", s, r)); next }
    a <- attr(r, "v3stat"); b <- attr(r, "v3lev")
    if (is.null(a)) { errs <- c(errs, sprintf("seed %.0f: no v3stat", s)); next }
    st[i, seq_len(nrow(a)), ] <- a; lv[i, , ] <- b
    sc[i, ] <- vapply(SCAL3, function(k) as.numeric(r[[k]]), 1)
  }
  el <- proc.time()[["elapsed"]] - t0
  res <- list(job = job, spec_learn = cfg$tune, levels = cfg$levels, start = cfg$start, curve = gr$curve, st = st,
              lev = lv, scal = sc, errors = errs, elapsed = el, ms_per_trial = 1000 * el / n, date = format(Sys.time()))
  dir.create(dirname(job$out), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(job$out, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, job$out)
  invisible(res)
}

## ------------------------------------------------------------------ truths per trial (re-computed from the seeds)
.tm_cache <- new.env()
truth_mats4 <- function(res, goal_levels = NULL) {
  jb <- res$job; n <- nrow(res$scal); lev <- res$levels; gl <- goal_levels %||% lev
  rep <- .nz(jb$rep, 0L); cur <- .nz(jb$curves, "v3"); gnl <- as.integer(.nz(jb$goal_nlev, jb$nlev))
  key <- paste(jb$group, gnl, rep, cur, n, paste(lev, collapse = ","), paste(gl, collapse = ","))
  if (!is.null(.tm_cache[[key]])) return(.tm_cache[[key]])
  gr <- group4(jb$group, n, gnl, rep, cur)
  one <- function(tr) { a <- truth_info(tr, lev); b <- if (identical(gl, lev)) a else truth_info(tr, gl)
    list(p = a$p, u = a$unsafe, g = b$goal_i) }
  if (jb$group %in% c(SETA2_SCENARIOS, SETA3_NULLSET)) { o <- one(gr$truth(gr$seeds[1])); tl <- rep(list(o), n) }
  else tl <- lapply(gr$seeds, function(s) one(gr$truth(s)))
  out <- list(seeds = gr$seeds, P = do.call(rbind, lapply(tl, `[[`, "p")), U = do.call(rbind, lapply(tl, `[[`, "u")),
              goal_i = vapply(tl, function(o) as.integer(o$g), 1L))
  .tm_cache[[key]] <- out
  out
}

## ------------------------------------------------------------------ scoring with the V4 measures
## goal_levels: levels at which the goal is judged (O8: the ten doses for F1d5); default the trial's own levels.
score4 <- function(res, v, c, goal_levels = NULL) {
  s <- score3(res, v, c)
  tm <- truth_mats4(res, goal_levels)
  n <- nrow(s); j <- s$sel_level; jj <- ifelse(is.na(j), 1L, j); ix <- cbind(seq_len(n), jj)
  ok <- !is.na(res$scal[, "seed"])
  if (!isTRUE(all.equal(as.numeric(tm$seeds[ok]), as.numeric(res$scal[ok, "seed"])))) stop("score4: seeds differ from the job's")
  pj <- ifelse(is.na(j), NA_real_, tm$P[ix]); uj <- ifelse(is.na(j), NA, tm$U[ix])
  if (!is.null(goal_levels)) {
    s$goal <- !is.na(tm$goal_i); s$false_sel <- s$sel & !s$goal
    s$correct <- ifelse(s$goal, s$correct_sel, !s$sel)
  }
  s$goal_i <- if (is.null(goal_levels)) as.integer(res$scal[, "goal_i"]) else tm$goal_i
  tol <- SETA2_TOL
  s$above <- s$sel & !is.na(uj) & !uj & pj > 0.60 + tol
  s$unsafe_sel <- s$sel & !is.na(uj) & uj
  s$cw60 <- s$sel & !is.na(uj) & !uj & pj >= 0.50 - tol & pj <= 0.60 + tol
  s$cw65 <- s$sel & !is.na(uj) & !uj & pj >= 0.50 - tol & pj <= 0.65 + tol
  s$cw70 <- s$sel & !is.na(uj) & !uj & pj >= 0.50 - tol & pj <= 0.70 + tol
  z <- ifelse(is.na(j), NA_real_, res$lev[cbind(seq_len(n), 5L, jj)])
  s$cgo <- s$sel & !is.na(z) & z > qnorm(1 - 0.025)
  s$seed <- res$scal[, "seed"]; s$share_unsafe <- res$scal[, "share_unsafe"]; s$duration <- res$scal[, "duration"]
  s$n_meetings <- res$scal[, "n_meetings"]; s$n_err <- length(res$errors)
  attr(s, "levels") <- res$levels; attr(s, "elapsed") <- res$elapsed
  s
}
## reporting file of (run key, rule, learning setting, group): the V4 output if it exists, else the V3 one
rep_file4 <- function(rk, rn, l, g) {
  for (d in c(file.path(OD5, "out"), file.path(OD3, "out"))) { f <- job_out3(d, "rep", rk, rn, l, g); if (file.exists(f)) return(f) }
  NA_character_
}
load_col4 <- function(rk, rn, l, v, c, groups = REP_GROUPS3, goal_levels = NULL) {
  fs <- vapply(groups, function(g) rep_file4(rk, rn, l, g), "")
  if (anyNA(fs)) return(NULL)
  setNames(lapply(fs, function(f) score4(readRDS(f), v, c, goal_levels)), groups)
}
mcse4 <- function(x) { x <- as.numeric(x); if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_ }
## categories on a set of trials of truths with a goal (none + below + correct + above + unsafe = 1)
cats4 <- function(s) data.frame(n = nrow(s), none = mean(!s$sel), below = mean(s$low), correct = mean(s$correct_sel),
                                above = mean(s$above), unsafe = mean(s$unsafe_sel))
## one-row summary of one column (design at its constants); start_i = index of the start dose in the goal levels
col_summary4 <- function(sc, start_i) {
  rc <- sc$RC[sc$RC$ok, ]; g <- rc[rc$goal, ]; ng <- rc[!rc$goal, ]
  sn <- intersect(c("S1", "S2", "S3", "S4", "S5", "S8"), names(sc)); held <- intersect(c("S0", "S6", "S7"), names(sc))
  out <- data.frame(n_curves = nrow(rc), n_goal_curves = nrow(g), primary = mean(g$correct_sel), primary_mcse = mcse4(g$correct_sel),
    none_goal = mean(!g$sel), below_goal = mean(g$low), above_goal = mean(g$above), unsafe_goal = mean(g$unsafe_sel),
    p3_goal = mean(g$p3), p3_all = mean(rc$p3),
    primary_below = mean(g$correct_sel[g$goal_i < start_i]), primary_at = mean(g$correct_sel[g$goal_i == start_i]),
    primary_above = mean(g$correct_sel[g$goal_i > start_i]),
    n_below = sum(g$goal_i < start_i), n_at = sum(g$goal_i == start_i), n_above = sum(g$goal_i > start_i),
    false_null_curves = mean(ng$false_sel), unsafe_curves = mean(rc$share_unsafe), meetings = mean(rc$n_meetings),
    duration = mean(rc$duration), cgo_goal = mean(g$cgo), cgo_correct_goal = mean(g$cgo & g$correct_sel))
  if (length(sn)) out$scen_mean <- mean(vapply(sn, function(t) mean(sc[[t]]$correct_sel), 1))
  for (t in sn) { out[[paste0("correct_", t)]] <- mean(sc[[t]]$correct_sel); out[[paste0("correct_", t, "_mcse")]] <- mcse4(sc[[t]]$correct_sel) }
  for (t in held) { out[[paste0("false_", t)]] <- mean(sc[[t]]$false_sel); out[[paste0("false_", t, "_mcse")]] <- mcse4(sc[[t]]$false_sel) }
  if (length(held)) out$max_false_held <- max(vapply(held, function(t) mean(sc[[t]]$false_sel), 1))
  sall <- intersect(SETA2_SCENARIOS, names(sc))
  if (length(sall)) out$unsafe_scen_max <- max(vapply(sall, function(t) mean(sc[[t]]$share_unsafe), 1))
  if ("S0" %in% names(sc)) out$cgo_S0 <- mean(sc$S0$cgo)
  out$errors <- sum(vapply(sc, function(s) s$n_err[1], 1)); out$net_fired <- sum(vapply(sc, function(s) sum(s$net), 1))
  out
}
## paired differences of every design from the reference on the curves with a goal (common random numbers): mean,
## MCSE, paired 95%, Bonferroni over the K other designs, max-t simultaneous 95% (20000 normal draws, seed 1).
## Y: named list of per-trial 0/1 vectors on the same trials (same seeds, same order).
paired4 <- function(Y, ref, simult = TRUE) {
  oth <- setdiff(names(Y), ref); if (!length(oth)) return(NULL)
  D <- sapply(oth, function(j) as.numeric(Y[[j]]) - as.numeric(Y[[ref]])); D <- matrix(D, ncol = length(oth), dimnames = list(NULL, oth))
  n <- nrow(D); m <- colMeans(D); se <- apply(D, 2, sd) / sqrt(n); K <- length(oth)
  zb <- qnorm(1 - 0.025 / K); crit <- NA_real_
  if (simult) {
    V <- cov(D) / n; s <- sqrt(diag(V)); R <- V / outer(s, s); R[!is.finite(R)] <- 0; diag(R) <- 1
    e <- eigen(R, symmetric = TRUE); A <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), K) %*% t(e$vectors)
    set.seed(1); Z <- matrix(rnorm(20000 * K), 20000, K) %*% A
    crit <- unname(quantile(apply(abs(Z), 1, max), 0.95))
  }
  data.frame(rule = oth, versus = ref, n_pairs = n, diff = m, mcse = se, lo95 = m - 1.96 * se, hi95 = m + 1.96 * se,
             K = K, z_bonf = zb, lo_bonf = m - zb * se, hi_bonf = m + zb * se, crit_maxt = crit,
             lo_maxt = m - crit * se, hi_maxt = m + crit * se, row.names = NULL)
}
## fixed-design N with the same primary (log-N interpolation over the V3 F1 tuned primaries at N 60-300 of the same
## delay; continue, limit 0.10, toxicity ratio 1, five levels). NA outside the range.
.eqN_tab <- NULL
equivN4 <- function(x, ratio) {
  if (is.null(.eqN_tab)) { w <- read.csv(file.path(OD3, "out", "summary_v3.csv"), stringsAsFactors = FALSE)
    .eqN_tab <<- w[w$rule == "F1" & w$column == "tuned" & w$policy == "continue" & w$lim == 0.10 & w$tox_ratio == 1 &
                   w$n_levels == 5, c("N", "ratio", "primary")] }
  f <- .eqN_tab[abs(.eqN_tab$ratio - ratio) < 1e-9, ]; f <- f[order(f$N), ]
  vapply(x, function(xx) {
    if (nrow(f) < 2 || is.na(xx) || is.unsorted(f$primary) || xx < min(f$primary) || xx > max(f$primary)) return(NA_real_)
    exp(approx(f$primary, log(f$N), xout = xx, ties = "ordered")$y) }, 1)
}
## the V3 recommendation rule for one cell. w: one row per design with rule, primary,
## max_false_held, unsafe_curves, meetings; Y: per-trial correct selection on the curves with a goal (named list).
rec_rule4 <- function(w, Y, lim, fixed = "F1", pause = FALSE) {
  w$eligible <- w$max_false_held <= lim + 0.03 + 1e-12 & w$unsafe_curves <= 0.20 + 1e-12
  if (pause) w$eligible <- w$eligible & w$duration <= 1.5 * w$duration[w$rule == fixed] + 1e-9
  pf <- paired4(Y, fixed, simult = FALSE)
  w$d_fixed <- pf$diff[match(w$rule, pf$rule)]; w$lo95_fixed <- pf$lo95[match(w$rule, pf$rule)]
  w$better_than_fixed <- !is.na(w$lo95_fixed) & w$lo95_fixed > 0
  if (!any(w$eligible)) { w$best <- FALSE; w$recommended <- FALSE
    attr(w, "text") <- sprintf("no design keeps false selection near the limit; smallest held-out false selection %.3f (%s)",
                               min(w$max_false_held), w$rule[which.min(w$max_false_held)]); return(w) }
  b <- w$rule[w$eligible][which.max(w$primary[w$eligible])]
  pb <- paired4(Y, b, simult = FALSE)
  w$lo95_best <- pb$lo95[match(w$rule, pb$rule)]
  w$best <- w$rule == b
  w$recommended <- w$eligible & (w$best | (!is.na(w$lo95_best) & w$lo95_best > -0.03))
  r <- w[w$recommended, ]; r <- r[order(r$meetings, -r$primary), ]
  attr(w, "text") <- sprintf("best %s %.3f; recommended (fewer meetings first): %s; better than the fixed design: %s", b,
    w$primary[w$best], paste(r$rule, collapse = ", "),
    if (any(w$better_than_fixed & w$eligible)) paste(w$rule[w$better_than_fixed & w$eligible], collapse = ", ") else "none")
  w
}
## cells of the V4 new runs (items O4-O8): out/cells_v4.csv, written by make_jobs4.R
cells4 <- function() read.csv(file.path(OD4, "out", "cells_v4.csv"), stringsAsFactors = FALSE)
## V5: cells of the V5 runs (item O9), out/cells_v5.csv written by make_jobs5.R
cells5 <- function() read.csv(file.path(OD5, "out", "cells_v5.csv"), stringsAsFactors = FALSE)
