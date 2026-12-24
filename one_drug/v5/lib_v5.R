## lib_v5.R -- copy of one_drug/v4/lib_v4.R; only paths changed (truth_v5.R, engine_v5.R, lib_v5_ext.R and the
##   tuning-curve cache in one_drug/v5/; OD3 and OD4, the V3 and V4 directories, are only read).
## lib_v4.R -- V4 one-drug trial engine: copy of one_drug/v3/lib_v3.R (whose text follows unchanged except the
##   paths: truth and engine come from the V4 copies in one_drug/v4/; OD3 is the V3 directory, read only, whose
##   saved trials are re-scored), plus the V4 additions at the end (section "V4").
## lib_v3.R -- V3 one-drug trial engine. Sourced by every V3 one-drug script.
##   Rules: the V3 copies in designs/v3/ (only recommend returns v3stat in addition; learning unchanged).
##   SPEC3[[rule]]: learning settings (tune lists; the cut-off entry is set to the V2.3 value and never used by the
##     learning), analysis variants (post hoc choices that use the same trial: F1/F2 test/alpha, bsa recommend_up,
##     bqd med/lowest, rarlisted prob/mean), the final selection cut-off c (name, range, direction: a larger c
##     selects less often), the V2.3 chosen (learning, variant, c) and the paper default.
##   select3(rule, st, variant, c): the level index the rule selects at cut-off c from one trial's v3stat (NA = none).
##   run_job3(job): runs one job (cell x rule x learning setting x truth group) and saves a compact rds.
ROOT3 <- "."
OD3 <- file.path(ROOT3, "one_drug/v3")
RULES3 <- file.path(ROOT3, "designs/v3")
`%||%` <- function(a, b) if (is.null(a)) b else a
OD4 <- file.path(ROOT3, "one_drug/v4")
RULES4 <- file.path(ROOT3, "designs/v4")
OD5 <- file.path(ROOT3, "one_drug/v5")       # V5: the V5 copies (truth, engine, extension) are sourced from here
source(file.path(OD5, "truth_v5.R"))
source(file.path(OD5, "engine_v5.R"))

BASE3 <- 20261206L                       # reporting scenarios: trial seed BASE3 + r
BASE3_NULL <- 20261206L + 3000000L       # tuning null set: trial seed + r (the V2.3 calibration seeds)
BASE3_TR <- 20261206L + 7500000L         # tuning random curves: trial seed + k (curve: random_truth(BASE_RC3 + k + 8e6))
BASE3_RC <- 20261206L + 5000000L         # reporting random curves: trial seed + k (curve: random_truth(BASE_RC3 + k + 9e6))

## ------------------------------------------------------------------ rules
RULE_FILES3 <- c(F1 = "F1F2_v3.R", F2 = "F1F2_v3.R", stagewise = "stagewise1d_v3.R",
                 threestage = "threestage_continual_v3.R", continual = "threestage_continual_v3.R",
                 cobe = "cobe_v3.R", bsa = "bsa_v3.R", bqd = "bqd_v3.R", rarlisted = "rarlisted1d_v3.R")
RULE_OBJ3 <- c(F1 = "rule_A_F1", F2 = "rule_A_F2", stagewise = "rule_A_stagewise", threestage = "rule_A_threestage",
               continual = "rule_A_continual", cobe = "rule_A_cobe", bsa = "rule_A_bsa", bqd = "rule_A_bqd",
               rarlisted = "rule_A_rarlisted")
load_rule3 <- function(rn) {
  e <- new.env(parent = globalenv())
  e$source <- function(file, ...) sys.source(if (file.exists(file)) file else file.path(ROOT3, file), envir = e)
  owd <- setwd(ROOT3); on.exit(setwd(owd))
  sys.source(file.path(RULES3, RULE_FILES3[[rn]]), envir = e)
  get(RULE_OBJ3[[rn]], envir = e)
}

## ------------------------------------------------------------------ specs
.ms_def <- function(three) list(eff_score = 0.133, pseudo = if (three) c(0.01, 0.001) else 0.01, lambda = 0.05,
                                rec_margin = 0, rec_min_n = 1, model = "weighted")
.ms_learn <- function(three) {
  d <- .ms_def(three); alt <- if (three) c(0.05, 0.005) else 0.05
  L <- list(d, modifyList(d, list(eff_score = 0.0665)), modifyList(d, list(eff_score = 0.266)),
            modifyList(d, list(pseudo = alt)), modifyList(d, list(lambda = 0.02)), modifyList(d, list(lambda = 0.10)),
            modifyList(d, list(model = "saturating")))
  names(L) <- c("paper", "eff0.0665", "eff0.266", if (three) "pseudo0.05_0.005" else "pseudo0.05", "lambda0.02",
                "lambda0.10", "saturating")
  L
}
.cobe_learn <- local({
  g <- list(); nm <- character(0)
  for (l in c(0.2, 0.3)) for (lam in c(0, 0.05, 0.10)) {
    g[[length(g) + 1]] <- list(l = l, lambda = lam, rec_prob = 0.5, min_n = 3, use_placebo = TRUE)
    nm <- c(nm, sprintf("l%.1f_lam%.2f_pl", l, lam)) }
  for (l in c(0.2, 0.3)) for (lam in c(0, 0.05)) {
    g[[length(g) + 1]] <- list(l = l, lambda = lam, rec_prob = 0.5, min_n = 3, use_placebo = FALSE)
    nm <- c(nm, sprintf("l%.1f_lam%.2f_nopl", l, lam)) }
  names(g) <- nm; g
})
.bqd_def <- list(n_post = 1000, cf_tox = 0.9, cf_fu = 0.9, cf_dr = 0.995, pi_up = 0.3, tox_cut = 0.25, add_w = 0,
                 w = 1, tau = 0.5, delta = 0.2, rec = "lowest", goal = "absolute")
SPEC3 <- list(
  F1 = list(learn = list(fixed = list(n_stages = 1, alpha_mcp = 0.025, margin = 0, test = FALSE)),
            variants = c("notest", "mcp0.025", "mcp0.05", "mcp0.10", "mcp0.20", "mcp0.30"),
            c_name = "margin m (select the lowest candidate with fitted response >= 0.50 + m)", c_range = c(-0.10, 0.30),
            v23 = list(learn = 1, variant = 1, c = 0), paper = list(learn = 1, variant = 2, c = 0)),
  F2 = list(learn = list(fixed_interim = list(n_stages = 2, drop_cut = 0.10, alpha_mcp = 0.025, margin = 0, test = FALSE)),
            variants = c("notest", "mcp0.025", "mcp0.05", "mcp0.10", "mcp0.20", "mcp0.30"),
            c_name = "margin m (as F1)", c_range = c(-0.10, 0.30),
            v23 = list(learn = 1, variant = 1, c = 0), paper = list(learn = 1, variant = 2, c = 0)),
  stagewise = list(learn = list(st3_sp1 = list(n_stages = 3, spread = 1, rec_conf = 0.5, use_placebo = TRUE),
                                st3_sp0 = list(n_stages = 3, spread = 0, rec_conf = 0.5, use_placebo = TRUE),
                                st2_sp1 = list(n_stages = 2, spread = 1, rec_conf = 0.5, use_placebo = TRUE),
                                st2_sp0 = list(n_stages = 2, spread = 0, rec_conf = 0.5, use_placebo = TRUE),
                                st3_sp1_nopl = list(n_stages = 3, spread = 1, rec_conf = 0.5, use_placebo = FALSE)),
            variants = "wald", c_name = "rec_conf (lowest candidate with eta_hat - qnorm(rec_conf) se >= logit 0.50)",
            c_range = c(0.2, 0.9999), v23 = list(learn = 3, variant = 1, c = 0.5), paper = list(learn = 1, variant = 1, c = 0.5)),
  threestage = list(learn = .ms_learn(TRUE), variants = "min1",
            c_name = "rec_margin (lowest candidate with final fitted response >= 0.50 + rec_margin)", c_range = c(-0.10, 0.30),
            v23 = list(learn = 4, variant = 1, c = 0), paper = list(learn = 1, variant = 1, c = 0)),
  continual = list(learn = .ms_learn(FALSE), variants = "min1",
            c_name = "rec_margin (as threestage, within the final window)", c_range = c(-0.10, 0.30),
            v23 = list(learn = 4, variant = 1, c = 0), paper = list(learn = 1, variant = 1, c = 0)),
  cobe = list(learn = .cobe_learn, variants = "prob",
            c_name = "rec_prob (lowest candidate with P(p >= 0.50 | data) >= rec_prob)", c_range = c(0.2, 0.9999),
            v23 = list(learn = 4, variant = 1, c = 0.5), paper = list(learn = 2, variant = 1, c = 0.5)),
  bsa = list(learn = list(m12_xi0.05 = list(m0 = 12, xi = 0.05, recommend_up = TRUE, tox_stop = TRUE, rec_gate = 0.5),
                          m9_xi0.10 = list(m0 = 9, xi = 0.10, recommend_up = TRUE, tox_stop = TRUE, rec_gate = 0.5)),
            variants = c("final_move", "recommend_up"),
            c_name = "rec_gate g (our gate; the BSA level is selected if P(p >= 0.50 | its own patients) >= g; g 0 = no gate)",
            c_range = c(0, 0.9999), v23 = list(learn = 1, variant = 2, c = 0.5), paper = list(learn = 1, variant = 1, c = 0)),
  bqd = list(learn = list(paper = .bqd_def, fu0.8 = modifyList(.bqd_def, list(cf_fu = 0.8)),
                          CE0.7_w2 = modifyList(.bqd_def, list(cf_fu = 0.7, w = 2)),
                          relative = modifyList(.bqd_def, list(goal = "relative"))),
            variants = c("med", "lowest"),
            c_name = "C_dr (proof of concept if max_j P(mu_j > mu_placebo) > C_dr; 0 = gate off)", c_range = c(0, 0.9995),
            v23 = list(learn = 1, variant = 2, c = 0.995), paper = list(learn = 1, variant = 1, c = 0.991)),
  rarlisted = list(learn = list(gamma0.05 = list(gamma = 0.05, rec_rule = "prob", rec_prob = 0.6),
                                gamma0.10 = list(gamma = 0.10, rec_rule = "prob", rec_prob = 0.6),
                                gamma0.20 = list(gamma = 0.20, rec_rule = "prob", rec_prob = 0.6),
                                gamma0.30 = list(gamma = 0.30, rec_rule = "prob", rec_prob = 0.6)),
            variants = c("prob", "mean"),
            c_name = "prob: rec_prob (P(p >= 0.50 | data) >= c); mean: margin (posterior mean >= 0.50 + c)",
            c_range = list(prob = c(0.2, 0.9999), mean = c(-0.10, 0.30)),
            v23 = list(learn = 3, variant = 1, c = 0.6), paper = list(learn = 1, variant = 2, c = 0))
)
RULES3_ALL <- names(SPEC3)
c_range3 <- function(rn, v) { r <- SPEC3[[rn]]$c_range; if (is.list(r)) r[[SPEC3[[rn]]$variants[v]]] else r }
## a trial's v3stat (variants x levels) as a matrix
.stm <- function(st, i) matrix(st[i, , ], nrow = dim(st)[2])

## first index j with ok[j] TRUE, NA if none
.first <- function(ok) { k <- which(ok); if (length(k)) k[1] else NA_integer_ }
select3 <- function(rn, st, v, c) {
  switch(rn,
    F1 = , F2 = .first(!is.na(st[v, ]) & st[v, ] >= 0.50 + c - 1e-12),
    threestage = , continual = .first(!is.na(st[v, ]) & st[v, ] >= 0.50 + c - 1e-9),
    F1L = , stagewise = .first(!is.na(st[1, ]) & !is.na(st[2, ]) & st[1, ] - qnorm(c) * st[2, ] >= qlogis(0.50) - 1e-12),
    F1d5 = .first(!is.na(st[v, ]) & st[v, ] >= 0.50 + c - 1e-12),
    cobe = .first(!is.na(st[1, ]) & st[1, ] >= c),
    bsa = { j <- which(!is.na(st[v, ])); if (length(j) && (c <= 0 || st[v, j[1]] >= c)) j[1] else NA_integer_ },
    bqd = { j <- which(!is.na(st[v, ])); if (length(j) && (c <= 0 || st[v, j[1]] > c)) j[1] else NA_integer_ },
    rarlisted = if (v == 1) .first(!is.na(st[1, ]) & st[1, ] >= c) else .first(!is.na(st[2, ]) & st[2, ] >= 0.50 + c),
    stop("select3: unknown rule ", rn))
}
## selection for all trials of a job (st: array trials x variants x levels)
select3_all <- function(rn, st, v, c) vapply(seq_len(dim(st)[1]), function(i) select3(rn, .stm(st, i), v, c), 1L)

## per trial, the largest cut-off at which the trial still selects (selection iff c <= thr; for bqd iff c < thr or
## c <= 0). Used for fast false-selection curves on the null set.
thr3 <- function(rn, st, v) {
  vapply(seq_len(dim(st)[1]), function(i) {
    m <- .stm(st, i)
    s <- switch(rn,
      F1 = , F2 = , F1d5 = m[v, ] - 0.50 + 1e-12, threestage = , continual = m[v, ] - 0.50 + 1e-9,
      F1L = , stagewise = { z <- (m[1, ] - qlogis(0.50) + 1e-12) / m[2, ]; ifelse(m[2, ] > 0, pnorm(z), ifelse(m[1, ] - qlogis(0.50) + 1e-12 >= 0, 1, 0)) },
      cobe = m[1, ], bsa = m[v, ], bqd = m[v, ], rarlisted = if (v == 1) m[1, ] else m[2, ] - 0.50)
    s <- s[!is.na(s)]; if (length(s)) max(s) else -Inf
  }, 1)
}
## false-selection share at cut-off c from thr (null truths: every selection is false)
fsel_at3 <- function(rn, thr, c) if (rn == "bqd") mean(c <= 0 & is.finite(thr) | thr > c) else mean(thr >= c)

## ------------------------------------------------------------------ cells and jobs
## run key: the trial features that define the simulated trials (cells that differ only in the limit share it)
runkey3 <- function(x) sprintf("N%d_r%s_%s_t%s_L%d", as.integer(x$N), format(as.numeric(x$ratio)), x$policy,
                               format(as.numeric(x$tox_ratio)), as.integer(x$nlev))
## the 23 one-drug cells of
cells3 <- function() {
  mk <- function(N, ratio, policy = "continue", lim = 0.10, tox_ratio = 1, nlev = 5L, what = "")
    data.frame(N = N, ratio = ratio, policy = policy, lim = lim, tox_ratio = tox_ratio, nlev = nlev, what = what)
  d <- rbind(do.call(rbind, lapply(c(60, 100, 200, 300), function(n) do.call(rbind, lapply(c(0, 0.25, 0.5),
               function(r) mk(n, r, what = "size x delay"))))),
             do.call(rbind, lapply(c(100, 200), function(n) do.call(rbind, lapply(c(0.25, 0.5),
               function(r) mk(n, r, "pause", what = "pause"))))),
             do.call(rbind, lapply(c(100, 200), function(n) rbind(mk(n, 0.25, lim = 0.05, what = "limit"),
                                                                  mk(n, 0.25, lim = 0.20, what = "limit")))),
             mk(100, 0.5, tox_ratio = 0.25, what = "toxicity seen sooner"), mk(200, 0.5, tox_ratio = 0.25, what = "toxicity seen sooner"),
             mk(100, 0.25, nlev = 10L, what = "ten levels"))
  d$cell_id <- sprintf("A%02d", seq_len(nrow(d)))
  d$runkey <- vapply(seq_len(nrow(d)), function(i) runkey3(d[i, ]), "")
  d$rules <- vapply(seq_len(nrow(d)), function(i) {
    r <- RULES3_ALL
    if (d$policy[i] == "pause") r <- setdiff(r, c("continual", "cobe", "bsa"))
    if (!d$N[i] %in% c(100, 200)) r <- setdiff(r, "rarlisted")
    paste(r, collapse = ";") }, "")
  d$misplanned <- d$policy == "continue"      # V2.3 main-cell constants also reported (mis-planned column)
  d[, c("cell_id", "N", "ratio", "policy", "lim", "tox_ratio", "nlev", "what", "runkey", "rules", "misplanned")]
}
TUNE_GROUPS3 <- c(SETA3_NULLSET, "TR")
REP_GROUPS3 <- c("RC", SETA2_SCENARIOS)
rep_R3 <- function(g, scale = 1) as.integer(round(scale * switch(g, RC = 5000, S0 = 5000, 2000)))
tune_R3 <- function(g, scale = 1) as.integer(round(scale * 1000))
job_out3 <- function(out, phase, rk, rn, learn, g) file.path(out, phase, rk, sprintf("%s_L%d_%s.rds", rn, as.integer(learn), g))
## cfg of a cell (one row of cells.csv: N, ratio, policy, tox_ratio, nlev)
cfg3 <- function(cell) {
  lev <- if (as.integer(cell$nlev) == 10L) SETA3_LEVELS10 else SETA2_LEVELS
  cfg <- default_cfg_A2(N = as.integer(cell$N), ratio = as.numeric(cell$ratio), policy = cell$policy, levels = lev)
  cfg$tox_ratio <- as.numeric(cell$tox_ratio); cfg$score_old <- FALSE
  cfg
}
tune_curves_cached <- function(nlev) {
  f <- file.path(OD5, "out", sprintf("tune_curves_L%d.rds", nlev))     # V5: copy of the V3 file
  if (file.exists(f)) return(readRDS(f))
  ks <- tune_curves_v3(if (nlev == 10) SETA3_LEVELS10 else SETA2_LEVELS, 1000L)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); saveRDS(ks, f); ks
}
## seeds and truth of a truth group: C0, C0n, C0t (tuning nulls), TR (tuning random), S0..S8, RC (reporting random)
group3 <- function(g, R, nlev) {
  if (g %in% SETA3_NULLSET) { tr <- get_truth_v2(g); return(list(seeds = BASE3_NULL + seq_len(R), truth = function(s) tr)) }
  if (g == "TR") { ks <- tune_curves_cached(nlev)[seq_len(R)]
    return(list(seeds = BASE3_TR + ks, truth = function(s) random_truth(s - BASE3_TR + BASE_RC3 + 8e6), curve = ks)) }
  if (g == "RC") return(list(seeds = BASE3_RC + seq_len(R), truth = function(s) random_truth(s + 9e6), curve = seq_len(R)))
  tr <- get_truth_v2(g); list(seeds = BASE3 + seq_len(R), truth = function(s) tr)
}

SCAL3 <- c("seed", "goal_i", "rec_i", "sel", "sel_correct", "false_sel", "share_unsafe", "duration", "n_meetings",
           "mean_resp", "n_enrolled", "stopped", "n_clamped", "net_fired", "n_elig", "t_rule")
## one job: list(job_id, cell_id, rule, learn, group, R, N, ratio, policy, tox_ratio, nlev, out)
run_job3 <- function(job, rule = NULL) {
  if (file.exists(job$out)) return(invisible("exists"))
  rn <- job$rule; sp <- SPEC3[[rn]]
  rule <- rule %||% load_rule3(rn)
  cfg <- cfg3(job); cfg$tune <- sp$learn[[as.integer(job$learn)]]
  if (rn == "stagewise") rule <- rule$make(modifyList(rule$defaults, cfg$tune))
  gr <- group3(job$group, as.integer(job$R), as.integer(job$nlev))
  L <- length(cfg$levels); nv <- length(sp$variants)
  n <- length(gr$seeds)
  st <- array(NA_real_, c(n, max(nv, 2L), L)); lv <- array(NA_real_, c(n, 5L, L))
  sc <- matrix(NA_real_, n, length(SCAL3), dimnames = list(NULL, SCAL3)); errs <- character(0)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) {
    s <- gr$seeds[i]
    r <- tryCatch(run_trial_v2(rule, gr$truth(s), cfg, s), error = function(e) conditionMessage(e))
    if (is.character(r)) { errs <- c(errs, sprintf("seed %d: %s", s, r)); next }
    a <- attr(r, "v3stat"); b <- attr(r, "v3lev")
    if (is.null(a)) { errs <- c(errs, sprintf("seed %d: no v3stat", s)); next }
    st[i, seq_len(nrow(a)), ] <- a; lv[i, , ] <- b
    sc[i, ] <- vapply(SCAL3, function(k) as.numeric(r[[k]]), 1)
  }
  el <- proc.time()[["elapsed"]] - t0
  res <- list(job = job, spec_learn = cfg$tune, levels = cfg$levels, curve = gr$curve, st = st, lev = lv,
              scal = sc, errors = errs, elapsed = el, ms_per_trial = 1000 * el / n, date = format(Sys.time()))
  dir.create(dirname(job$out), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(job$out, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, job$out)
  invisible(res)
}

## measures of one job's trials at (variant v, cut-off c): per-trial vectors. As the engine: a selection of a level
## that is closed at the end counts as no selection (mask_closed3, applied by score3 and by the tuning); a
## selection of an open, non-eligible level is counted in net (the engine's safety net; it must be 0).
mask_closed3 <- function(res) {
  cl <- !is.na(res$lev[, 4, , drop = FALSE]) & res$lev[, 4, , drop = FALSE] == 0
  if (any(cl)) for (v in seq_len(dim(res$st)[2])) { s <- res$st[, v, , drop = FALSE]; s[cl] <- NA; res$st[, v, ] <- s }
  res
}
score3 <- function(res, v, c) {
  rn <- res$job$rule
  res <- mask_closed3(res)
  j <- select3_all(rn, res$st, v, c)
  n <- length(j); ok <- !is.na(res$scal[, "seed"])
  cls <- vapply(seq_len(n), function(i) if (is.na(j[i])) NA_real_ else res$lev[i, 1, j[i]], 1)
  p3 <- vapply(seq_len(n), function(i) if (is.na(j[i])) 0 else res$lev[i, 2, j[i]], 1)
  elig <- vapply(seq_len(n), function(i) if (is.na(j[i])) TRUE else res$lev[i, 3, j[i]] == 1, TRUE)
  goal <- !is.na(res$scal[, "goal_i"])
  sel <- !is.na(j)
  data.frame(ok = ok, sel = sel, goal = goal, correct_sel = sel & !is.na(cls) & cls == 1,
             low = sel & !is.na(cls) & cls == 0, high = sel & !is.na(cls) & cls == 2,
             false_sel = sel & !goal, correct = ifelse(goal, sel & !is.na(cls) & cls == 1, !sel),
             p3 = p3, net = sel & !elig, sel_level = j)
}

## V4 additions
source(file.path(OD5, "lib_v5_ext.R"))
