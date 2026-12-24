# common_v4.R -- Set B (centers) V4 layer: a copy of centers/v3/common_v3.R with the V4 additions of
#  (CENTERS C1-C4; decisions in centers/v4/):
#   - design B2L (fixed factorial allocation, LAGO final rule; designs/v4/B2L_v4.R);
#   - matched mode (C3): ICC 0.362 with the conditional effects of every scenario and random model multiplied by
#     MATCH_K so that the marginal effects equal those at ICC 0.10 (set_match_v4);
#   - tuning-replication seeds (C4): set_rep_v4(r) moves the null-set trial seeds and the tuning curves;
#   - every file written goes under centers/v4/; V3 files (curve tables, saved trials) are only read.
# Original V3 header: Set B (centers) V3 layer (decisions in
# centers/v3/). The V2.3 engine, truths, rules and scoring are SOURCED unchanged; nothing under
# engine/centers, designs/base or config is written. Rule objects with the V3 statistics: designs/v3/setB_stats_v3.R.
# Per trial the engine runs the V2.3 rule unchanged; the wrapped recommend also stores the statistics needed to
# re-apply the design's final selection rule at any cut-off c (v3_stats), so tuning and reporting re-score saved
# statistics instead of rerunning trials.
source("engine/centers/lib_v2_1.R")
source("designs/v4/setB_stats_v4.R")
source("designs/v4/B2L_v4.R")
suppressMessages({ library(parallel); library(jsonlite) })

V3B <- "centers/v3"         # read only
V4B <- "centers/v4"
MATCH_K <- NULL                    # C3 matched mode: scale of the conditional effects (NULL = off)
REP_V4 <- 0L                       # C4 tuning repetition (0 = the V3 tuning seeds)
SEED0 <- 20261206
SEED_NULL <- SEED0 + 900000        # null-set tuning trials (as V2.3 tuning)
SEED_TC <- SEED0 + 8e6             # tuning random curves
SEED_RC <- SEED0 + 9e6             # reporting random curves
ICCS_V3 <- c(0.02, 0.10, round(TRUTH_FIT$glmm$icc, 3))
LIMITS_V3 <- c(0.05, 0.10, 0.20)
NULLSET_V3 <- c("BSc0", "BSc0n", "BSc0v")
START_COST <- sum(B_COST * c(3, 5))   # 3250

# ---------------------------------------------------------------- designs
# kind: final rule family for v3_select; runs: learning settings that change allocation (one engine run each);
# opts: learning options of the final rule that need no rerun; crange: range of the final cut-off c.
DES_V3 <- list(
  B1 = list(obj = "rule_B_fixed_v3", kind = "B1", runs = list(list(margin = 0)), opts = "-", crange = c(0, 0.30),
            main_only = TRUE, c_name = "margin on fitted p at the start package"),
  B2 = list(obj = "rule_B_factorial_v3", kind = "fit", runs = list(list(margin = 0)), opts = "-", crange = c(0, 0.30),
            main_only = FALSE, c_name = "final margin on fitted p"),
  B2m = list(obj = "rule_B_most_v3", kind = "fit", runs = lapply(c(0, 0.025, 0.05, 0.075, 0.10), function(m) list(margin = m)),
             opts = "-", crange = c(0, 0.30), main_only = FALSE, c_name = "final margin on fitted p (stage-1 margin is learning)"),
  B3 = list(obj = "rule_B_lago_v3", kind = "lago", runs = list(list(n_stages = 3, period = FALSE, rec_conf = 0.5, vcov = "model")),
            opts = c("model", "robust"), crange = c(0.5, 0.99999), main_only = FALSE, c_name = "rec_conf (Wald bound)"),
  `B3-2` = list(obj = "rule_B_lago2_v3", kind = "lago", runs = list(list(n_stages = 2, period = FALSE, rec_conf = 0.5, vcov = "model")),
                opts = c("model", "robust"), crange = c(0.5, 0.99999), main_only = FALSE, c_name = "rec_conf (Wald bound)"),
  B3t = list(obj = "rule_B_lago_t_v3", kind = "lago", runs = list(list(n_stages = 3, period = TRUE, rec_conf = 0.5, vcov = "model")),
             opts = c("model", "model_ref1", "robust", "robust_ref1"), crange = c(0.5, 0.99999), main_only = FALSE,
             c_name = "rec_conf (Wald bound)"),
  B5 = list(obj = "rule_B_rarlisted_v3", kind = "listed",
            runs = lapply(c(0.05, 0.10, 0.20, 0.30), function(g) list(gamma = g, rec_rule = "mean", rec_prob = NA_real_)),
            opts = "prob", crange = c(0.5, 0.99999), main_only = TRUE, c_name = "q in P(p >= goal | data) >= q (our gate)"),
  B5s = list(obj = "rule_B_rarlisted_start_v3", kind = "listed",
             runs = lapply(c(0.05, 0.10, 0.20, 0.30), function(g) list(gamma = g, rec_rule = "mean", rec_prob = NA_real_)),
             opts = "prob", crange = c(0.5, 0.99999), main_only = TRUE, c_name = "q in P(p >= goal | data) >= q (our gate)"),
 B2L = list(obj = "rule_B_factorial_lago_v4", kind = "lago", runs = list(list(n_stages = 3, period = FALSE, rec_conf = 0.5, vcov = "model")),
 opts = c("model", "robust"), crange = c(0.5, 0.99999), main_only = FALSE,
 c_name = "rec_conf (Wald bound; B2 allocation, LAGO final rule)"))
 MEET_V4 <- c(B1 = 0, B2 = 0, B2m = 1, B3 = 2, `B3-2` = 1, B3t = 2, B5 = 2, B5s = 2, B2L = 0)
lsets_v3 <- function(lab) { d <- DES_V3[[lab]]
  do.call(rbind, lapply(seq_along(d$runs), function(r) data.frame(run = r, opt = d$opts, id = sprintf("r%d_%s", r, d$opts),
                                                                  stringsAsFactors = FALSE))) }

# ---------------------------------------------------------------- cells
cell_id_v3 <- function(design, icc) sprintf("B_%s_icc%.3f%s", design, icc, if (is.null(MATCH_K)) "" else "m")
CELLS_V3 <- do.call(rbind, lapply(c("main", "large"), function(dn) data.frame(design = dn, icc = ICCS_V3,
                                                                                stringsAsFactors = FALSE)))
CELLS_V3$cell_id <- cell_id_v3(CELLS_V3$design, CELLS_V3$icc)
is_main_cell <- function(design, icc) design == "main" && abs(icc - 0.10) < 1e-9
designs_in_cell <- function(design, icc) {
  labs <- names(DES_V3)
  if (!is_main_cell(design, icc)) labs <- labs[!vapply(DES_V3[labs], `[[`, TRUE, "main_only")]
  labs
}
rep_scen_v3 <- function(design, icc) {
  s <- c("BS0", "BS1", "BS1o", "BS3", "BS5", "BS7", "BS8", "BS9")
  if (abs(icc - 0.10) < 1e-9) s <- c(s, "BS2", "BS6")
  if (is_main_cell(design, icc)) s <- c(s, "BS4")
  s
}
cfg_v3 <- function(design, tune) {
  cfg <- do.call(default_cfg_B_v2, DESIGNS_V2[[design]])
  cfg$alpha_1s <- ALPHA_V21[[design]]
  cfg$tune <- tune
  if (!is.null(tune$n_stages)) cfg$n_stages <- as.integer(tune$n_stages)
  cfg
}

# ---------------------------------------------------------------- truths
make_truth_v3 <- function(name, f1, f2, icc, pm = NULL, b0 = NULL, g = zero2, kind = "report", note = "", opt = NULL) {
  sd_u <- icc_to_sd(icc)
  if (is.null(pm)) pm <- make_pmarg(sd_u)
  if (is.null(b0)) b0 <- solve_b0(pm, P_CTL)
  tr <- list(name = name, b0 = b0, bz = BZ, f1 = f1, f2 = f2, g = g, drift_total = 0, icc = icc, sd_u = sd_u,
             z_bar = Z_BAR, z_pool = TRUTH_FIT$site_z, start = c(3, 5), fidelity = FALSE, stage1_frac = NA,
             p_ctl = P_CTL, p_goal = P_GOAL, note = note, kind = kind, pmarg = pm)
  tr$eta <- function(a1, a2, z, stage_frac = 0) b0 + f1(a1) + f2(a2) + g(a1, a2) + BZ * z
  tr$p_nominal <- function(x1, x2) pm(tr$eta(x1, x2, Z_BAR))
  tr$p_true <- tr$p_nominal
  if (!is.null(opt)) {        # curves: optimum already in the curve table
    tr$reachable <- opt$reachable; tr$opt <- c(opt$opt_x1, opt$opt_x2); tr$opt_cost <- opt$opt_cost
    return(tr)
  }
  add_optimum_v2(tr)
}
.PMC <- new.env()
pm_b0_v3 <- function(icc) {
  k <- sprintf("%.3f", icc)
  if (is.null(.PMC[[k]])) { pm <- make_pmarg(icc_to_sd(icc)); .PMC[[k]] <- list(pm = pm, b0 = solve_b0(pm, P_CTL)) }
  .PMC[[k]]
}
# C3: the scale k of the conditional effects at ICC icc_to so that the marginal (population-averaged) probability of
# an effect e at ICC icc_from equals that of k e at icc_to exactly at the goal p_goal (so the goal contour, the true
# cheapest package and the lower end of the correct window are the same as at icc_from for every linear-logit model).
match_k_v4 <- function(icc_from = 0.10, icc_to = ICCS_V3[3]) {
  A <- pm_b0_v3(icc_from); B <- pm_b0_v3(icc_to)
  eA <- uniroot(function(e) A$pm(A$b0 + e + BZ * Z_BAR) - P_GOAL, c(0, 10), tol = 1e-12)$root
  eB <- uniroot(function(e) B$pm(B$b0 + e + BZ * Z_BAR) - P_GOAL, c(0, 10), tol = 1e-12)$root
  eB / eA
}
set_match_v4 <- function(on = TRUE) { MATCH_K <<- if (on) match_k_v4() else NULL; invisible(MATCH_K) }
# C4: repetition r of the tuning with new seeds (null-set trials and tuning curves); r = 0 restores V3
set_rep_v4 <- function(r) {
  REP_V4 <<- as.integer(r)
  if (r == 0) { SEED_NULL <<- SEED0 + 900000; SEED_TC <<- SEED0 + 8e6 }
  else { SEED_NULL <<- SEED0 + 20e6 + 1e6 * r; SEED_TC <<- SEED0 + 20e6 + 1e6 * r + 500000 }
  invisible(r)
}
# matched scenario: the same truth with every conditional effect (components, interaction, drift) multiplied by k;
# birth volume (a center covariate, not an effect of the intervention) and the control rate are kept.
scale_truth_v4 <- function(tr, k, icc) {
  f1 <- tr$f1; f2 <- tr$f2; g <- tr$g
  make_truth_v2(tr$name, function(a) k * f1(a), function(a) k * f2(a), function(a1, a2) k * g(a1, a2),
                drift_total = k * tr$drift_total, icc = icc, start = tr$start, fidelity = tr$fidelity,
                stage1_frac = tr$stage1_frac, note = paste0(tr$note, sprintf(" [effects x %.5f]", k)), kind = tr$kind)
}
# all named truths of a cell: V2.3 scenarios + the two new tuning nulls
scen_v3 <- function(icc) {
  S <- scenarios_B_v2(icc = icc)
  # (the calibration nulls BSc0, BSc1, BSc2 are defined by their marginal maximum at the cell's ICC, which is the
  # same marginal maximum as at ICC 0.10, so they are not scaled; BSc0n and BSc0v below are made the same way)
  if (!is.null(MATCH_K)) for (nm in setdiff(names(S), c("BSc0", "BSc1", "BSc2"))) S[[nm]] <- scale_truth_v4(S[[nm]], MATCH_K, icc)
  q <- pm_b0_v3(icc); pm <- q$pm; b0 <- q$b0
  scale_to <- function(bl, bv, pmax) {
    tgt <- uniroot(function(e) pm(e) - pmax, c(-10, 10), tol = 1e-10)$root
    (tgt - b0 - BZ * Z_BAR) / (bl * 5 + bv * 40)
  }
  f <- scale_to(HALF[["launch"]], HALF[["visit"]], P_GOAL - 0.025)
  S$BSc0n <- make_truth_v3("BSc0n", lin(f * HALF[["launch"]]), lin(f * HALF[["visit"]]), icc, pm, b0, kind = "calibration",
                           note = sprintf("half-pilot shape x %.3f: max p = goal - 0.025 (near-miss null)", f))
  f2 <- scale_to(0.15, 0.05, P_GOAL - 0.05)
  S$BSc0v <- make_truth_v3("BSc0v", lin(f2 * 0.15), lin(f2 * 0.05), icc, pm, b0, kind = "calibration",
                           note = sprintf("BSc2 shape (coaching cost-efficient) x %.3f: max p = goal - 0.05", f2))
  S
}

# random curves: launch log OR per day U(0, pilot), coaching log OR per visit U(0, 0.06)
curve_pars_v3 <- function(use) {
  if (use == "tune") { set.seed(SEED_TC); n <- 20000 } else { set.seed(SEED_RC); n <- 5000 }
  P <- data.frame(i = seq_len(n), b1 = runif(n, 0, PILOT[["launch"]]), b2 = runif(n, 0, 0.06))
  if (!is.null(MATCH_K)) { P$b1_icc010 <- P$b1; P$b2_icc010 <- P$b2; P$b1 <- MATCH_K * P$b1; P$b2 <- MATCH_K * P$b2 }
  P
}
# curve table file: the V3 table is read when it exists (V3 seeds, unmatched); new tables are written under V4B
curve_file_v4 <- function(use, icc) {
  nm <- sprintf("curves_%s%s_icc%.3f%s.csv", use, if (use == "tune" && REP_V4 > 0) sprintf("_rep%d", REP_V4) else "", icc,
                if (is.null(MATCH_K)) "" else "m")
  f3 <- file.path(V3B, "out", nm)
  if (file.exists(f3)) f3 else file.path(V4B, "out", nm)
}
curve_table_v3 <- function(use, icc) {
  key <- sprintf("%s_%.3f_%s_%d", use, icc, if (is.null(MATCH_K)) "" else "m", if (use == "tune") REP_V4 else 0L)
  if (!is.null(.PMC[[key]])) return(.PMC[[key]])
  f <- curve_file_v4(use, icc)
  if (file.exists(f)) { P <- read.csv(f, stringsAsFactors = FALSE); .PMC[[key]] <- P; return(P) }
  if (startsWith(f, V3B)) stop("would write under V3: ", f)
  P <- curve_pars_v3(use); q <- pm_b0_v3(icc)
  P$p_max <- q$pm(q$b0 + P$b1 * 5 + P$b2 * 40 + BZ * Z_BAR)
  P$reachable <- P$p_max >= P_GOAL
  if (use == "tune") P <- P[P$reachable, ][1:1000, ]
  O <- t(vapply(seq_len(nrow(P)), function(k) {
    tr <- make_truth_v3("c", lin(P$b1[k]), lin(P$b2[k]), icc, q$pm, q$b0)
    c(tr$opt, tr$opt_cost, tr$p_start)
  }, numeric(4)))
  P$opt_x1 <- O[, 1]; P$opt_x2 <- O[, 2]; P$opt_cost <- O[, 3]; P$p_start <- O[, 4]
  P$stratum <- ifelse(!P$reachable, "null", ifelse(P$opt_cost < START_COST / 1.1, "below",
                      ifelse(P$opt_cost > START_COST * 1.1, "above", "at")))
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  write.csv(P, f, row.names = FALSE)
  .PMC[[key]] <- P
  P
}

# ---------------------------------------------------------------- one trial with statistics
.V3ENV <- new.env()
wrap_rule_v3 <- function(rule) {
  r0 <- rule$recommend; st <- rule$v3_stats
  rule$recommend <- function(obs, state, cfg) {
    out <- r0(obs, state, cfg)
    .V3ENV$st <- tryCatch(st(obs, state, cfg), error = function(e) structure(list(), err = conditionMessage(e)))
    out
  }
  rule
}
ROWCOLS_V3 <- c("seed", "rec1", "rec2", "p_ivc_1s", "n_meetings", "mean_cost_given", "n_packages", "t_decision")
run_trial_v3 <- function(rule, truth, cfg, seed) {
  .V3ENV$st <- NULL
  r <- run_trial_v2(rule, truth, cfg, seed)
  st <- .V3ENV$st
  if (is.null(st) || !is.null(attr(st, "err"))) stop("v3_stats failed: ", attr(st, "err"))
  list(row = unlist(r[ROWCOLS_V3]), info = if (is.null(r$rule_info)) NA_character_ else as.character(r$rule_info), st = st)
}

# job: list(cell design, icc, lab, run, truth (name or "TCURVE"/"RCURVE"), idx (seeds or curve indices), file)
run_job_v3 <- function(job) {
  if (file.exists(job$file)) return(list(file = job$file, skipped = TRUE))
  t0 <- proc.time()[["elapsed"]]
  d <- DES_V3[[job$lab]]
  rule <- wrap_rule_v3(get(d$obj, envir = globalenv()))
  cfg <- cfg_v3(job$design, d$runs[[job$run]])
  if (job$truth %in% c("TCURVE", "RCURVE")) {
    CT <- curve_table_v3(if (job$truth == "TCURVE") "tune" else "report", job$icc); q <- pm_b0_v3(job$icc)
    base <- if (job$truth == "TCURVE") SEED_TC else SEED_RC
    items <- lapply(job$idx, function(i) { k <- which(CT$i == i)
      list(tr = make_truth_v3("curve", lin(CT$b1[k]), lin(CT$b2[k]), job$icc, q$pm, q$b0, opt = CT[k, ]),
           seed = base + i, i = i) })
  } else {
    if (!exists(".SV3") || !identical(.SV3$icc, job$icc) || !identical(.SV3$k, MATCH_K)) .SV3 <<- list(icc = job$icc, k = MATCH_K, S = scen_v3(job$icc))
    tr <- .SV3$S[[job$truth]]
    base <- if (job$truth %in% NULLSET_V3) SEED_NULL else SEED0
    items <- lapply(job$idx, function(i) list(tr = tr, seed = base + i, i = i))
  }
  res <- lapply(items, function(it) tryCatch(run_trial_v3(rule, it$tr, cfg, it$seed),
                                             error = function(e) list(err = conditionMessage(e), seed = it$seed)))
  bad <- vapply(res, function(x) !is.null(x$err), TRUE)
  rows <- if (any(!bad)) as.data.frame(do.call(rbind, lapply(res[!bad], `[[`, "row"))) else NULL
  if (!is.null(rows)) { rows$i <- vapply(items[!bad], `[[`, 0, "i"); rows$info <- vapply(res[!bad], `[[`, "", "info") }
  out <- list(job = job[c("design", "icc", "lab", "run", "truth")], rows = rows, st = lapply(res[!bad], `[[`, "st"),
              errors = lapply(res[bad], function(x) x[c("seed", "err")]), n = length(items),
              elapsed = proc.time()[["elapsed"]] - t0)
  dir.create(dirname(job$file), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(job$file, ".tmp"); saveRDS(out, tmp); file.rename(tmp, job$file)
  list(file = job$file, skipped = FALSE, errors = sum(bad), elapsed = out$elapsed)
}

# ---------------------------------------------------------------- re-scoring
# selection matrix (n x 2) for a chunk's statistics at option opt and cut-off c
select_v3 <- function(kind, ST, opt, c) t(vapply(ST, function(st) v3_select(kind, st, opt, c, P_GOAL), c(0, 0)))
cstar_v3 <- function(kind, ST, opt) vapply(ST, function(st) v3_cstar(kind, st, opt, P_GOAL), 0)

# truth info for scoring: for a named truth p_true; for curves pm/b0 and the curve table
score_v3 <- function(sel, rows, truth_name, icc, design) {
  alpha <- ALPHA_V21[[design]]
  ok <- !is.na(sel[, 1])
  if (truth_name %in% c("TCURVE", "RCURVE")) {
    CT <- curve_table_v3(if (truth_name == "TCURVE") "tune" else "report", icc); q <- pm_b0_v3(icc)
    k <- match(rows$i, CT$i)
    pt <- ifelse(ok, q$pm(q$b0 + CT$b1[k] * sel[, 1] + CT$b2[k] * sel[, 2] + BZ * Z_BAR), NA_real_)
    reach <- CT$reachable[k]; oc <- CT$opt_cost[k]; strat <- CT$stratum[k]
  } else {
    if (!exists(".SV3") || !identical(.SV3$icc, icc) || !identical(.SV3$k, MATCH_K)) .SV3 <<- list(icc = icc, k = MATCH_K, S = scen_v3(icc))
    tr <- .SV3$S[[truth_name]]
    pt <- rep(NA_real_, nrow(sel)); if (any(ok)) pt[ok] <- tr$p_true(sel[ok, 1], sel[ok, 2])
    reach <- rep(tr$reachable, nrow(sel)); oc <- rep(tr$opt_cost, nrow(sel)); strat <- rep(NA_character_, nrow(sel))
  }
  cost <- as.vector(sel %*% B_COST)
  cr <- ifelse(ok & reach, cost / oc, NA_real_)
  g <- P_GOAL
  corr <- ok & reach & !is.na(pt) & pt >= g & pt <= g + 0.05 & !is.na(cr) & cr <= 1.10
  sig <- !is.na(rows$p_ivc_1s) & rows$p_ivc_1s < alpha
  pw <- ph3_power(pt, icc)
  outside <- ok & (sel[, 1] < B_LOWER[1] - 1e-9 | sel[, 1] > B_UPPER[1] + 1e-9 | sel[, 2] < B_LOWER[2] - 1e-9 |
                   sel[, 2] > B_UPPER[2] + 1e-9)
  data.frame(seed = rows$seed, i = rows$i, reachable = reach, stratum = strat, sel_any = ok, sel_none = !ok,
             sel_correct = corr, sel_costly = ok & !is.na(pt) & pt >= g & !corr, sel_short = ok & !is.na(pt) & pt < g,
             false_sel = ok & !reach, conf_go = ok & sig, conf_go_correct = ok & sig & corr,
             conf_false_go = ok & sig & !reach, test_sig = sig, ph3 = ifelse(ok, pw, 0), ph3_given_sel = ifelse(ok, pw, NA),
             cost_ratio_sel = cr, p_true_sel = pt, mean_cost_given = rows$mean_cost_given, n_packages = rows$n_packages,
             n_meetings = rows$n_meetings, t_decision = rows$t_decision, net_fired = outside)
}

# read all chunk files of one (phase, cell, lab, run, truth); returns rows and stats in seed order
read_runs_v3 <- function(dir, lab, run, truth) {
  ff <- list.files(dir, pattern = sprintf("^%s_r%d_%s_c[0-9]+\\.rds$", gsub("-", "m", lab), run, truth), full.names = TRUE)
  if (!length(ff)) return(NULL)
  X <- lapply(ff, readRDS)
  rows <- do.call(rbind, lapply(X, `[[`, "rows")); st <- do.call(c, lapply(X, `[[`, "st"))
  o <- order(rows$seed)
  list(rows = rows[o, , drop = FALSE], st = st[o], errors = sum(vapply(X, function(x) length(x$errors), 0)),
       n = sum(vapply(X, `[[`, 0, "n")), elapsed = sum(vapply(X, `[[`, 0, "elapsed")), files = length(ff))
}
job_file_v3 <- function(dir, lab, run, truth, chunk) file.path(dir, sprintf("%s_r%d_%s_c%03d.rds", gsub("-", "m", lab), run, truth, chunk))
chunk_jobs_v3 <- function(dir, design, icc, lab, run, truth, idx, size = 250) {
  sp <- split(idx, ceiling(seq_along(idx) / size))
  lapply(seq_along(sp), function(k) list(design = design, icc = icc, lab = lab, run = run, truth = truth, idx = sp[[k]],
                                         file = job_file_v3(dir, lab, run, truth, k)))
}

# bisection for the cut-off: smallest c in crange with max false selection over the null set <= lim.
# cs: list over null truths of vectors c* (selection iff c <= c*)
bisect_c_v3 <- function(cs, lim, crange, iters = 60) {
  fs <- function(c) max(vapply(cs, function(v) mean(v >= c), 0))
  lo <- crange[1]; hi <- crange[2]
  if (fs(lo) <= lim) return(list(c = lo, fsel = fs(lo), met = TRUE))
  if (fs(hi) > lim) return(list(c = hi, fsel = fs(hi), met = FALSE))
  for (k in seq_len(iters)) { m <- (lo + hi) / 2; if (fs(m) <= lim) hi <- m else lo <- m }
  list(c = hi, fsel = fs(hi), met = TRUE)
}
