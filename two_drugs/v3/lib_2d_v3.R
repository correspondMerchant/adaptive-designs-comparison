## lib_2d_v3.R -- shared code of the two-drug V3 set.
## Sources the V2.3 two-drug helpers (engine/drugs/lib_2d_v2_3.R), then the V3 engine (engine_2d_v3.R: the fixed V2.3 engine
## plus the re-scoring attributes) and the V3 truths (truth_2d_v3.R).
##
## Designs, learning settings, analysis variants and the final selection cut-off c (direction: larger c = fewer
## selections), SPEC2D below:
##   factorial (3 x 3) / factorial5 (5 x 5): 1 learning setting (fixed equal allocation); variants = margin m in
##     {0, 0.05, 0.10} (fitted response >= 0.50 + m); c = rec_q, the Wald probability P(response >= 0.50) of the
##     end-of-trial logistic fit (cheapest open eligible pair with fitted >= 0.50 + m and q >= c). V2.3: m 0 / 0.10, c 0.8.
##   stagewise (LAGO's rule on patients): 8 learning settings = n_stages {3, 2} x spread {1, 0} x stage-1 spread
##     {none, corners}; c = rec_conf (eta_hat - qnorm(c) se >= logit 0.50, cheapest candidate). V2.3: 2 stages,
##     spread 0, corners, c 0.7. (The V2.3 setting use_placebo = FALSE is not a learning setting: the two-drug object
##     ignores it, V2.1.)
##   ewoc2 (Jimenez and Tighiouart): 2 learning settings (paper; n1 0.25 = the V2.3 choice). The other five V2.3
##     learning settings (alpha_text, floor rounding, n1 0.75, stop rules, start at the planned pair.ew_learn) were
##     dropped by the budget rule of COMMON.md step 4 (ewoc2 is the slowest design); variants = statistic {plug-in,
##     posterior mean, P(resp >= 0.50)} x pick {cheapest, most patients}; c = margin (statistic >= 0.50 + c) for
##     plug-in / mean, posterior probability (P >= c) for prob; pairs must also have plug-in P(DLT) <= 0.30.
##     V2.3: n1 0.25, plug-in, cheapest, c 0.
##   cei (Willard et al.): 6 learning settings (rho 0.5 / 0.25 / 1; constant prior mean; gamma 0.7 / 0.9);
##     variants = psafe level {0.7, 0.8, 0.9, 0.95}; c = margin (posterior mean response >= 0.50 + c). V2.3: rho 0.5,
##     linear, gamma 0.8, psafe 0.8, c 0.05.
## Seeds (as the one-drug V3 set): tuning nulls BASE + 3e6 + r (the V2.3 calibration seeds); tuning surfaces trial
##   seed BASE + 7.5e6 + k, surface random_truth2(BASE_RC + k + 8e6); reporting scenarios BASE + r (the V2.3
##   seeds); reporting surfaces trial seed BASE + 5e6 + k, surface random_truth2(BASE_RC + k + 9e6), BASE 20261206,
##   BASE_RC = BASE + 5e6. Every design gets the same seeds (paired).
source("engine/drugs/lib_2d_v2_3.R")
TD3 <- "two_drugs/v3"
RULES3_DIR <- "designs/v3"
ENGINE_2D_V3 <- file.path(TD3, "engine_2d_v3.R")
source(ENGINE_2D_V3)
source(file.path(TD3, "truth_2d_v3.R"))
OUT3 <- file.path(TD3, "out")

BASE3 <- 20261206L
BASE3_NULL <- BASE3 + 3000000L
BASE3_TR <- BASE3 + 7500000L
BASE3_RC <- BASE3 + 5000000L
LIM_UNSAFE3 <- 0.20
GOAL3 <- 0.50

.ew_def <- list(label = "paper", alpha_text = FALSE, rounding = "nearest", n1_frac = 0.5, rec_stat = "plugin",
                rec_pick = "cheapest", rec_min_n = 0, stop_rules = FALSE, start = "lowest", use_placebo = TRUE)
.ew_learn <- list(paper = .ew_def,
                  alpha_text = modifyList(.ew_def, list(label = "alpha_text", alpha_text = TRUE)),
                  floor = modifyList(.ew_def, list(label = "floor", rounding = "floor")),
                  n1_0.25 = modifyList(.ew_def, list(label = "n1_0.25", n1_frac = 0.25)),
                  n1_0.75 = modifyList(.ew_def, list(label = "n1_0.75", n1_frac = 0.75)),
                  stop_rules = modifyList(.ew_def, list(label = "stop_rules", stop_rules = TRUE)),
                  start_cfg = modifyList(.ew_def, list(label = "start_cfg", start = "cfg")))
.cei_def <- list(cei_rho = 0.5, cei_psafe = 0.8, cei_mean = "linear", cei_gamma = 0.8, cei_margin = 0.05)
.cei_learn <- list(rho0.5 = .cei_def, rho0.25 = modifyList(.cei_def, list(cei_rho = 0.25)),
                   rho1 = modifyList(.cei_def, list(cei_rho = 1)),
                   constant = modifyList(.cei_def, list(cei_mean = "constant")),
                   gamma0.7 = modifyList(.cei_def, list(cei_gamma = 0.7)),
                   gamma0.9 = modifyList(.cei_def, list(cei_gamma = 0.9)))
.sw_learn <- local({
  g <- list(); nm <- character(0)
  for (s1 in c("none", "corners")) for (ns in c(3, 2)) for (sp in c(1, 0)) {
    x <- list(n_stages = ns, spread = sp, rec_conf = 0.5, use_placebo = TRUE)
    if (s1 == "corners") x$spread1 <- "corners"
    g[[length(g) + 1]] <- x; nm <- c(nm, sprintf("st%d_sp%d%s", ns, sp, if (s1 == "corners") "_corners" else ""))
  }
  names(g) <- nm; g
})
.fac_learn <- list(fixed = list(n_stages = 1, rec_m = 0, rec_q = 0.8))
.ew_var <- expand.grid(stat = c("plugin", "mean", "prob"), pick = c("cheapest", "most_n"), stringsAsFactors = FALSE)

SPEC2D <- list(
  factorial = list(file = "factorial_2d_v3.R", obj = "rule_A2_factorial_v3", grid = 3, learn = .fac_learn,
                   variants = c("m0", "m0.05", "m0.10"), vpar = c(0, 0.05, 0.10),
                   c_name = "rec_q: Wald P(response >= 0.50) >= c at the cheapest open eligible pair with fitted response >= 0.50 + m",
                   c_range = c(0.5, 0.9999), v23 = list(learn = 1, variant = 1, c = 0.8),
                   paper = list(learn = 1, variant = 1, c = 0.5), fixed = TRUE),
  factorial5 = list(file = "factorial_2d_v3.R", obj = "rule_A2_factorial_v3", grid = 5, learn = .fac_learn,
                    variants = c("m0", "m0.05", "m0.10"), vpar = c(0, 0.05, 0.10),
                    c_name = "rec_q (as factorial)", c_range = c(0.5, 0.9999), v23 = list(learn = 1, variant = 3, c = 0.8),
                    paper = list(learn = 1, variant = 1, c = 0.5), fixed = TRUE),
  stagewise = list(file = "stagewise_2d_v3.R", obj = "rule_A2_stagewise_v3", grid = 5, learn = .sw_learn,
                   variants = "wald", vpar = NA,
                   c_name = "rec_conf: eta_hat - qnorm(c) se >= logit 0.50 at the cheapest open eligible pair",
                   c_range = c(0.2, 0.9999), v23 = list(learn = 8, variant = 1, c = 0.7),
                   paper = list(learn = 1, variant = 1, c = 0.5), fixed = FALSE),
  ewoc2 = list(file = "ewoc2_2d_v3.R", obj = "rule_A2_ewoc2_v3", grid = 5, learn = .ew_learn[c("paper", "n1_0.25")],
               variants = paste(.ew_var$stat, .ew_var$pick, sep = "_"), vpar = NA,
               c_name = "plug-in / mean: statistic >= 0.50 + c (margin); prob: P(resp >= 0.50 | data) >= c",
               c_range = list(plugin = c(-0.10, 0.30), mean = c(-0.10, 0.30), prob = c(0.2, 0.9999)),
               v23 = list(learn = 2, variant = 1, c = 0), paper = list(learn = 1, variant = 1, c = 0), fixed = FALSE),
  cei = list(file = "cei_2d_v3.R", obj = "rule_A2_cei_v3", grid = 5, learn = .cei_learn,
             variants = c("psafe0.7", "psafe0.8", "psafe0.9", "psafe0.95"), vpar = c(0.7, 0.8, 0.9, 0.95),
             c_name = "margin: posterior mean response >= 0.50 + c among open eligible pairs with P(safe) >= psafe",
             c_range = c(-0.10, 0.30), v23 = list(learn = 1, variant = 2, c = 0.05),
             paper = list(learn = 1, variant = 2, c = 0), fixed = FALSE))
RULES2D3 <- names(SPEC2D)
LEVROWS2D3 <- c("cls", "p3", "elig", "open", "z", "unsafe")
STCOLS2D3 <- list(factorial = c("p", "q"), factorial5 = c("p", "q"), stagewise = c("eta", "se"),
                  ewoc2 = c("plugin", "mean", "prob", "pt", "n_at"), cei = c("resp", "psafe"))
c_range2d <- function(rn, v) {
  r <- SPEC2D[[rn]]$c_range
  if (is.list(r)) r[[.ew_var$stat[v]]] else r
}

load_rule2d3 <- function(rn) {
  sp <- SPEC2D[[rn]]
  e <- new.env(parent = globalenv())
  e$source <- function(file, ...) sys.source(file, envir = e)
  sys.source(file.path(RULES3_DIR, sp$file), envir = e)
  r <- get(sp$obj, envir = e); r$key <- rn; r$file <- file.path(RULES3_DIR, sp$file); r$env <- e
  r
}
## the rule object with a learning setting applied (stagewise needs its defaults rebuilt)
rule_for2d3 <- function(rule, rn, tune) {
  if (rn == "stagewise") return(rule$make(modifyList(rule$defaults, tune)))
  rule
}
## the tune passed to the engine for (learning setting, variant, c): recommend constants set to the variant and c where
## the rule has them, so the engine's own selection equals the re-scored one (ewoc2: only c = 0 / 0.5 coincide)
tune_for2d3 <- function(rn, learn, v = 1, c = NULL) {
  sp <- SPEC2D[[rn]]; t <- sp$learn[[learn]]
  if (rn %in% c("factorial", "factorial5")) { t$rec_m <- sp$vpar[v]; if (!is.null(c)) t$rec_q <- c }
  if (rn == "stagewise" && !is.null(c)) t$rec_conf <- c
  if (rn == "cei") { t$cei_psafe <- sp$vpar[v]; if (!is.null(c)) t$cei_margin <- c }
  if (rn == "ewoc2") { t$rec_stat <- .ew_var$stat[v]; t$rec_pick <- .ew_var$pick[v] }
  t
}

cfg2d3 <- function(rn, N, ratio = 0.25, policy = "continue") {
  cfg <- default_cfg_A2(N = as.integer(N), ratio = ratio, policy = policy, two = TRUE, grid = SPEC2D[[rn]]$grid)
  cfg$elig_min <- 3L
  cfg
}

## ------------------------------------------------------------------ re-scoring
## A trial's statistics: st (levels x k, from rec$v3stat) and lv (5 x levels: cls, p3, elig, open, z).
## Candidate pairs are always open and eligible; order = the rule's own cost order, with the rule's own arithmetic
## (factorial and stagewise sort unrounded sums, so 0.4 + 0.8 sorts after 0.6 + 0.6; cei and ewoc2 round to 9 digits).
.ord2 <- function(L, rn) switch(rn,
  stagewise = order(rowSums(L), -L[, 1]),
  factorial = , factorial5 = order(rowSums(L), abs(L[, 1] - L[, 2]), L[, 1]),
  order(round(L[, 1] + L[, 2], 9), round(abs(L[, 1] - L[, 2]), 9), L[, 1]))
## selection (index of the pair) at variant v and cut-off c, NA = none
select2d3 <- function(rn, st, lv, L, v, c) {
  if (is.null(st) || all(is.na(st))) return(NA_integer_)
  o <- .ord2(L, rn); ok0 <- lv["elig", ] == 1 & lv["open", ] == 1
  sp <- SPEC2D[[rn]]
  ok <- switch(rn,
    factorial = , factorial5 = ok0 & !is.na(st[, "p"]) & st[, "p"] >= GOAL3 + sp$vpar[v] - 1e-12 &
      !is.na(st[, "q"]) & st[, "q"] >= c - 1e-12,
    stagewise = ok0 & !is.na(st[, "eta"]) & !is.na(st[, "se"]) &
      st[, "eta"] - qnorm(c) * st[, "se"] >= qlogis(GOAL3) - 1e-12,
    cei = ok0 & !is.na(st[, "resp"]) & st[, "resp"] >= GOAL3 + c & st[, "psafe"] >= sp$vpar[v],
    ewoc2 = {
      s <- .ew_var$stat[v]; cut <- if (s == "prob") c else GOAL3 + c
      ok0 & !is.na(st[, s]) & st[, s] >= cut - 1e-12 & st[, "pt"] <= 0.30
    }, stop("select2d3: unknown rule ", rn))
  oo <- o[ok[o]]
  if (!length(oo)) return(NA_integer_)
  if (rn == "ewoc2" && .ew_var$pick[v] == "most_n") return(oo[which.max(st[oo, "n_at"])])
  oo[1]
}
## per trial, the largest c at which the trial still selects (selection iff c <= thr): for the null-set curves
thr2d3 <- function(rn, st, lv, v) {
  if (is.null(st) || all(is.na(st))) return(-Inf)
  ok0 <- lv["elig", ] == 1 & lv["open", ] == 1; sp <- SPEC2D[[rn]]
  s <- switch(rn,
    factorial = , factorial5 = ifelse(ok0 & !is.na(st[, "p"]) & st[, "p"] >= GOAL3 + sp$vpar[v] - 1e-12, st[, "q"] + 1e-12, NA),
    stagewise = { z <- st[, "eta"] - qlogis(GOAL3) + 1e-12
      ifelse(ok0 & !is.na(z) & !is.na(st[, "se"]), ifelse(st[, "se"] > 0, pnorm(z / st[, "se"]), ifelse(z >= 0, 1, 0)), NA) },
    cei = ifelse(ok0 & st[, "psafe"] >= sp$vpar[v], st[, "resp"] - GOAL3, NA),
    ewoc2 = { s <- .ew_var$stat[v]
      ifelse(ok0 & st[, "pt"] <= 0.30, if (s == "prob") st[, s] + 1e-12 else st[, s] - GOAL3 + 1e-12, NA) })
  s <- s[!is.na(s)]; if (length(s)) max(s) else -Inf
}
## smallest c in the range with max false selection over the null groups <= lim, by bisection on the thresholds
## (thr: list of numeric vectors, one per null group). Returns c and the achieved max false selection.
bisect_c2d3 <- function(thr, lim, rng) {
  F <- function(c) max(vapply(thr, function(t) mean(t >= c), 1))
  lo <- rng[1]; hi <- rng[2]
  if (F(lo) <= lim + 1e-12) return(list(c = lo, maxF = F(lo), at = "lower end"))
  if (F(hi) > lim + 1e-12) return(list(c = hi, maxF = F(hi), at = "upper end, limit not reached"))
  for (it in 1:80) { mid <- (lo + hi) / 2; if (F(mid) <= lim + 1e-12) hi <- mid else lo <- mid }
  list(c = hi, maxF = F(hi), at = "bisection")
}

## ------------------------------------------------------------------ cells, groups, jobs
cells2d3 <- function() {
  d <- expand.grid(lim = c(0.10, 0.05, 0.20), N = c(100L, 200L))
  d$cell_id <- sprintf("T%d_%s", d$N, sub("\\.", "", sprintf("%.2f", d$lim)))
  d$ratio <- 0.25; d$policy <- "continue"; d$tox_ratio <- 1; d$nlev <- 25L
  d$what <- ifelse(d$lim == 0.10, "two drugs", "two drugs, other limit")
  d[, c("cell_id", "N", "ratio", "policy", "lim", "tox_ratio", "nlev", "what")]
}
TUNE_GROUPS2D3 <- c(SETA3_NULLSET_2D, "TR2")
REP_GROUPS2D3 <- c("RC2", SETA3_REPORT_2D)
CHUNK2D3 <- 500L
tune_R2d3 <- function(g) 1000L
rep_R2d3 <- function(g) if (g == "RC2") 5000L else 2000L
tune_surfaces_cached <- function() {
  f <- file.path(OUT3, "tune_surfaces.rds")
  if (file.exists(f)) return(readRDS(f))
  ks <- tuning_surfaces_2d(1000L)
  dir.create(OUT3, showWarnings = FALSE, recursive = TRUE); saveRDS(ks, f); ks
}
## seeds and truth of a group: C0_2d, C0s_2d (tuning nulls), TR2 (tuning surfaces), S*_2d, T7-T10, RC2 (reporting
## surfaces); idx = which replicates (chunk)
group2d3 <- function(g, idx) {
  if (g %in% SETA3_NULLSET_2D) { tr <- get_truth_2d_v3(g); return(list(seeds = BASE3_NULL + idx, truth = function(s) tr)) }
  if (g == "TR2") { ks <- tune_surfaces_cached()[idx]
    return(list(seeds = BASE3_TR + ks, curve = ks, truth = function(s) random_truth2(s - BASE3_TR + BASE_RC3_2D + 8e6))) }
  if (g == "RC2") return(list(seeds = BASE3_RC + idx, curve = idx, truth = function(s) random_truth2(s - BASE3_RC + BASE_RC3_2D + 9e6)))
  tr <- get_truth_2d_v3(g); list(seeds = BASE3 + idx, truth = function(s) tr)
}
job_file2d3 <- function(phase, N, rn, learn, g, chunk) file.path(OUT3, phase, sprintf("N%d", as.integer(N)),
  sprintf("%s_L%d_%s_c%02d.rds", rn, as.integer(learn), g, as.integer(chunk)))

SCAL2D3 <- c("seed", "goal_i", "rec_i", "sel", "sel_correct", "false_sel", "share_unsafe", "duration", "n_meetings",
             "mean_resp", "n_enrolled", "stopped", "n_clamped", "net_fired", "n_eligible", "t_rule")
## one job: list(phase, rule, learn, group, chunk, R, N, out); returns invisibly. The tune passed to the engine is the
## learning setting with the V2.3 analysis variant and, for the V2.3 learning setting, the V2.3 cut-off (the engine's
## own selection is then the V2.3 rule; the V3 selection is always re-scored from the saved statistics).
run_job2d3 <- function(job, rule = NULL) {
  if (file.exists(job$out)) return(invisible("exists"))
  rn <- job$rule; sp <- SPEC2D[[rn]]; learn <- as.integer(job$learn)
  rule <- rule %||% load_rule2d3(rn)
  tune <- tune_for2d3(rn, learn, sp$v23$variant, if (learn == sp$v23$learn) sp$v23$c else NULL)
  rule <- rule_for2d3(rule, rn, tune)
  cfg <- cfg2d3(rn, job$N); cfg$tune <- tune
  idx <- (as.integer(job$chunk) - 1L) * CHUNK2D3 + seq_len(min(CHUNK2D3, as.integer(job$R) - (as.integer(job$chunk) - 1L) * CHUNK2D3))
  gr <- group2d3(job$group, idx)
  L5 <- levels2_grid(5); Lr <- cfg$levels2
  info5 <- function(tr) truth_info(tr, L5, cfg$p_goal, cfg$tox_limit, cfg$rel_delta, cfg$window)
  n <- length(gr$seeds); nL <- nrow(Lr)
  k <- length(STCOLS2D3[[rn]])
  st <- array(NA_real_, c(n, nL, k)); lv <- array(NA_real_, c(n, length(LEVROWS2D3), nL))
  sc <- matrix(NA_real_, n, length(SCAL2D3) + 1L, dimnames = list(NULL, c(SCAL2D3, "goal5_i"))); errs <- character(0)
  fixed_tr <- if (is.null(gr$curve)) gr$truth(gr$seeds[1]) else NULL
  fixed_info <- if (!is.null(fixed_tr)) truth_info(fixed_tr, Lr, cfg$p_goal, cfg$tox_limit, cfg$rel_delta, cfg$window) else NULL
  fixed_g5 <- if (!is.null(fixed_tr)) info5(fixed_tr)$goal_i else NA
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) {
    s <- gr$seeds[i]; tr <- if (is.null(fixed_tr)) gr$truth(s) else fixed_tr
    r <- tryCatch(run_trial_v2(rule, tr, cfg, s, info = fixed_info), error = function(e) conditionMessage(e))
    if (is.character(r)) { errs <- c(errs, sprintf("seed %d: %s", s, r)); next }
    a <- attr(r, "v3stat"); b <- attr(r, "v3lev")
    if (is.null(a) || is.null(b)) { errs <- c(errs, sprintf("seed %d: no v3stat", s)); next }
    st[i, , ] <- a; lv[i, , ] <- b
    sc[i, SCAL2D3] <- vapply(SCAL2D3, function(q) as.numeric(r[[q]]), 1)
    sc[i, "goal5_i"] <- if (is.null(fixed_tr)) info5(tr)$goal_i else fixed_g5
  }
  el <- proc.time()[["elapsed"]] - t0
  dimnames(lv) <- list(NULL, LEVROWS2D3, NULL)
  dimnames(st) <- list(NULL, NULL, STCOLS2D3[[rn]])
  res <- list(job = job, tune = tune, levels = Lr, curve = gr$curve, st = st, lev = lv, scal = sc, errors = errs,
              elapsed = el, ms_per_trial = 1000 * el / n, date = format(Sys.time()),
              engine_sha256 = sha256_v2(ENGINE_2D_V3), rule_sha256 = sha256_v2(file.path(RULES3_DIR, sp$file)),
              truth_sha256 = sha256_v2(file.path(TD3, "truth_2d_v3.R")))
  dir.create(dirname(job$out), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(job$out, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, job$out)
  invisible(res)
}

## score the trials of one job file (or a combined list) at (variant v, cut-off c): per-trial data frame
score2d3 <- function(res, v, c) {
  rn <- res$job$rule; n <- dim(res$st)[1]; Lr <- res$levels
  cn <- dimnames(res$st)[[3]]
  j <- vapply(seq_len(n), function(i) {
    if (is.na(res$scal[i, "seed"])) return(NA_integer_)
    st <- matrix(res$st[i, , ], ncol = length(cn), dimnames = list(NULL, cn))
    lv <- matrix(res$lev[i, , ], nrow = length(LEVROWS2D3), dimnames = list(LEVROWS2D3, NULL))
    select2d3(rn, st, lv, Lr, v, c) }, 1L)
  at <- function(row) vapply(seq_len(n), function(i) if (is.na(j[i])) NA_real_ else res$lev[i, row, j[i]], 1)
  cls <- at(1); p3 <- at(2); el <- at(3); z <- at(5); un <- at(6)
  sel <- !is.na(j)
  goal <- !is.na(res$scal[, "goal_i"]); goal5 <- !is.na(res$scal[, "goal5_i"])
  data.frame(seed = res$scal[, "seed"], ok = !is.na(res$scal[, "seed"]), sel = sel, goal = goal, goal5 = goal5,
             correct_sel = sel & !is.na(cls) & cls == 1, low = sel & !is.na(cls) & cls == 0,
             high = sel & !is.na(cls) & cls == 2, sel_unsafe = sel & !is.na(un) & un == 1, false_sel = sel & !goal,
             correct = ifelse(goal, sel & !is.na(cls) & cls == 1, !sel),
             p3 = ifelse(sel, p3, 0), cgo = sel & !is.na(z) & z > qnorm(0.975),
             net = sel & !is.na(el) & el != 1, sel_level = j,
             share_unsafe = res$scal[, "share_unsafe"], duration = res$scal[, "duration"],
             n_meetings = res$scal[, "n_meetings"], mean_resp = res$scal[, "mean_resp"],
             net_engine = res$scal[, "net_fired"], goal5_i = res$scal[, "goal5_i"])
}
## combine the chunk files of one (phase, N, rule, learn, group)
combine2d3 <- function(files) {
  rs <- lapply(files, readRDS)
  out <- rs[[1]]
  out$st <- do.call(abind_first, lapply(rs, `[[`, "st")); out$lev <- do.call(abind_first, lapply(rs, `[[`, "lev"))
  out$scal <- do.call(rbind, lapply(rs, `[[`, "scal")); out$errors <- unlist(lapply(rs, `[[`, "errors"))
  out$curve <- unlist(lapply(rs, `[[`, "curve")); out$elapsed <- sum(vapply(rs, `[[`, 1, "elapsed"))
  out
}
abind_first <- function(...) {
  a <- list(...); d <- dim(a[[1]]); n <- vapply(a, function(x) dim(x)[1], 1L)
  out <- array(NA_real_, c(sum(n), d[-1]), dimnames = c(list(NULL), dimnames(a[[1]])[-1]))
  k <- 0L
  for (x in a) { m <- dim(x)[1]; out[k + seq_len(m), , ] <- x; k <- k + m }
  out
}
