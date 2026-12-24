## Shared helpers of the two-drug table under (sourced by calibrate_2d_v2_1.R, run_2d_v2_1.R,
## report_2d_v2_1.R). Reuses the Set A V2 engine (engine_v2.R) and loader (lib_v2.R) unchanged.
##
## Rules: ewoc2 (rule_A2_ewoc2, designs/base/ewoc2_v2.R), cei (rule_A2_cei, designs/base/cei_v2.R),
##   factorial (rule_A2_factorial, engine/drugs/rules_fixed_v2.R) on the fixed 3x3 grid {0.2, 0.6, 1.0}^2, stagewise
##   (rule_A2_stagewise, designs/base/lago_v2.R). ewoc2, cei and stagewise use the 5x5 grid {0.2..., 1.0}^2.
##   "factorial5" (the same fixed factorial on the 5x5 grid) is a supplementary row only.
## Trial settings: N 100, delay ratio 0.25, policy continue, placebo every 5th patient, 10% dropout (engine_v2.R).
##
## Scoring, computed from the engine row:
##   sel the rule's recommend gives a pair that is open at the end (rec_na = FALSE, rec_closed = FALSE).
##   sel_correct  sel and the true response at the pair is in [p_goal, p_goal + 0.10] = [0.50, 0.60] and the pair is
##                safe (true p_tox <= 0.30).
##   sel_low      sel, safe, true response < 0.50.   sel_high  sel and (true response > 0.60 or unsafe).
##   sel_unsafe   sel of an unsafe pair.   no_sel = !sel.
##   false_sel    sel in a scenario where no safe pair of the grid reaches 0.50 (S0_2d, S6_2d, C0_2d).
##   p3_sel       P(phase III success) at the selected pair (300 per arm, one-sided 0.025, true rates vs true
##                placebo; 0 without a selection).
##   Secondary: cgo = confirmed go (selection AND chosen pair vs concurrent placebo, pooled z, one-sided 0.025);
##   cgo_correct = cgo and the pair is correct; false_cgo = cgo in a no-goal scenario; p3_cgo (0 without cgo).
##   share_unsafe = mean share of rule (non-placebo) patients on unsafe pairs.
`%||%` <- function(a, b) if (is.null(a)) b else a
source("engine/drugs/lib_v2.R")
source(file.path(SETA_V2, "truth2d_calib_v2_1.R"))
OUT2D <- file.path(SETA_V2, "out2d_v2_1")
dir.create(OUT2D, showWarnings = FALSE, recursive = TRUE)

RULE2D_FILES <- c(file.path(SETA_V2, "rules_fixed_v2.R"), file.path(RULES_V2, "ewoc2_v2.R"),
                  file.path(RULES_V2, "cei_v2.R"), file.path(RULES_V2, "lago_v2.R"))
## key -> (object name, grid)
RULE2D_MAP <- list(ewoc2 = list(obj = "rule_A2_ewoc2", grid = 5), cei = list(obj = "rule_A2_cei", grid = 5),
                   factorial = list(obj = "rule_A2_factorial", grid = 3),
                   stagewise = list(obj = "rule_A2_stagewise", grid = 5),
                   factorial5 = list(obj = "rule_A2_factorial", grid = 5))

load_rule_2d <- function(key) {
  m <- RULE2D_MAP[[key]]; if (is.null(m)) stop("unknown rule key ", key)
  rs <- load_rules_v2(RULE2D_FILES, two = TRUE)
  hit <- which(vapply(rs, function(r) identical(r$object, m$obj), TRUE))
  if (!length(hit)) stop("object ", m$obj, " not found")
  r <- rs[[hit[1]]]; r$file <- attr(rs, "file")[[names(rs)[hit[1]]]]; r$key <- key
  r
}

cfg_2d <- function(key, tune) {
  cfg <- default_cfg_A2(N = 100, ratio = 0.25, policy = "continue", two = TRUE, grid = RULE2D_MAP[[key]]$grid)
  cfg$tune <- tune
  cfg
}

## R trials on `cores` processes; seeds split into chunks (load balance for slow rules)
run_cell_2d <- function(rule, tr, cfg, seeds, cores = 1) {
  info <- truth_info(tr, cfg$levels2, cfg$p_goal, cfg$tox_limit, cfg$rel_delta, cfg$window)
  one <- function(s) tryCatch(run_trial_v2(rule, tr, cfg, s, info = info),
                              error = function(e) data.frame(seed = s, error = conditionMessage(e)))
  nch <- min(length(seeds), max(1L, 4L * cores))
  ch <- split(seeds, cut(seq_along(seeds), nch, labels = FALSE))
  f <- function(v) lapply(v, one)
  lst <- if (cores > 1) unlist(parallel::mclapply(ch, f, mc.cores = cores, mc.preschedule = FALSE), recursive = FALSE)
         else unlist(lapply(ch, f), recursive = FALSE)
  err <- vapply(lst, function(x) !is.data.frame(x) || "error" %in% names(x), TRUE)
  ok <- lst[!err]
  cols <- Reduce(union, lapply(ok, names))
  ok <- lapply(ok, function(d) { for (cc in setdiff(cols, names(d))) d[[cc]] <- NA; d[cols] })
  res <- if (length(ok)) do.call(rbind, ok) else NULL
  if (!is.null(res)) res <- score_2d(res, tr, cfg)
  list(res = res, errors = if (any(err)) do.call(rbind, lapply(lst[err], function(x)
    if (is.data.frame(x)) x[, intersect(c("seed", "error"), names(x)), drop = FALSE] else
      data.frame(seed = NA, error = as.character(x)))) else NULL)
}

## The engine (engine_v2.R) already scores selection (sel, sel_correct, sel_low, sel_high,
## sel_none, sel_unsafe, false_sel, p3 = P(phase III) at the selection, 0 without) and confirmed go (cgo,
## cgo_correct, false_cgo, p3_cgo). score_2d checks those columns against the definitions above and stops on any
## mismatch (guards against an engine change during the runs).
score_2d <- function(res, tr, cfg) {
  need <- c("sel", "sel_correct", "sel_low", "sel_high", "sel_none", "sel_unsafe", "false_sel", "p3", "cgo",
            "cgo_correct", "false_cgo", "p3_cgo")
  miss <- setdiff(need, names(res)); if (length(miss)) stop("engine lacks columns: ", paste(miss, collapse = ","))
  sel <- !res$rec_na & !res$rec_closed
  p <- res$p_rec_true; t <- res$t_rec_true
  uns <- sel & !is.na(t) & t > cfg$tox_limit + 1e-12
  g <- cfg$p_goal; w <- cfg$window
  corr <- sel & !uns & !is.na(p) & p >= g - SETA2_TOL & p <= g + w + SETA2_TOL
  stopifnot(identical(as.logical(res$sel), sel), identical(as.logical(res$sel_correct), corr),
            identical(as.logical(res$sel_unsafe), uns),
            identical(as.logical(res$false_sel), sel & is.na(res$goal_i)),
            all(!res$cgo | res$sel))
  res
}

MEASURES_2D <- c("sel", "sel_correct", "sel_low", "sel_high", "sel_unsafe", "sel_none", "false_sel", "p3",
                 "p3_sel", "cgo", "cgo_correct", "false_cgo", "p3_cgo", "share_unsafe", "share_unsafe_all",
                 "mean_resp", "n_levels", "n_meetings", "duration", "stopped", "rec_closed", "n_clamped",
                 "n_enrolled", "err", "cover", "t_rule")
