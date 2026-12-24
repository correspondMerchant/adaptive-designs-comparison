## Shared helpers of the two-drug table under (items 1, 8, 10, 11). Sources lib_2d_v2_2.R and changes:
##   - the engine: engine/drugs/engine_2d_v2_3.R (a fixed copy of the V2.2 engine_v2.R with the eligibility mask and the
##     safety net,) is sourced AFTER lib_v2.R, so every engine function used here is the copy,
##     whatever later edits engine_v2.R gets from the one-drug table;
##   - scoring check score_2d: a selection counts only if open AND eligible (>= 3 rule patients with an observed
##     outcome at the pair); the old scoring is kept in the *_open columns (sensitivity);
##   - all five rules are recalibrated and rerun: RULES_V23; output out2d_v2_1/v2_3/ (calib files, cells);
##   - configs config/<rule>_2d_v2_3.json.
## Truths, curves, seeds, N, delay and policy are those of V2.1/V2.2.
source("engine/drugs/lib_2d_v2_2.R")
ENGINE_2D_V23 <- file.path(SETA_V2, "engine_2d_v2_3.R")
source(ENGINE_2D_V23)
OUT2D_V22 <- OUT2D
OUT2D <- file.path(OUT2D_V21, "v2_3")
dir.create(file.path(OUT2D, "cells"), showWarnings = FALSE, recursive = TRUE)
RULES_V23 <- c("ewoc2", "cei", "factorial", "stagewise", "factorial5")
ELIG_MIN_V23 <- 3L
cell_file_2d <- function(key, sc) file.path(OUT2D, "cells", sprintf("%s_%s.rds", key, sc))
## V2.2 cell of a rule (ewoc2: its V2.1 cell, which the V2.2 table used)
cell_file_2d_v22 <- function(key, sc) {
  if (key %in% RULES_V22) file.path(OUT2D_V22, "cells", sprintf("%s_%s.rds", key, sc))
  else file.path(OUT2D_V21, "cells", sprintf("%s_%s.rds", key, sc))
}
cfg_2d <- function(key, tune, elig_min = ELIG_MIN_V23) {
  cfg <- default_cfg_A2(N = 100, ratio = 0.25, policy = "continue", two = TRUE, grid = RULE2D_MAP[[key]]$grid)
  cfg$tune <- tune; cfg$elig_min <- elig_min
  cfg
}
score_2d <- function(res, tr, cfg) {
  need <- c("sel", "sel_correct", "false_sel", "net_fired", "sel_open", "sel_untried", "rec_inelig")
  miss <- setdiff(need, names(res)); if (length(miss)) stop("engine lacks columns: ", paste(miss, collapse = ","))
  sel_open <- !res$rec_na & !res$rec_closed
  sel <- sel_open & !res$net_fired
  p <- res$p_rec_true; t <- res$t_rec_true
  uns <- sel & !is.na(t) & t > cfg$tox_limit + 1e-12
  g <- cfg$p_goal; w <- cfg$window
  corr <- sel & !uns & !is.na(p) & p >= g - SETA2_TOL & p <= g + w + SETA2_TOL
  stopifnot(identical(as.logical(res$sel_open), sel_open), identical(as.logical(res$sel), sel),
            identical(as.logical(res$sel_correct), corr), identical(as.logical(res$sel_unsafe), uns),
            identical(as.logical(res$false_sel), sel & is.na(res$goal_i)),
            all(!res$net_fired | res$rec_inelig), all(!res$cgo | res$sel),
            all(!res$sel | res$n_rec_obs >= (cfg$elig_min %||% 3)))
  res
}
MEASURES_2D_V23 <- c(MEASURES_2D, "net_fired", "sel_untried", "rec_inelig", "n_rec_obs", "sel_open",
                     "sel_correct_open", "sel_low_open", "sel_high_open", "sel_unsafe_open", "false_sel_open",
                     "p3_open")
