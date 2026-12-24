## Two-drug calibration curves C0_2d, C1_2d, C2_2d.
## Same construction as the two-drug reporting scenarios in truth_v2.R: p2(d1, d2) = f(s),
##   s = 0.25 (d1 + d2) + 0.5 sqrt(d1 d2) (s = d on the diagonal), toxicity p_tox((d1 + d2) / 2) with the default
##   toxicity curve (0.30 reached at 0.95, so (1, 1) is the only unsafe pair on both grids), placebo f(0) = 0.30.
##   f = the one-drug calibration curves of truth_v2.R:
##   C0_2d  logistic p(0) = 0.30, p(1) = 0.42 (no pair reaches 0.50: false selection is measured here)
##   C1_2d  Emax 0.30 + 0.385 s / (0.3 + s)   (goal at a low total dose)
##   C2_2d  sigmoid Emax 0.30 + 0.30 s^4 / (0.65^4 + s^4)   (goal at a high total dose)
## get_truth_2d_v2_1(name) returns these and, for any other name, get_truth_v2(name).
## Source after truth_v2.R. Run as a script to print the goal table of C*_2d and S*_2d on the 3x3 and 5x5 grids.

SETA2_CALIB_2D <- c("C0_2d", "C1_2d", "C2_2d")

get_truth_2d_v2_1 <- function(name) {
  if (!name %in% SETA2_CALIB_2D) return(get_truth_v2(name))
  key <- sub("_2d$", "", name); sc <- SETA2_SCEN[[key]]
  f <- sc$f; tx <- sc$tox %||% tox_logistic()
  list(name = name, key = key, two = TRUE, desc = paste(sc$desc, "(two drugs)"), p_pl = f(0),
       p_resp = function(d1, d2) f(s_index2(d1, d2)), p_tox = function(d1, d2) tx((d1 + d2) / 2), rho_rt = 0)
}

if (sys.nframe() == 0L) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
  source("engine/drugs/truth_v2.R")
  tab <- do.call(rbind, lapply(c(SETA2_CALIB_2D, SETA2_SCENARIOS_2D), function(s) {
    tr <- get_truth_2d_v2_1(s)
    r <- lapply(c(3, 5), function(k) {
      L <- levels2_grid(k); ti <- truth_info(tr, L)
      c(goal = lev_label(L, ti$goal_i), p = if (is.na(ti$goal_i)) NA else round(ti$p[ti$goal_i], 3),
        win = ti$n_in_window, pmax = round(max(ti$p[!ti$unsafe]), 3), unsafe = sum(ti$unsafe))
    })
    data.frame(scen = s, goal_3x3 = r[[1]][1], p_3x3 = r[[1]][2], win_3x3 = r[[1]][3], goal_5x5 = r[[2]][1],
               p_5x5 = r[[2]][2], win_5x5 = r[[2]][3], pmax_safe_5x5 = r[[2]][4], n_unsafe_5x5 = r[[2]][5])
  }))
  print(tab, row.names = FALSE)
}
