## stagewise_2d_v6.R -- V6: copy of designs/v4/stagewise_2d_v4.R with (1) the order
## of pairs on rounded sums and rounded differences, and (2) eta and se saved for every pair, not only for the open
## and eligible ones (needed for the table without the minimum of three patients; the selection still uses only open
## and eligible pairs, so no decision changes). The header of the V4 file follows.
## stagewise_2d_v4.R -- V4 item T1: the two-drug stagewise rule (LAGO's rule on stages of patients) with the goal's
## tie order. A copy of designs/v3/stagewise_2d_v3.R and of make_rule_A2_stagewise_v2 of designs/base/lago_v2.R
## (neither file is edited; lago_v2.R is sourced for its helpers). The one change:
##   pairs of equal total dose are ordered as the goal orders them (truth_v2.R lev_order: total d1 + d2, then
##   |d1 - d2|, then d1; the same unrounded sums), instead of total, then the larger d1 first. The order is used
##   (a) in next_dose: the next stage's pair = the first open pair in this order with fitted P(response) >= 0.50;
##   (b) in recommend: the cheapest open eligible pair (this order) whose lower bound eta - qnorm(c) se >= logit 0.50.
## Everything else (stage sizes, stage-1 corner spread, spread to the 2 nearest pairs, shrinkage, model logit p = b0
## + b1 d1 + b2 d2 on all observed patients with placebo at (0, 0), Haldane fallback, eligibility) is unchanged.
## recommend returns v3stat (eta, se at the candidate pairs) as the V3 copy does.
source("designs/base/lago_v2.R")
goal_order_v6 <- function(L) order(round(L[, 1] + L[, 2], 9), round(abs(L[, 1] - L[, 2]), 9), L[, 1])
make_rule_A2_stagewise_v6 <- function(defaults = A_TUNE_GRID[[1]]) {
  rule <- list(
    name = "stagewise2d_v6", when = "stage", n_stages = defaults$n_stages, own_safety = FALSE,
    tune_grid = A2_TUNE_GRID, defaults = defaults,
    init = function(cfg) list(i = NA_integer_, k = 0),
    next_dose = function(obs, state, n_next, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      L <- as.matrix(cfg$levels2); L <- L[rowSums(L) > 0, , drop = FALSE]
      open <- cfg$open2 %||% rep(TRUE, nrow(L)); if (length(open) != nrow(L)) open <- rep(TRUE, nrow(L))
      ordc <- goal_order_v6(L)                                                     # V4 change
      state$k <- state$k + 1
      if (is.na(state$i)) {
        s0 <- rep_len(cfg$start2 %||% cfg$start %||% c(0.5, 0.5), 2)
        dd <- abs(L[, 1] - s0[1]) + abs(L[, 2] - s0[2]); dd[!open] <- Inf
        state$i <- which.min(dd)
      } else {
        o <- lago_v2_obs_used(obs)
        D <- if (is.null(o)) NULL else lago_v2_D2(o)
        if (!is.null(o) && nrow(unique(D)) >= 3) {
          f <- lago_v2_fitA(cbind(1, D), o$y)
          io <- ordc[open[ordc]]
          j <- lago_v2_first_ok(f, L[io, , drop = FALSE], cfg$p_goal, 0.5)
          if (!is.na(j)) state$i <- io[j]
          else if (all(is.finite(f$b))) {
            xs <- lago_shrink(f$b[1], f$b[2:3], c(0, 0), c(1, 1), cfg$p_goal, L[state$i, ])
            dd <- abs(L[, 1] - xs[1]) + abs(L[, 2] - xs[2]); dd[!open] <- Inf; state$i <- which.min(dd)
          }
        }
      }
      x <- L[state$i, ]
      nb <- which(open & abs(L[, 1] - x[1]) + abs(L[, 2] - x[2]) > 0)
      nb <- nb[order(abs(L[nb, 1] - x[1]) + abs(L[nb, 2] - x[2]))][seq_len(min(2, length(nb)))]
      pool <- if (p$spread > 0) c(state$i, nb) else state$i
      if (state$k == 1 && identical(p$spread1, "corners") && any(open)) {
        io <- which(open); r1 <- range(L[io, 1]); r2 <- range(L[io, 2])
        cn <- vapply(list(c(r1[1], r2[1]), c(r1[1], r2[2]), c(r1[2], r2[1]), c(r1[2], r2[2])), function(cc)
          io[which.min(abs(L[io, 1] - cc[1]) + abs(L[io, 2] - cc[2]))], 1L)
        pool <- unique(c(state$i, cn))
      }
      idx <- pool[(seq_len(n_next) - 1) %% length(pool) + 1]
      list(dose = L[idx, , drop = FALSE], state = state)
    },
    recommend = function(obs, state, cfg) {
      p <- lago_v2_par(rule$defaults, cfg)
      L <- as.matrix(cfg$levels2); L <- L[rowSums(L) > 0, , drop = FALSE]
      st <- matrix(NA_real_, nrow(L), 2, dimnames = list(NULL, c("eta", "se")))
      open <- cfg$open2 %||% rep(TRUE, nrow(L)); if (length(open) != nrow(L)) open <- rep(TRUE, nrow(L))
      elig <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(L)); if (length(elig) != nrow(L)) elig <- rep(TRUE, nrow(L))
      o <- lago_v2_obs_used(obs)
      if (is.null(o)) return(list(dose = NA, state = state, v3stat = st))
      D <- lago_v2_D2(o)
      if (nrow(unique(D)) < 3) return(list(dose = NA, state = state, v3stat = st))
      f <- lago_v2_fitA(cbind(1, D), o$y)
      ordc <- goal_order_v6(L); io <- ordc[open[ordc] & elig[ordc]]                # V4 change
      if (!length(io)) return(list(dose = NA, state = state, v3stat = st))
      if (!is.null(f$V) && all(is.finite(f$b))) {
        Xc <- cbind(1, L)                                                          # V6: every pair saved
        st[, "eta"] <- drop(Xc %*% f$b)
        st[, "se"] <- sqrt(pmax(0, rowSums((Xc %*% f$V) * Xc)))
      }
      j <- lago_v2_first_ok(f, L[io, , drop = FALSE], cfg$p_goal, p$rec_conf)
      list(dose = if (is.na(j)) NA else L[io[j], ], state = state, v3stat = st)
    })
  rule$make <- function(d) make_rule_A2_stagewise_v6(d)
  rule
}
rule_A2_stagewise_v6 <- make_rule_A2_stagewise_v6()
