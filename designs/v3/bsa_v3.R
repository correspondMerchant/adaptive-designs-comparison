# bsa_v2.R -- BSA rule (R0516, Xu, Zhang and Mu 2022, BMC Med Res Methodol 22:258) on the V2 interface of
#   Object: rule_A_bsa (when = "cohort",
#   own_safety = FALSE: the trial engine applies the shared safety rule and passes cfg$open).
#
# The BSA machinery (posterior mean of theta by quadrature, weighted PAVA, Wald check, zero-event step, fixed
#   partition) is taken unchanged from bsa.R (V1, see its header and ). bsa.R is
#   loaded into a private environment, so its V1 object does not leak into the caller's workspace and bsa.R
#   itself is not modified (its acceptance test accept_bsa.R still runs on it).
#
# STATED CHANGES for V2 (in addition to V1 changes C1, C4 of ):
#   V1  doses: the 5 manufactured levels cfg$levels (default 0.2, 0.4, 0.6, 0.8, 1.0). K = 5 <= 6, so s = 3 parts
#       of (0,1] by the paper's own recommendation: (0,1/3] = {0.2}, (1/3,2/3] = {0.4, 0.6},
#       (2/3,1] = {0.8, 1.0}.
#   V2  target a = cfg$p_goal (0.50, absolute goal), response y drives the rule (V1 change C1).
#   V3  data: only rows with observed = TRUE and placebo = FALSE enter the dose model; patients whose outcome is
#       not yet known (delay) or never known (dropout) are ignored. Placebo patients are not used (dose 0 is
#       outside every subinterval (v0, v1] of the paper's model).
#   V4  safety: the rule never returns a level with cfg$open = FALSE; a BSA move to a closed level is replaced by
#       the highest open level below it. If no level is open, the lowest level is returned (the trial engine stops).
#   V5 start: cfg$start (snapped to cfg$levels) when the trial engine gives one, else d_1 (paper, L27); either way
#       the first dose is lowered to the highest open level (with the shared no-skipping rule that is d_1).
#   V6 recommend: the BSA next dose (paper, L34); NA when the rule stopped, when the top level is clearly below
#       the goal (V1 change C4, "top_na"), or when the recommended level is not open (closed for toxicity).
#       Option recommend_up (V1 change C5): move up to the lowest level >= E(theta|D) that has observed patients.
#   V7  the paper's own toxicity stop is kept as tuning option tox_stop: the paper's Wald check applied to the
#       safety event at d_1 with target cfg$tox_limit (0.30): if d_1 has >= m0 observed patients and its
#       PAVA-smoothed toxicity rate is above the upper Wald limit, the trial stops (recommend NA).
#       Once stopped (toxicity stop or top_na), next_dose returns stop = TRUE and the engine ends accrual.
#
# V2.3: recommend over eligible levels (cfg$elig; fallback to the level the final move
#   starts from); optional gate rec_gate (eligible and Beta(1,1) P(p >= p_goal) >= g, g in {0.5, 0.6, 0.7, 0.8}),
#   the same kind of gate as cobe's V2-6 and, like it, OUR addition; the toxicity stop only at the current dose d_1.
#   The V2.3 tune grid is defined at bsa_v2_tune_grid (20 settings); the V2.2 grid below is superseded.
# tune_grid (V2.2, 16 settings, the rule's own constants; cfg$tune holds the chosen one; setting 1 = the paper):
#   m0 in {12, 9}; xi in {0.05, 0.10}; recommend_up in {FALSE (paper), TRUE};
#   tox_stop in {TRUE (paper), FALSE}. Fixed: s = 3, prior rho_L = 0, rho_U = 1, theta
#   truncated to (0,1) (Xu et al. 2020 Sec 2), one-level moves, top_na = TRUE (our addition).
# Speed: about 3 ms per decision (quadrature, no MCMC), as in V1.
# V3 copy (designs/v3/bsa_v3.R; designs/base/bsa_v2.R is unchanged): recommend also returns v3stat (2 rows:
#   recommend_up FALSE, TRUE): the gate value at the level that variant selects. Selection at any rec_gate c
#   (no gate = c 0) is re-applied from it. The returned dose is the V2.3 one; learning is unchanged.

.bsa_v1_env <- local({
  f <- "designs/base/bsa.R"
  if (!file.exists(f)) f <- "designs/base/bsa.R"
  e <- new.env(parent = globalenv())
  sys.source(f, envir = e)
  e
})

## V2.3 grid (20 settings): (m0, xi) in {(12, 0.05) paper, (9, 0.10) the V2.2 choice} x recommend_up {FALSE, TRUE}
## x rec_gate {NA (none, paper), 0.5, 0.6, 0.7, 0.8}; tox_stop = TRUE (paper) in every setting (it never changed a
## result in V2.2, M1/M6). Setting 1 = the paper.
bsa_v2_tune_grid <- local({
  g <- expand.grid(rec_gate = c(NA, 0.5, 0.6, 0.7, 0.8), recommend_up = c(FALSE, TRUE), mx = 1:2,
                   stringsAsFactors = FALSE)
  m0 <- c(12, 9)[g$mx]; xi <- c(0.05, 0.10)[g$mx]
  lapply(seq_len(nrow(g)), function(i) list(m0 = m0[i], xi = xi[i], recommend_up = g$recommend_up[i],
                                            tox_stop = TRUE, rec_gate = g$rec_gate[i]))
})

bsa_v2_opts <- function(cfg) {
  tn <- cfg$tune
  if (is.null(tn)) tn <- bsa_v2_tune_grid[[1]]
  lev <- if (is.null(cfg$levels)) c(0.2, 0.4, 0.6, 0.8, 1.0) else cfg$levels
  K <- length(lev)
  a <- if (is.null(cfg$p_goal)) 0.50 else cfg$p_goal
  list(levels = lev, K = K, a = a, outcome = "y",
       s = if (!is.null(tn$s)) tn$s else if (K <= 6) 3 else 5,
       m0 = if (is.null(tn$m0)) 12 else tn$m0,
       z = qnorm(1 - (if (is.null(tn$xi)) 0.05 else tn$xi)),
       quick_zero = TRUE, quick_wald = TRUE, tox_stop = FALSE, top_na = TRUE,
       paper_tox_stop = isTRUE(tn$tox_stop),
       rec_gate = if (is.null(tn$rec_gate)) NA_real_ else as.numeric(tn$rec_gate),
       v22 = isTRUE(cfg$v22_compat),
       elig = if (is.null(cfg$elig) || length(cfg$elig) != K) rep(TRUE, K) else as.logical(cfg$elig),
       recommend_up = isTRUE(tn$recommend_up),
       tox_limit = if (is.null(cfg$tox_limit)) 0.30 else cfg$tox_limit,
       open = if (is.null(cfg$open)) rep(TRUE, K) else as.logical(cfg$open))
}

# observed, non-placebo rows, doses snapped to level indices
.bsa_v2_obs <- function(obs, op) {
  if (is.null(obs) || !nrow(obs)) return(NULL)
  keep <- rep(TRUE, nrow(obs))
  if (!is.null(obs$observed)) keep <- keep & obs$observed %in% TRUE
  if (!is.null(obs$placebo)) keep <- keep & !(obs$placebo %in% TRUE)
  keep <- keep & !is.na(obs$y) & obs$dose > 0
  o <- obs[keep, c("dose", "y", "tox"), drop = FALSE]
  if (!nrow(o)) return(NULL)
  o$k <- vapply(o$dose, function(d) which.min(abs(op$levels - d)), 1L)
  o$dose <- op$levels[o$k]
  o
}

# highest open level index <= k (0 if none)
.bsa_v2_clamp <- function(k, op) {
  ok <- which(op$open[seq_len(k)])
  if (length(ok)) max(ok) else 0L
}

# paper's toxicity stop at d_1 (V7). V2.3: it is part of the Wald check at the CURRENT dose, so it
# applies only when the current dose is d_1 (k == 1); op$v22 restores the V2.2 check (any current dose).
.bsa_v2_toxstop <- function(o, op, k = 1L) {
  if (!op$paper_tox_stop || is.null(o)) return(FALSE)
  if (!op$v22 && !identical(as.integer(k), 1L)) return(FALSE)
  t1 <- o$tox[o$k == 1L & !is.na(o$tox)]
  m1 <- length(t1)
  if (m1 < op$m0) return(FALSE)
  m <- tabulate(o$k[!is.na(o$tox)], op$K); e <- tabulate(o$k[!is.na(o$tox) & o$tox == 1], op$K)
  tried <- which(m > 0)
  ph <- .bsa_v1_env$.bsa_pava(e[tried] / m[tried], m[tried])[match(1L, tried)]
  a <- op$tox_limit
  ph > plogis(qlogis(a) + op$z / sqrt(m1 * a * (1 - a)))
}

rule_A_bsa <- list(
  name = "bsa",
  when = "cohort",
  own_safety = FALSE,
  tune_grid = bsa_v2_tune_grid,
  init = function(cfg) {
    op <- bsa_v2_opts(cfg)
    k0 <- if (is.null(cfg$start)) 1L else which.min(abs(op$levels - cfg$start))
    list(k = k0, stopped = FALSE, n_actions = c(zero = 0, wald = 0, bayes = 0, closed = 0, tox_stop = 0))
  },
  next_dose = function(obs, state, n_next, cfg) {
    op <- bsa_v2_opts(cfg)
    o <- .bsa_v2_obs(obs, op)
    k <- state$k
    if (!isTRUE(state$stopped) && !is.null(o)) {
      if (.bsa_v2_toxstop(o, op, k)) {
        state$stopped <- TRUE; state$n_actions["tox_stop"] <- state$n_actions["tox_stop"] + 1
      } else {
        dz <- .bsa_v1_env$bsa_decide(o, k, op)
        if (dz$stop) state$stopped <- TRUE else k <- dz$k
        key <- if (dz$action %in% c("wald_up", "wald_down")) "wald" else dz$action
        if (key %in% names(state$n_actions)) state$n_actions[key] <- state$n_actions[key] + 1
      }
    }
    kc <- .bsa_v2_clamp(k, op)
    if (kc < k) state$n_actions["closed"] <- state$n_actions["closed"] + 1
    k <- max(kc, 1L)
    state$k <- k
    list(dose = rep(op$levels[k], n_next), state = state, stop = isTRUE(state$stopped))
  },
  recommend = function(obs, state, cfg) {
    op <- bsa_v2_opts(cfg)
    ## V3: v3stat rows = recommend_up FALSE / TRUE; the gate value (Beta(1,1) P(p >= p_goal) of the level's own
    ## observed patients) at the level each variant would select, NA elsewhere; c = rec_gate, select if >= c
    ## (rec_gate NA = no gate = c 0).
    st <- matrix(NA_real_, 2L, op$K)
    none <- function(s = state, info = NULL) list(dose = NA_real_, state = s, v3stat = st, info = info)
    if (isTRUE(state$stopped)) return(none())
    o <- .bsa_v2_obs(obs, op)
    if (is.null(o)) return(none())
    if (.bsa_v2_toxstop(o, op, state$k)) { state$stopped <- TRUE; return(none(state)) }
    dz <- .bsa_v1_env$bsa_decide(o, state$k, op)
    if (dz$stop) return(none())
    k <- dz$k
    ## V2.3: the selection must be ELIGIBLE (cfg$elig). If the BSA move lands
    ## on a non-eligible level, fall back to the level it moved from (state$k), else no selection.
    if (op$open[k] && !op$elig[k]) k <- if (op$open[state$k] && op$elig[state$k]) state$k else NA_integer_
    if (is.na(k)) return(none())
    gate_of <- function(kk) { yk <- o$y[o$k == kk]; pbeta(op$a, 1 + sum(yk), 1 + length(yk) - sum(yk), lower.tail = FALSE) }
    kv <- c(k, k)
    if (is.finite(dz$etheta) && dz$etheta > op$levels[k]) {
      tried <- sort(unique(o$k))
      up <- tried[op$levels[tried] >= dz$etheta - 1e-12 & tried > k & op$elig[tried]]
      if (length(up)) kv[2] <- min(up)
    }
    for (v in 1:2) if (op$open[kv[v]] && op$elig[kv[v]]) st[v, kv[v]] <- gate_of(kv[v])
    if (op$recommend_up) k <- kv[2]
    ## V2.3: optional recommendation gate, the same kind as cobe's (OUR addition, not in the
    ## paper): Beta(1, 1) posterior of the level's own observed patients, P(p >= p_goal) >= rec_gate.
    gate <- NA_real_
    if (is.finite(op$rec_gate)) {
      gate <- gate_of(k)
      if (gate < op$rec_gate) return(list(dose = NA_real_, state = state, v3stat = st, info = list(bsa_gate = gate)))
    }
    d <- if (op$open[k] && op$elig[k]) op$levels[k] else NA_real_
    list(dose = d, state = state, v3stat = st, info = list(bsa_gate = gate))
  }
)
