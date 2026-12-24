## stagewise_2d_v3.R -- rule_A2_stagewise of designs/base/lago_v2.R (V2.3 behavior; lago_v2.R is not edited) with
## recommend also returning the statistics of the final selection rule:
##   v3stat = matrix over the rows of cfg$levels2, columns eta (fitted logit) and se (Wald se), computed exactly as
##   lago_v2_first_ok computes them on the candidate rows (open and eligible pairs, in the rule's cost order
##   d1 + d2, then larger d1 first); NA at other pairs or when the fit gives no variance.
##   Selection at rec_conf c: the first candidate (same order) with eta - qnorm(c) * se >= logit(p_goal) - 1e-12.
## next_dose (the learning) is the V2.3 code, untouched; the returned dose is the V2.3 one.
source("designs/base/lago_v2.R")
make_rule_A2_stagewise_v3 <- function(defaults = A_TUNE_GRID[[1]]) {
  rule <- make_rule_A2_stagewise_v2(defaults)
  rule$recommend <- function(obs, state, cfg) {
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
    ordc <- order(rowSums(L), -L[, 1]); io <- ordc[open[ordc] & elig[ordc]]
    if (!length(io)) return(list(dose = NA, state = state, v3stat = st))
    if (!is.null(f$V) && all(is.finite(f$b))) {
      Xc <- cbind(1, L[io, , drop = FALSE])
      st[io, "eta"] <- drop(Xc %*% f$b)
      st[io, "se"] <- sqrt(pmax(0, rowSums((Xc %*% f$V) * Xc)))
    }
    j <- lago_v2_first_ok(f, L[io, , drop = FALSE], cfg$p_goal, p$rec_conf)
    list(dose = if (is.na(j)) NA else L[io[j], ], state = state, v3stat = st)
  }
  rule$make <- function(d) make_rule_A2_stagewise_v3(d)
  rule
}
rule_A2_stagewise_v3 <- make_rule_A2_stagewise_v3()
