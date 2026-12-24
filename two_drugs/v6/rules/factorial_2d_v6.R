## factorial_2d_v6.R -- V6: copy of designs/v3/factorial_2d_v3.R; only the order of pairs in its own
## selection is changed (rounded sums and differences). The statistics are the same.
## factorial_2d_v3.R -- rule_A2_factorial_v22 (engine/drugs/rules_factorial2d_v2_2.R, V2.3 behavior) with recommend
## also returning the statistics of the final selection rule, so that the selection can
## be re-applied for any margin m and any gate level q without rerunning the trial:
##   v3stat = matrix over the rows of cfg$levels2 with columns
##     p  fitted response plogis(eta_hat) of the end-of-trial logistic fit (d1, d2, d1 x d2; placebo at (0, 0));
##     q  pnorm((eta_hat - logit(p_goal)) / max(se, 1e-12)) from the Wald variance (NA if the variance fails).
##   Selection at (m, q): the cheapest open and eligible pair (order d1 + d2, |d1 - d2|, d1) with
##   p >= p_goal + m - 1e-12 and (q = 0 or q_stat >= q - 1e-12); NA if the fit fails (all statistics NA).
## The returned dose is computed exactly as in V2.3 (same expressions, same order); allocation is unchanged.
`%||%` <- function(a, b) if (is.null(a)) b else a
source("engine/drugs/rules_factorial2d_v2_2.R")
rule_A2_factorial_v3 <- rule_A2_factorial_v22
rule_A2_factorial_v3$recommend <- function(obs, state, cfg) {
  L <- as.matrix(cfg$levels2)[, 1:2, drop = FALSE]
  st <- matrix(NA_real_, nrow(L), 2, dimnames = list(NULL, c("p", "q")))
  open <- cfg$open2 %||% cfg$open %||% rep(TRUE, nrow(L))
  elig <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(L))
  if (length(elig) != nrow(L)) elig <- rep(TRUE, nrow(L))
  m <- cfg$tune$rec_m %||% 0; q <- cfg$tune$rec_q %||% 0
  ob <- obs[obs$observed & !is.na(obs$y), , drop = FALSE]
  d1 <- ifelse(ob$placebo, 0, ob$dose); d2 <- ifelse(ob$placebo, 0, ob$dose2)
  X <- cbind(1, d1, d2, d1 * d2)
  f <- tryCatch(suppressWarnings(glm.fit(X, ob$y, family = binomial())), error = function(e) NULL)
  if (is.null(f) || anyNA(f$coefficients)) return(list(dose = NA_real_, state = state, v3stat = st))
  Xc <- cbind(1, L[, 1], L[, 2], L[, 1] * L[, 2])
  eta <- drop(Xc %*% f$coefficients); p <- plogis(eta)
  mu <- f$fitted.values
  V <- tryCatch(solve(crossprod(X * sqrt(mu * (1 - mu)))), error = function(e) NULL)
  qs <- rep(NA_real_, nrow(L))
  if (!is.null(V)) {
    se <- sqrt(pmax(0, rowSums((Xc %*% V) * Xc)))
    qs <- pnorm((eta - qlogis(cfg$p_goal)) / pmax(se, 1e-12))
  }
  st[, "p"] <- p; st[, "q"] <- qs
  okq <- rep(TRUE, nrow(L))
  if (q > 0) {
    if (is.null(V)) return(list(dose = NA_real_, state = state, v3stat = st))
    okq <- qs >= q - 1e-12
  }
  o <- order(round(L[, 1] + L[, 2], 9), round(abs(L[, 1] - L[, 2]), 9), L[, 1])
  ok <- o[open[o] & elig[o] & p[o] >= cfg$p_goal + m - 1e-12 & okq[o]]
  list(dose = if (length(ok)) as.numeric(L[ok[1], ]) else NA_real_, state = state, v3stat = st)
}
