## rules_factorial2d_v2_2.R -- the two-drug fixed factorial with a tune grid.
## rule_A2_factorial_v22 is rule_A2_factorial of rules_fixed_v2.R (same allocation, same end-of-trial logistic fit of
##   y on d1, d2, d1 x d2 with placebo patients at (0, 0)) with two recommendation constants:
##   rec_m  recommend the cheapest OPEN pair (d1 + d2, ties |d1 - d2| then d1) with fitted response >= p_goal + rec_m,
##          rec_m in {0, 0.025, 0.05, 0.075, 0.10, 0.15};
##   rec_q  optionally also require P(response >= p_goal) >= rec_q, from the Wald interval of the fitted logit:
##          pnorm((eta_hat - logit(p_goal)) / se(eta_hat)) >= rec_q, rec_q in {0.7, 0.8}; rec_q = 0 = not required.
##   rec_q = 0.5 (in) is not a separate setting: with rec_m >= 0 it is implied by the fitted-response
##   condition (fitted >= p_goal <=> eta_hat >= logit(p_goal) <=> P >= 0.5), so it gives the same selections as
##   rec_q = 0. 6 x 3 = 18 settings. Setting 1 (rec_m 0, rec_q 0) is the V2.1 rule.
## The allocation does not depend on the constants (one shared allocation group in calibration).
## Kept in its own file so rules_fixed_v2.R (owned by the one-drug table) is not edited.
## V2.3: the recommendation is taken over ELIGIBLE pairs only (cfg$eligible2 / cfg$eligible from
##   the engine: >= 3 rule patients with an observed outcome at the pair): the cheapest open AND eligible pair whose
##   criterion holds. Without the mask (engines before V2.3) every pair is eligible and the rule is the V2.2 rule.
`%||%` <- function(a, b) if (is.null(a)) b else a
source("engine/drugs/rules_fixed_v2.R")

fact2_tune_grid <- local({
  g <- list()
  for (q in c(0, 0.7, 0.8)) for (m in c(0, 0.025, 0.05, 0.075, 0.10, 0.15))
    g[[length(g) + 1]] <- list(n_stages = 1, rec_m = m, rec_q = q)
  g
})

rule_A2_factorial_v22 <- rule_A2_factorial
rule_A2_factorial_v22$tune_grid <- fact2_tune_grid
rule_A2_factorial_v22$recommend <- function(obs, state, cfg) {
  L <- as.matrix(cfg$levels2)[, 1:2, drop = FALSE]
  open <- cfg$open2 %||% cfg$open %||% rep(TRUE, nrow(L))
  elig <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(L))
  if (length(elig) != nrow(L)) elig <- rep(TRUE, nrow(L))
  m <- cfg$tune$rec_m %||% 0; q <- cfg$tune$rec_q %||% 0
  ob <- obs[obs$observed & !is.na(obs$y), , drop = FALSE]
  d1 <- ifelse(ob$placebo, 0, ob$dose); d2 <- ifelse(ob$placebo, 0, ob$dose2)
  X <- cbind(1, d1, d2, d1 * d2)
  f <- tryCatch(suppressWarnings(glm.fit(X, ob$y, family = binomial())), error = function(e) NULL)
  if (is.null(f) || anyNA(f$coefficients)) return(list(dose = NA_real_, state = state))
  Xc <- cbind(1, L[, 1], L[, 2], L[, 1] * L[, 2])
  eta <- drop(Xc %*% f$coefficients); p <- plogis(eta)
  okq <- rep(TRUE, nrow(L))
  if (q > 0) {
    mu <- f$fitted.values
    V <- tryCatch(solve(crossprod(X * sqrt(mu * (1 - mu)))), error = function(e) NULL)
    if (is.null(V)) return(list(dose = NA_real_, state = state))
    se <- sqrt(pmax(0, rowSums((Xc %*% V) * Xc)))
    okq <- pnorm((eta - qlogis(cfg$p_goal)) / pmax(se, 1e-12)) >= q - 1e-12
  }
  o <- order(rowSums(L), abs(L[, 1] - L[, 2]), L[, 1])
  ok <- o[open[o] & elig[o] & p[o] >= cfg$p_goal + m - 1e-12 & okq[o]]
  list(dose = if (length(ok)) as.numeric(L[ok[1], ]) else NA_real_, state = state)
}
