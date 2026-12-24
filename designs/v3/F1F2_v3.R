## Set A V2 fixed comparators F1 and F2, on the V2 rule interface
## Placebo is allocated by the trial engine (every 5th patient); the rule allocates the
## other patients equally over the 5 levels cfg$levels (0.2..., 1.0).
##
## F1 (rule_A_F1): fixed design, one decision call (when = "stage", n_stages = 1). Allocation: blocks of the 5
##   levels; the FIRST block in increasing order (so the shared rule's no-skipping condition, which allows at most
##   one level above the highest given, never moves a planned dose in a trial without toxicity closures), later
##   blocks in random order. At the end, MCP-Mod (DoseFinding 1.4-2) as in its binary-data vignette:
##   per-arm logit estimates and covariance from the saturated logistic model glm(y ~ factor(dose) + 0) on the
##   observed patients (placebo included at dose 0). The saturated fit has the closed form mu_j = logit(x_j / n_j),
##   var = 1 / (n_j p_j (1 - p_j)), which is used directly (identical to glm, about 100 times faster); an arm with
##   x_j = 0 or x_j = n_j (where glm diverges) uses p_j = (x_j + 0.5) / (n_j + 1) and n_j + 1 (stated change).
##   Arms with no observed patient are left out. Candidate models (logit scale, Mods(placEff = logit 0.30,
##   maxEff = logit 0.50 - logit 0.30)): linear; emax ED50 = 0.2; sigEmax (ED50 0.5, h 3); quadratic delta = -0.7
##   (maximum at dose 0.71). MCTtest(type = "general", alpha = 0.025, one-sided, optimal contrasts for the
##   observed S, multiplicity-adjusted p values). Go side of the rule: the MCP test is significant AND some
##   level's fitted response >= cfg$p_goal. Fitted response: fitMod (type = "general", bounds defBnds(1)) of each
##   model whose contrast is significant (as MCPMod), averaged on the logit scale with AIC weights
##   exp(-gAIC / 2) (MCPMod selModel = "aveAIC"), then back-transformed. recommend = the lowest OPEN level with
##   fitted (model-averaged) response >= cfg$p_goal; NA (no-go) otherwise. The trial engine then applies the common go
##   test (chosen level vs concurrent placebo).
##   recommend$info: mcp_sig, mcp_p (adjusted p of the best contrast), mcp_t, n_models (fitted), fit_max.
## F2 (rule_A_F2): F1 with one interim after 50% of the rule patients (when = "stage", n_stages = 2). At the interim
##   each open level's observed outcomes give the posterior Beta(0.5 + x, 0.5 + n - x); a level is dropped if
##   P(p >= p_goal | data) < 0.10 (levels with no observed outcome are kept). Stage 2 allocates equally (blocks,
##   random order) over the kept open levels; dropping is permanent. If every level is dropped, the trial stops for
##   futility (stop = TRUE; recommend gives NA). The end-of-trial analysis is F1's on all observed data.
## tune_grid (V2.2): 13 settings each. Settings 1-10: MCP-Mod one-sided alpha (alpha_mcp) in
##   {0.025, 0.05, 0.10, 0.20, 0.30} x recommendation margin m in {0, 0.05}: recommend = the lowest open level with
##   fitted response >= p_goal + m, given a significant MCP test (the fit averages the significant models, as
##   above). Setting 1 (alpha 0.025, m 0) is the V2.1 design. Settings 11-13: no test (test = FALSE): all four
##   candidate models are fitted and AIC-averaged, recommend = the lowest open level with fitted response
##   >= p_goal + m, m in {0, 0.05, 0.10}. n_stages (and drop_cut for F2) are fixed in every setting.
## Safety: own_safety = FALSE (the trial engine's shared rule applies; F1/F2 have none of their own).
## V2.3: recommend takes the lowest level that is open AND eligible (cfg$elig: at least
##   3 rule patients with an observed outcome at that level; all TRUE when the trial engine gives none) with fitted
##   response >= p_goal + m. F2 also requires the level to be KEPT at the interim (state$keep; all kept if the
##   interim has not happened). Setting 11 (test = FALSE) is the fixed design with model averaging (AIC weights over
##   the DoseFinding candidate models), not MCP-Mod; the MCP-Mod settings 1-10 stay in the grid.

suppressMessages(requireNamespace("DoseFinding"))

F_MODELS <- list(linear = NULL, emax = 0.2, sigEmax = c(0.5, 3), quadratic = -0.7)

f_mods <- function(doses) {
  do.call(DoseFinding::Mods, c(F_MODELS, list(placEff = qlogis(0.30), maxEff = qlogis(0.50) - qlogis(0.30),
                                              doses = doses)))
}

## MCP-Mod on observed binary data. d = doses (0 = placebo), y = 0/1. Returns a list.
## test = FALSE (V2.2 no-test variant): every candidate model family is fitted and averaged, whatever the test
## gives; sig is then still the test result (for info only).
f_mcpmod <- function(d, y, levels, p_goal = 0.50, alpha = 0.025, test = TRUE) {
  out <- list(sig = FALSE, p = NA_real_, t = NA_real_, n_models = 0L, fit = rep(NA_real_, length(levels)))
  dl <- sort(unique(round(d, 10)))
  if (length(dl) < 3 || !any(dl == 0)) return(out)
  n <- tabulate(match(round(d, 10), dl), length(dl)); x <- tabulate(match(round(d, 10), dl)[y == 1], length(dl))
  edge <- x == 0 | x == n
  p <- ifelse(edge, (x + 0.5) / (n + 1), x / n); ne <- ifelse(edge, n + 1, n)
  mu <- qlogis(p); S <- diag(1 / (ne * p * (1 - p)), length(dl))
  mods <- f_mods(dl)
  mt <- tryCatch(suppressWarnings(suppressMessages(
    DoseFinding::MCTtest(dl, mu, S = S, models = mods, type = "general", alpha = alpha,
                         alternative = "one.sided", pVal = TRUE))), error = function(e) NULL)
  if (is.null(mt) && test) return(out)
  if (!is.null(mt)) {
    tS <- mt$tStat; pv <- attr(tS, "pVal")
    out$t <- max(tS); out$p <- min(pv)
    sigm <- names(tS)[pv < alpha]
    out$sig <- length(sigm) > 0
  }
  if (test && !out$sig) return(out)
  fam <- if (test) unique(sub("[0-9]+$", "", sigm)) else names(F_MODELS)
  bn <- DoseFinding::defBnds(mD = max(dl))
  pr <- list(); aic <- numeric(0)
  for (m in fam) {
    fm <- tryCatch(suppressWarnings(DoseFinding::fitMod(dl, mu, S = S, model = m, type = "general",
                                                        bnds = bn[[m]])), error = function(e) NULL)
    if (is.null(fm)) next
    pp <- tryCatch(as.numeric(predict(fm, predType = "ls-means", doseSeq = levels)), error = function(e) NULL)
    a <- tryCatch(DoseFinding::gAIC(fm), error = function(e) NA_real_)
    if (is.null(pp) || anyNA(pp) || !is.finite(a)) next
    pr[[m]] <- pp; aic[m] <- a
  }
  out$n_models <- length(pr)
  if (!length(pr)) return(out)
  w <- exp(-0.5 * (aic - min(aic))); w <- w / sum(w)
  eta <- Reduce(`+`, Map(function(v, ww) v * ww, pr, w))
  out$fit <- plogis(eta)
  out
}

## V3. recommend returns the same dose
##   as in V2.3 and also v3stat: 6 analysis variants x levels, the fitted response at every candidate
##   level (open, eligible, and for F2 kept), NA elsewhere. Variant 1 = no test (all four models averaged; the V2.3
##   chosen analysis), variants 2-6 = MCP-Mod test at one-sided alpha 0.025, 0.05, 0.10, 0.20, 0.30 (models averaged
##   over the significant ones; all NA when the test is not significant). The final selection cut-off c is the
##   margin m: selection = the lowest candidate with fitted response >= p_goal + m - 1e-12. The fits are the same per model
##   whatever the variant, so one set of fits gives every variant (same random numbers as V2.3).
F3_VARIANTS <- list(list(test = FALSE, alpha = 0.025), list(test = TRUE, alpha = 0.025), list(test = TRUE, alpha = 0.05),
                    list(test = TRUE, alpha = 0.10), list(test = TRUE, alpha = 0.20), list(test = TRUE, alpha = 0.30))
f_mcpmod_v3 <- function(d, y, levels) {
  L <- length(levels); fits <- matrix(NA_real_, length(F3_VARIANTS), L)
  dl <- sort(unique(round(d, 10)))
  if (length(dl) < 3 || !any(dl == 0)) return(fits)
  n <- tabulate(match(round(d, 10), dl), length(dl)); x <- tabulate(match(round(d, 10), dl)[y == 1], length(dl))
  edge <- x == 0 | x == n
  p <- ifelse(edge, (x + 0.5) / (n + 1), x / n); ne <- ifelse(edge, n + 1, n)
  mu <- qlogis(p); S <- diag(1 / (ne * p * (1 - p)), length(dl))
  mods <- f_mods(dl)
  mt <- tryCatch(suppressWarnings(suppressMessages(
    DoseFinding::MCTtest(dl, mu, S = S, models = mods, type = "general", alpha = 0.025,
                         alternative = "one.sided", pVal = TRUE))), error = function(e) NULL)
  bn <- DoseFinding::defBnds(mD = max(dl))
  pr <- list(); aic <- numeric(0)
  for (m in names(F_MODELS)) {
    fm <- tryCatch(suppressWarnings(DoseFinding::fitMod(dl, mu, S = S, model = m, type = "general",
                                                        bnds = bn[[m]])), error = function(e) NULL)
    if (is.null(fm)) next
    pp <- tryCatch(as.numeric(predict(fm, predType = "ls-means", doseSeq = levels)), error = function(e) NULL)
    a <- tryCatch(DoseFinding::gAIC(fm), error = function(e) NA_real_)
    if (is.null(pp) || anyNA(pp) || !is.finite(a)) next
    pr[[m]] <- pp; aic[m] <- a
  }
  avg <- function(fam) {
    fam <- intersect(fam, names(pr)); if (!length(fam)) return(rep(NA_real_, L))
    w <- exp(-0.5 * (aic[fam] - min(aic[fam]))); w <- w / sum(w)
    plogis(Reduce(`+`, Map(function(v, ww) v * ww, pr[fam], w)))
  }
  for (v in seq_along(F3_VARIANTS)) {
    va <- F3_VARIANTS[[v]]
    if (!va$test) { fits[v, ] <- avg(names(F_MODELS)); next }
    if (is.null(mt)) next
    tS <- mt$tStat; pv <- attr(tS, "pVal"); sigm <- names(tS)[pv < va$alpha]
    if (length(sigm)) fits[v, ] <- avg(unique(sub("[0-9]+$", "", sigm)))
  }
  fits
}

f_levels <- function(cfg) cfg$levels %||% c(0.2, 0.4, 0.6, 0.8, 1.0)
f_open <- function(cfg, L) { o <- cfg$open; if (is.null(o) || length(o) != L) rep(TRUE, L) else as.logical(o) }

f_blocks <- function(n, lev, first_sorted = TRUE) {
  if (!length(lev) || n <= 0) return(numeric(0))
  nb <- ceiling(n / length(lev))
  b <- lapply(seq_len(nb), function(k) if (k == 1 && first_sorted) sort(lev) else lev[sample.int(length(lev))])
  unlist(b)[seq_len(n)]
}

f_elig <- function(cfg, L) { e <- cfg$elig; if (is.null(e) || length(e) != L) rep(TRUE, L) else as.logical(e) }

f_recommend <- function(obs, state, cfg, allow = NULL) {
  lev <- f_levels(cfg); L <- length(lev); open <- f_open(cfg, L) & f_elig(cfg, L)
  if (!is.null(allow)) open <- open & as.logical(allow)
  if (isTRUE(state$stopped) || is.null(obs) || !nrow(obs)) return(list(dose = NA_real_, state = state,
    v3stat = matrix(NA_real_, length(F3_VARIANTS), L),
    info = list(mcp_sig = FALSE, mcp_p = NA_real_, mcp_t = NA_real_, n_models = 0L, fit_max = NA_real_)))
  o <- obs[obs$observed & !is.na(obs$y), , drop = FALSE]
  d <- ifelse(o$placebo, 0, o$dose)
  tu <- cfg$tune %||% list()
  use_test <- !identical(tu$test, FALSE)
  alpha <- tu$alpha_mcp %||% cfg$alpha_mcp %||% 0.025; marg <- tu$margin %||% 0
  ## V3: all variants from one set of fits; the tune's own variant gives the V2.3 dose
  fits <- f_mcpmod_v3(d, o$y, lev)
  vi <- if (!use_test) 1L else match(TRUE, vapply(F3_VARIANTS, function(v) v$test && abs(v$alpha - alpha) < 1e-12, TRUE))
  if (is.na(vi)) stop("F1/F2 V3: alpha_mcp ", alpha, " is not one of the variants")
  st <- fits; st[, !open] <- NA_real_
  ok <- which(!is.na(st[vi, ]) & st[vi, ] >= cfg$p_goal + marg - 1e-12)
  rec <- if (length(ok)) lev[ok[1]] else NA_real_
  fv <- fits[vi, ]
  list(dose = rec, state = state, v3stat = st,
       info = list(mcp_sig = use_test && !all(is.na(fv)), n_models = NA_integer_,
                   fit_max = if (all(is.na(fv))) NA_real_ else max(fv, na.rm = TRUE)))
}

f_tune_grid <- function(base) c(
  unlist(lapply(c(0.025, 0.05, 0.10, 0.20, 0.30), function(a) lapply(c(0, 0.05), function(m)
    c(base, list(alpha_mcp = a, margin = m, test = TRUE)))), recursive = FALSE),
  lapply(c(0, 0.05, 0.10), function(m) c(base, list(alpha_mcp = 0.025, margin = m, test = FALSE))))

rule_A_F1 <- list(
  name = "F1", when = "stage", n_stages = 1, own_safety = FALSE,
  tune_grid = f_tune_grid(list(n_stages = 1)),
  init = function(cfg) list(stopped = FALSE),
  next_dose = function(obs, state, n_next, cfg) {
    lev <- f_levels(cfg)
    list(dose = f_blocks(n_next, lev, TRUE), state = state)
  },
  recommend = f_recommend
)

rule_A_F2 <- list(
  name = "F2", when = "stage", n_stages = 2, own_safety = FALSE,
  tune_grid = f_tune_grid(list(n_stages = 2, drop_cut = 0.10)),
  init = function(cfg) list(stopped = FALSE, keep = NULL, n_calls = 0L),
  next_dose = function(obs, state, n_next, cfg) {
    lev <- f_levels(cfg); L <- length(lev); open <- f_open(cfg, L)
    state$n_calls <- state$n_calls + 1L
    if (state$n_calls == 1L) return(list(dose = f_blocks(n_next, lev, TRUE), state = state))
    keep <- state$keep %||% rep(TRUE, L)
    o <- obs[obs$observed & !obs$placebo & !is.na(obs$y), , drop = FALSE]
    cut <- cfg$tune$drop_cut %||% 0.10
    pp <- vapply(seq_len(L), function(j) {
      k <- abs(o$dose - lev[j]) < 1e-9; n <- sum(k); x <- sum(o$y[k])
      if (n == 0) 1 else pbeta(cfg$p_goal, 0.5 + x, 0.5 + n - x, lower.tail = FALSE) }, 1)
    keep <- keep & pp >= cut
    state$keep <- keep; state$p_interim <- pp
    act <- lev[keep & open]
    if (!length(act)) {
      state$stopped <- TRUE
      return(list(dose = rep(lev[which(open)[1] %||% 1], n_next), state = state, stop = TRUE))
    }
    list(dose = f_blocks(n_next, act, FALSE), state = state)
  },
  recommend = function(obs, state, cfg) {
    ## V2.3 item 3: open, eligible AND kept arms (cfg$v22_compat = TRUE: the V2.2 rule, open arms only)
    r <- f_recommend(obs, state, cfg, allow = if (isTRUE(cfg$v22_compat)) NULL else state$keep)
    r$info$n_dropped <- if (is.null(state$keep)) 0L else sum(!state$keep)
    r
  }
)

## F3x3 (rule_A2_factorial): two-drug table comparator "a fixed 3x3 factorial". Equal allocation over
##   the rows of cfg$levels2 (blocks, first block in increasing d1 + d2 order, then random order), one decision call.
##   End: logistic regression of y on d1, d2 and d1 x d2 (placebo patients at (0, 0)) on the observed patients,
##   recommended pair = the cheapest OPEN pair (d1 + d2, ties |d1 - d2| then d1) with fitted response >= p_goal; NA
##   if none or if the fit fails. The trial engine applies the go test. own_safety = FALSE.
rule_A2_factorial <- list(
  name = "factorial", when = "stage", n_stages = 1, own_safety = FALSE, two_drug = TRUE,
  tune_grid = list(list(n_stages = 1)),
  init = function(cfg) list(),
  next_dose = function(obs, state, n_next, cfg) {
    L <- as.matrix(cfg$levels2)[, 1:2, drop = FALSE]
    o <- order(rowSums(L), abs(L[, 1] - L[, 2]), L[, 1])
    nb <- ceiling(n_next / nrow(L))
    idx <- unlist(c(list(o), lapply(seq_len(max(0, nb - 1)), function(b) sample.int(nrow(L)))))[seq_len(n_next)]
    list(dose = L[idx, , drop = FALSE], state = state)
  },
  recommend = function(obs, state, cfg) {
    L <- as.matrix(cfg$levels2)[, 1:2, drop = FALSE]
    open <- cfg$open2 %||% cfg$open %||% rep(TRUE, nrow(L))
    ob <- obs[obs$observed & !is.na(obs$y), , drop = FALSE]
    d1 <- ifelse(ob$placebo, 0, ob$dose); d2 <- ifelse(ob$placebo, 0, ob$dose2)
    X <- cbind(1, d1, d2, d1 * d2)
    f <- tryCatch(suppressWarnings(glm.fit(X, ob$y, family = binomial())), error = function(e) NULL)
    if (is.null(f) || anyNA(f$coefficients)) return(list(dose = NA_real_, state = state))
    p <- plogis(cbind(1, L[, 1], L[, 2], L[, 1] * L[, 2]) %*% f$coefficients)
    o <- order(rowSums(L), abs(L[, 1] - L[, 2]), L[, 1])
    ok <- o[open[o] & p[o] >= cfg$p_goal - 1e-12]
    list(dose = if (length(ok)) as.numeric(L[ok[1], ]) else NA_real_, state = state)
  }
)
