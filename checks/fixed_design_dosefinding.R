## fixed_design_dosefinding.R -- the fixed design of one drug against DoseFinding::MCPMod (Section S5 of the supplement).
## The trial engine runs each trial. The data that it hands to the fixed design at the end are kept, and the dose is selected
## a second time by MCPMod and a few lines written for this check. MCPMod starts from the same random-number state as the
## fixed design, because the p-values of the trend test are computed by randomized integration. Neither computation applies
## the minimum number of observed patients. Trials of 100 patients without outcome delay, Scenarios 0 and 1.
## Usage, from the repository root: Rscript checks/fixed_design_dosefinding.R [trials per scenario, default 2000]   (some minutes)
a <- commandArgs(TRUE); R <- if (length(a)) as.integer(a[1]) else 2000L
source("engine/drugs/lib_v2.R"); source("engine/drugs/rules_fixed_v2.R")
LEV <- c(0.2, 0.4, 0.6, 0.8, 1.0); FIRST <- 20261206L + 7000000L
kept <- NULL; state0 <- NULL; spy <- rule_A_F1
spy$recommend <- function(obs, state, cfg) { kept <<- obs; if (is.null(state0)) state0 <<- .Random.seed; rule_A_F1$recommend(obs, state, cfg) }

separate <- function(o) {                         # selected dose, or NA
  given <- o$dose[!o$placebo]; o <- o[o$observed, ]; d <- ifelse(o$placebo, 0, o$dose); D <- sort(unique(d))
  if (length(D) < 3 || D[1] != 0) return(NA)
  n <- as.vector(table(d)); x <- as.vector(tapply(o$y, d, sum)); edge <- x == 0 | x == n        # 0.5 is added where all or none respond
  x <- x + 0.5 * edge; n <- n + edge; p <- x / n
  m <- suppressWarnings(suppressMessages(DoseFinding::MCPMod(D, qlogis(p), S = diag(1 / (n * p * (1 - p))), type = "general", alpha = 0.025,
    selModel = "aveAIC", Delta = 0.2, bnds = DoseFinding::defBnds(max(D)), models = DoseFinding::Mods(linear = NULL, emax = 0.2,
    sigEmax = c(0.5, 3), quadratic = -0.7, placEff = qlogis(0.3), maxEff = qlogis(0.5) - qlogis(0.3), doses = D))))
  if (!length(m$mods)) return(NA)                 # trend test not significant
  P <- sapply(m$mods, function(f) predict(f, predType = "ls-means", doseSeq = LEV))
  fit <- plogis(drop(P %*% m$selMod[colnames(P)]))
  ## open doses: a posterior probability above 0.80 of a toxicity above 0.30, with 3 or more patients, closes the dose and all above it,
  ## and no dose is more than one level above the highest dose given (0.6 counts as given)
  t <- o[!o$placebo, ]
  bad <- vapply(LEV, function(l) { k <- abs(t$dose - l) < 1e-9
    sum(k) >= 3 && pbeta(0.3, 0.5 + sum(t$tox[k]), 0.5 + sum(k) - sum(t$tox[k]), lower.tail = FALSE) > 0.8 }, TRUE)
  k <- which(fit >= 0.5 & cumsum(bad) == 0 & LEV <= max(0.6, given) + 0.2 + 1e-9)
  if (length(k)) LEV[k[1]] else NA
}
ok <- TRUE
for (sc in c("S0", "S1")) {
  M <- t(vapply(FIRST + seq_len(R), function(seed) {
    cfg <- default_cfg_A2(N = 100, ratio = 0); cfg$eligibility <- FALSE; state0 <<- NULL
    h <- run_trial_v2(spy, get_truth_v2(sc), cfg, seed); assign(".Random.seed", state0, globalenv())
    c(if (h$sel) h$rec1 else NA_real_, as.numeric(separate(kept))) }, c(0, 0)))
  same <- (is.na(M[, 1]) & is.na(M[, 2])) | (!is.na(M[, 1]) & !is.na(M[, 2]) & abs(M[, 1] - M[, 2]) < 1e-9); same[is.na(same)] <- FALSE
  cat(sprintf("Scenario %s: the fixed design selects a dose in %.4f of %d trials, the separate computation in %.4f, same outcome in %d\n",
              sub("S", "", sc), mean(!is.na(M[, 1])), R, mean(!is.na(M[, 2])), sum(same))); ok <- ok && all(same)
}
quit(status = if (ok) 0 else 1)
