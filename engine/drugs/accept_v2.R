## accept_v2.R -- acceptance checks of the Set A trial engine, version 2. Prints ACCEPT lines; writes
## engine/drugs/<out>/accept_v2.csv and accept_v2.rds.
##  (V2.1: A1/A1b compare the selection rate (main measure) and the confirmed go rate.)
##  A1. F1 false go under S0 (N = 100, ratio 0, continue; R trials through run_trial_v2) against a separate simple
##      computation that does not use the engine or the rule objects: the same patients (same seeds, same
##      common random numbers U[i, ] = runif(3 N) rows) re-simulated by a stripped-down loop of F1 (blocks of the 5
##      levels, first block increasing, later blocks sampled from set.seed(seed + 1e6); shared safety rule
##      re-coded; MCP-Mod through DoseFinding::MCPMod (the package's own wrapper, with its default model fitting)
##      instead of rules_fixed_v2.R's code; go test re-coded). Target: |difference| within 2 MCSE (unpaired MCSE of
##      the difference); the trial-by-trial agreement is also reported.
##  A2. MCP-Mod type I error under S0: share of trials with a significant MCP test (info_mcp_sig) in F1 at N = 100
##      and N = 200, no safety closures (shared rule off, so allocation is exactly equal) and ratio 0. Reported
##      against 0.025 (the test is asymptotic on 16-32 patients per arm, so small deviations are expected).
##  A3. F1 and F2 timing: ms per trial on one core (S1, N = 100, ratio 0.25, continue).
## Usage: Rscript --no-init-file engine/drugs/accept_v2.R [R=2000] [R2=4000] [cores=3] [out=out_v2_1]
source("engine/drugs/lib_v2.R")
source(file.path(SETA_V2, "rules_fixed_v2.R"))
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
R <- as.integer(arg("R", 2000)); R2 <- as.integer(arg("R2", 4000)); cores <- min(16L, as.integer(arg("cores", 3)))
BASE <- 20261206L + 7000000L
OUTD <- file.path(SETA_V2, arg("out", "out_v2_1")); dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
out <- list()

## ---------------- A1: separate simple computation of F1 under S0
simple_F1 <- function(seed, N = 100, pf = function(d) rep(0.30, length(d))) {
  lev <- c(0.2, 0.4, 0.6, 0.8, 1.0); pr <- pf(0)
  ptox <- function(d) plogis(qlogis(0.05) + (qlogis(0.30) - qlogis(0.05)) / 0.95 * d)
  set.seed(seed); U <- matrix(runif(3 * N), N, 3, byrow = TRUE)
  set.seed(seed + 1e6)
  pl <- (1:N) %% 5 == 0; dropo <- U[, 3] < 0.10
  nr <- sum(!pl); nb <- ceiling(nr / 5)
  plan <- unlist(c(list(lev), lapply(seq_len(nb - 1), function(b) lev[sample.int(5)])))[1:nr]
  d <- numeric(N); y <- integer(N); tx <- integer(N); k <- 0; hi <- 3; closed <- rep(FALSE, 5); n <- 0
  for (i in 1:N) {
    if (pl[i]) { d[i] <- 0; y[i] <- U[i, 1] < pr; tx[i] <- U[i, 2] < ptox(0); n <- i; next }
    k <- k + 1
    seen <- which(!pl[seq_len(i - 1)] & !dropo[seq_len(i - 1)])        # ratio 0: all earlier outcomes known
    for (j in 1:5) {
      w <- seen[abs(d[seen] - lev[j]) < 1e-9]
      if (!closed[j] && length(w) >= 3 &&
          1 - pbeta(0.30, 0.5 + sum(tx[w]), 0.5 + length(w) - sum(tx[w])) > 0.80) closed[j:5] <- TRUE
    }
    open <- !closed & seq_len(5) <= hi + 1
    if (!any(open)) break
    j <- match(plan[k], lev); if (!open[j]) j <- max(which(open[seq_len(j)]))
    d[i] <- lev[j]; hi <- max(hi, j)
    y[i] <- U[i, 1] < pf(d[i]); tx[i] <- U[i, 2] < ptox(d[i]); n <- i
  }
  use <- which(seq_len(N) <= n & !dropo)
  dd <- d[use]; yy <- y[use]
  doses <- sort(unique(dd))
  ok <- FALSE; sig <- FALSE; rec <- NA
  if (length(doses) >= 3 && 0 %in% doses) {
    nn <- as.numeric(table(factor(dd, doses))); xx <- as.numeric(tapply(yy, factor(dd, doses), sum))
    ed <- xx == 0 | xx == nn; p <- ifelse(ed, (xx + 0.5) / (nn + 1), xx / nn); ne <- ifelse(ed, nn + 1, nn)
    mu <- qlogis(p); S <- diag(1 / (ne * p * (1 - p)), length(doses))
    mods <- DoseFinding::Mods(linear = NULL, emax = 0.2, sigEmax = c(0.5, 3), quadratic = -0.7,
                              placEff = qlogis(0.3), maxEff = qlogis(0.5) - qlogis(0.3), doses = doses)
    mm <- suppressWarnings(DoseFinding::MCPMod(doses, mu, S = S, models = mods, type = "general",
                                               alpha = 0.025, selModel = "aveAIC", Delta = 0.2,
                                               bnds = DoseFinding::defBnds(1)))
    pv <- attr(mm$MCTtest$tStat, "pVal"); sig <- any(pv < 0.025)
    if (sig && length(mm$mods)) {
      w <- attr(mm$selMod, "weights") %||% setNames(1, names(mm$mods)[1])
      fit <- Reduce(`+`, lapply(names(w), function(m) w[[m]] * as.numeric(predict(mm$mods[[m]], predType = "ls-means", doseSeq = lev))))
      ## closure at the end with all outcomes
      seen <- which(!pl[1:n] & !dropo[1:n])
      for (j in 1:5) { w2 <- seen[abs(d[seen] - lev[j]) < 1e-9]
        if (!closed[j] && length(w2) >= 3 && 1 - pbeta(0.30, 0.5 + sum(tx[w2]), 0.5 + length(w2) - sum(tx[w2])) > 0.80) closed[j:5] <- TRUE }
      openE <- !closed & seq_len(5) <= hi + 1
      cand <- which(openE & plogis(fit) >= 0.5)
      if (length(cand)) rec <- lev[cand[1]]
    }
  }
  if (!is.na(rec)) {
    a <- use[d[use] == rec & !pl[use]]; b <- use[pl[use]]
    pa <- mean(y[a]); pb <- mean(y[b]); pp <- mean(y[c(a, b)])
    se <- sqrt(pp * (1 - pp) * (1 / length(a) + 1 / length(b)))
    ok <- length(a) > 0 && length(b) > 0 && se > 0 && (pa - pb) / se > qnorm(0.975)
  }
  c(go = ok, sig = sig, rec = rec)
}

## A1 / A1b compare the main measure (selection = recommend gives a level,) and the
## secondary confirmed go (selection AND the concurrent-placebo test).
cmp <- function(lbl, h, sm, R, t0, scen) {
  rows <- list()
  for (m in c("sel", "cgo")) {
    hv <- as.numeric(if (m == "sel") h$sel else h$cgo)
    sv <- as.numeric(if (m == "sel") !is.na(sm[, "rec"]) else sm[, "go"])
    se_d <- sqrt(var(hv) / R + var(sv) / R); z <- if (se_d > 0) abs(mean(hv) - mean(sv)) / se_d else 0
    ag <- mean(hv == sv)
    agr <- mean((is.na(h$rec1) & is.na(sm[, "rec"])) | (!is.na(h$rec1) & !is.na(sm[, "rec"]) &
                abs(h$rec1 - sm[, "rec"]) < 1e-9))
    nm <- if (m == "sel") "selection" else "confirmed go"
    cat(sprintf("ACCEPT %s F1 %s %s rate: harness %.4f (mcse %.4f), separate %.4f (mcse %.4f), |diff|/se %.2f -> %s; trial agreement %.4f, level %.4f (R = %d, %.0f s)\n",
                lbl, scen, nm, mean(hv), sd(hv) / sqrt(R), mean(sv), sd(sv) / sqrt(R), z, if (z <= 2) "PASS" else "FAIL",
                ag, agr, R, proc.time()[[3]] - t0))
    rows[[m]] <- data.frame(check = sprintf("%s F1 %s %s rate vs separate computation", lbl, scen, nm), target = mean(sv),
      target_mcse = sd(sv) / sqrt(R), harness = mean(hv), harness_mcse = sd(hv) / sqrt(R), z = z,
      result = if (z <= 2) "PASS" else "FAIL", R = R,
      note = sprintf("trial agreement %.4f, recommended level %.4f, MCP sig %.4f", ag, agr,
                     mean(h$info_mcp_sig == as.logical(sm[, "sig"]))))
  }
  do.call(rbind, rows)
}
t0 <- proc.time()[[3]]
cfg <- default_cfg_A2(N = 100, ratio = 0, policy = "continue")
rc <- run_cell_v2(rule_A_F1, function(s) get_truth_v2("S0"), cfg, BASE + seq_len(R), cores)
sm <- do.call(rbind, parallel::mclapply(BASE + seq_len(R), function(s) simple_F1(s), mc.cores = cores))
out$A1 <- cmp("A1", rc$res, sm, R, t0, "S0 (false)")

## A1b: the same cross-check under S1 (selection rate about 0.4, so the comparison has power)
t0 <- proc.time()[[3]]
s1f <- function(d) plogis(qlogis(0.30) + (qlogis(0.53) - qlogis(0.30)) / 0.6 * d)
rc <- run_cell_v2(rule_A_F1, function(s) get_truth_v2("S1"), default_cfg_A2(N = 100, ratio = 0), BASE + seq_len(R), cores)
sm1 <- do.call(rbind, parallel::mclapply(BASE + seq_len(R), function(s) simple_F1(s, pf = s1f), mc.cores = cores))
out$A1b <- cmp("A1b", rc$res, sm1, R, t0, "S1")

## ---------------- A2: MCP-Mod type I error under S0 (shared safety off)
for (n in c(100L, 200L)) {
  t0 <- proc.time()[[3]]
  cfg <- default_cfg_A2(N = n, ratio = 0); cfg$shared_safety <- FALSE
  rc <- run_cell_v2(rule_A_F1, function(s) get_truth_v2("S0"), cfg, BASE + 1e5 + seq_len(R2), cores)
  v <- as.numeric(rc$res$info_mcp_sig); e <- mean(v); se <- sd(v) / sqrt(length(v))
  fg <- mean(rc$res$false_sel); fgc <- mean(rc$res$false_cgo)
  cat(sprintf("ACCEPT A2 MCP type I error S0 N=%d (safety off): %.4f (mcse %.4f) vs nominal 0.025, z = %.2f; F1 false selection %.4f, false confirmed go %.4f (R = %d, %.0f s)\n",
              n, e, se, (e - 0.025) / se, fg, fgc, length(v), proc.time()[[3]] - t0))
  out[[paste0("A2_", n)]] <- data.frame(check = sprintf("A2 MCP-Mod type I error S0 N=%d, safety off", n), target = 0.025,
    target_mcse = NA, harness = e, harness_mcse = se, z = (e - 0.025) / se, result = "REPORT", R = length(v),
    note = sprintf("F1 false selection %.4f, false confirmed go %.4f", fg, fgc))
}
## with the shared safety rule on (main setting)
cfg <- default_cfg_A2(N = 100, ratio = 0)
rc <- run_cell_v2(rule_A_F1, function(s) get_truth_v2("S0"), cfg, BASE + 2e5 + seq_len(R2), cores)
v <- as.numeric(rc$res$info_mcp_sig)
cat(sprintf("ACCEPT A2b MCP type I error S0 N=100 (shared safety on): %.4f (mcse %.4f)\n", mean(v), sd(v) / sqrt(length(v))))
out$A2b <- data.frame(check = "A2b MCP-Mod type I error S0 N=100, safety on", target = 0.025, target_mcse = NA,
                      harness = mean(v), harness_mcse = sd(v) / sqrt(length(v)), z = (mean(v) - 0.025) / (sd(v) / sqrt(length(v))),
                      result = "REPORT", R = length(v), note = "")

## ---------------- A3: timing (single core)
for (rn in c("F1", "F2")) {
  rule <- get(paste0("rule_A_", rn)); tr <- get_truth_v2("S1")
  cfg <- default_cfg_A2(N = 100, ratio = 0.25)
  t0 <- proc.time()[[3]]
  rr <- lapply(1:200, function(r) run_trial_v2(rule, tr, cfg, BASE + 3e5 + r))
  ms <- (proc.time()[[3]] - t0) / 200 * 1000
  tr_ms <- mean(vapply(rr, function(x) x$t_rule, 1)) * 1000
  cfg60 <- default_cfg_A2(N = 60, ratio = 0.25)
  t0 <- proc.time()[[3]]; for (r in 1:200) run_trial_v2(rule, tr, cfg60, BASE + 3e5 + r)
  ms60 <- (proc.time()[[3]] - t0) / 200 * 1000
  cat(sprintf("ACCEPT A3 %s timing: %.1f ms per trial at N = 100 (rule calls %.1f ms), %.1f ms at N = 60, one core\n",
              rn, ms, tr_ms, ms60))
  out[[paste0("A3_", rn)]] <- data.frame(check = paste("A3 timing", rn), target = NA, target_mcse = NA, harness = ms,
    harness_mcse = NA, z = NA, result = "REPORT", R = 200, note = sprintf("rule %.1f ms; N=60 %.1f ms", tr_ms, ms60))
}
tab <- do.call(rbind, out)
write.csv(tab, file.path(OUTD, "accept_v2.csv"), row.names = FALSE)
saveRDS(list(tab = tab, base_seed = BASE, R = R, R2 = R2), file.path(OUTD, "accept_v2.rds"))
