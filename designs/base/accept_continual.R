## Origin: ported from https://github.com/ISIDLSHTM/Model_Size_Selection (Python), MIT License, Copyright (c) 2022 ISIDLSHTM.
## Paper: Benest J et al. (2022), Vaccines 10:756. The full notice is in THIRD_PARTY_NOTICES.md.
## accept_continual.R -- acceptance test of continual.R in the paper's OWN setting (R0555, objective 2, n = 30).
## Target: PublishedData (MSS PublishedData/_PublishedData - Copy.db, extracted to continual_published_n30.csv by
##   sqlite3; 100 trials per scenario x 14 scenarios per approach). For the weighted efficacy model and the four
##   dose-selection methods (uniform 30, three-stage softmax, standard continual, balanced continual "_2"):
##   (a) mean average regret AR = U(d*) - mean realized utility (Figure 12 / Table 3 measure) and
##   (b) mean percentage simple regret PSR (Figure 10 measure), each averaged with equal weight over the 14
##   scenarios. PASS if every (a) is within 2 combined MCSE of the published value and the published AR ordering
##   uniform > three-stage > balanced > standard [paper L120, L126] is reproduced. (b) is reported, and also
##   required within 2 combined MCSE.
## Usage: Rscript --no-init-file designs/base/accept_continual.R [reps_per_scenario] [designs] [models]
##   default 100 reps, all four designs, weighted model. Base seed 20261206; trial seed = base + 1e5 * design index
##   + 1e3 * scenario index + rep.
RD <- "designs/base"
source(file.path(RD, "continual.R"))
suppressMessages(library(parallel))
a <- commandArgs(TRUE)
reps <- if (length(a) >= 1) as.integer(a[1]) else 100L
designs <- if (length(a) >= 2) strsplit(a[2], ",")[[1]] else c("uniform", "threestage", "standard", "balanced")
models <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else "weighted"
BASE <- 20261206
pub_id <- function(design, model) {
  pre <- c(saturating = "Sig", peaking = "Peak", weighted = "Weight")[[model]]
  switch(design,
    uniform = paste0(c(saturating = "Sig", peaking = "Peaking", weighted = "Weight")[[model]], "_Uniform_30"),
    threestage = paste0(pre, "_3_Stage_SoftMax"), standard = paste0(pre, "CRMExploit"),
    balanced = paste0(pre, "CRMBalanced_2"))
}
pub <- read.csv(file.path(RD, "continual_published_n30.csv"), stringsAsFactors = FALSE)
scn <- names(MS_SCEN)
rg <- t(sapply(MS_SCEN, ms_scen_range))
## published per-trial measures, recomputed with the same true-utility code (plot_objective_2.py L283-L303)
pub$true_u <- mapply(function(s, d) ms_true_util(MS_SCEN[[s]], d), pub$scenario_id, pub$pred_optimal)
pub$psr <- 100 * (1 - (pub$true_u - rg[pub$scenario_id, "min"]) / (rg[pub$scenario_id, "max"] - rg[pub$scenario_id, "min"]))
pub$ar <- rg[pub$scenario_id, "max"] - pub$average_utility
strat <- function(v, s) {                     # equal-weight mean over scenarios and its MCSE
  m <- tapply(v, s, mean); vv <- tapply(v, s, var); n <- tapply(v, s, length)
  c(mean = mean(m), se = sqrt(sum(vv / n)) / length(m))
}
jobs <- expand.grid(rep = seq_len(reps), sc = seq_along(scn), design = designs, model = models, stringsAsFactors = FALSE)
t0 <- proc.time()[["elapsed"]]
res <- mclapply(seq_len(nrow(jobs)), function(i) {
  j <- jobs[i, ]
  sd <- BASE + 1e5 * match(j$design, c("uniform", "threestage", "standard", "balanced")) + 1e3 * j$sc + j$rep
  tt <- proc.time()[["elapsed"]]
  r <- ms_paper_trial(MS_SCEN[[j$sc]], j$design, j$model, sd)
  cbind(j, scenario = scn[j$sc], seed = sd, r, sec = proc.time()[["elapsed"]] - tt)
}, mc.cores = 3)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) { cat("errors:", sum(bad), "\n"); print(res[[which(bad)[1]]]) }
res <- do.call(rbind, res[!bad])
el <- proc.time()[["elapsed"]] - t0
saveRDS(list(res = res, base_seed = BASE, reps = reps), file.path(RD, "accept_continual_out.rds"))
cat(sprintf("trials %d, wall %.0f s, mean sec/trial by design:\n", nrow(res), el))
print(round(tapply(res$sec, res$design, mean), 3))
out <- NULL
for (m in models) for (d in designs) {
  p <- pub[pub$approach_id == pub_id(d, m), ]
  o <- res[res$design == d & res$model == m, ]
  for (meas in c("ar", "psr")) {
    sp <- strat(p[[meas]], p$scenario_id); so <- strat(o[[meas]], o$scenario)
    z <- (so[["mean"]] - sp[["mean"]]) / sqrt(sp[["se"]]^2 + so[["se"]]^2)
    out <- rbind(out, data.frame(model = m, design = d, measure = meas, published = sp[["mean"]],
                                 pub_se = sp[["se"]], got = so[["mean"]], got_se = so[["se"]], z = z))
  }
}
print(format(out, digits = 4), row.names = FALSE)
for (m in models) {
  ar <- out[out$model == m & out$measure == "ar", ]
  pa <- setNames(ar$published, ar$design); ga <- setNames(ar$got, ar$design)
  if (all(c("uniform", "threestage", "standard", "balanced") %in% names(ga))) {
    ord <- c("uniform", "threestage", "balanced", "standard")
    okp <- all(diff(pa[ord]) < 0); okg <- all(diff(ga[ord]) < 0)
    cat(sprintf("AR ordering uniform > threestage > balanced > standard (%s): published %s, got %s\n", m, okp, okg))
  } else okg <- TRUE
  pass <- all(abs(out$z[out$model == m]) <= 2) && okg
  for (k in which(out$model == m & out$measure == "ar"))
    cat(sprintf("ACCEPT continual target=AR_%s_%s %.5f got=%.5f mcse=%.5f %s\n", m, out$design[k], out$published[k],
                out$got[k], sqrt(out$pub_se[k]^2 + out$got_se[k]^2), if (abs(out$z[k]) <= 2) "PASS" else "FAIL"))
  cat(sprintf("ACCEPT continual (overall, %s) %s\n", m, if (pass) "PASS" else "FAIL"))
}
