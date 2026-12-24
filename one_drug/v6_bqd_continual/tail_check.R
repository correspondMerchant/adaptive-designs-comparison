## tail_check.R -- the 100,000-draw statistic where the cutoffs lie: saved A16 final data (reporting curves), statistic 0.999 to 0.99999.
## fast sampler 1e7 draws, R's own rbeta (bqd_an6) 2e6 draws; exact two-sided binomial test of the counts of draws below, given their sum.
source("one_drug/v6_bqd_continual/lib_v6.R")
ce <- cells3(); ce <- ce[ce$cell_id == "A16", ]; h <- readRDS(file.path(OUT6, "tune/chosen_v6.rds")); h <- h[h$cell_id == "A16" & h$rule == "bqd", ]
r <- readRDS(file6("rep", ce$runkey, "bqd", h$learn, "RC")); s <- apply(r$st[, 3:4, ], 1, function(x) if (all(is.na(x))) NA else max(x, na.rm = TRUE))
i <- which(!is.na(s) & s >= 0.999 & s < 0.99999)[1:60]; ru <- load_rule3("bqd"); e <- environment(ru$recommend); cfg <- cfg3(ce); cfg$tune <- S6$bqd$learn[[h$learn]]; M <- NULL
rc <- ru$recommend; ru$recommend <- function(obs, state, cfg) { z <- rc(obs, state, cfg); a <- e$bqd2_analyse(obs, cfg)$an; M <<- cbind(a$aT, a$bT, a$aE0, a$bE0, a$aE1, a$bE1) + 0; z }
o <- t(vapply(i, function(k) { run_trial_v2(ru, random_truth(BASE_RC3 + k + 9e6), cfg, BASE3_RC + k); f <- .Call("poc6", M, 1e7, sample.int(2e9, 1)); set.seed(k)
  q <- sum(vapply(1:10, function(b) { w <- .Call("bqd_an6", M, 200000L, 0.3)[[2]]; min(colSums(!(w[, -1] > w[, 1]))) }, 1)); a <- round((1 - f) * 1e7); c(s[k], a, q, binom.test(a, a + q, 1e7 / 1.2e7)$p.value) }, numeric(4)))
cat(sprintf("tail check: %d data sets, share of draws below: fast %.4g, R %.4g; ratio %.4f (SE %.4f)\n", nrow(o), sum(o[, 2]) / 1e7 / nrow(o), sum(o[, 3]) / 2e6 / nrow(o), sum(o[, 2]) / 5 / sum(o[, 3]), sqrt(1 / sum(o[, 2]) + 1 / sum(o[, 3]))))
cat(sprintf("smallest P %.4f, share below 0.05 %.3f, KS test of uniform P %.3f\n", min(o[, 4]), mean(o[, 4] < 0.05), suppressWarnings(ks.test(o[, 4], "punif")$p.value)))
z <- (1e5 * (1 - o[, 1]) - o[, 2] / 100) / sqrt(o[, 2] / 100); cat(sprintf("saved statistic (1e5 draws) against 1e7 draws: z mean %.2f sd %.2f\n", mean(z), sd(z)))
