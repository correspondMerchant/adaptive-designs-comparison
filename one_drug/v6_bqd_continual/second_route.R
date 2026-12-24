## second_route.R -- headline numbers again without lib_v6.R's scoring: plain loops over the saved statistics, own cut-off search on a sorted
## list of every distinct threshold, and (part B) trials rerun with the V3 engine in R (run_trial_v2) and, for bqd, R's own 100,000 draws.
## Usage: second_route.R cell:rule... [n=150]
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); it <- strsplit(strsplit(a[1], ",")[[1]], ":"); n <- as.integer(sub("n=", "", c(grep("^n=", a, value = TRUE), "n=150")[1])); cl <- cells3(); ch <- readRDS(file.path(OUT6, "tune/chosen_v6.rds"))
sm <- read.csv(file.path(OUT6, a[2])); pr <- read.csv(file.path(OUT6, sub("summary", "paired", a[2])))
stat <- function(rn, r, i, v) { s <- r$st[i, , ]; o <- r$lev[i, 4, ]; x <- switch(rn, bqd = s[v + 2, ], continual = s[1, ], bsaL = ifelse(s[4, ] > 0, pnorm(s[3, ] / s[4, ]), ifelse(s[3, ] >= 0, 1, 0))); x[o == 0] <- NA; x }
sel <- function(rn, x, c) { k <- if (rn == "bqd") which(x > c) else if (rn == "continual") which(x >= 0.5 + c - 1e-9) else which(x >= c - 1e-13); if (rn == "bqd" && c <= 0) k <- which(!is.na(x)); if (length(k)) min(k) else 0 }
for (z in it) { ce <- cl[cl$cell_id == z[1], ]; rn <- z[2]; h <- ch[ch$cell_id == z[1] & ch$rule == rn, ]; rd <- function(ph, g) readRDS(file6(ph, ce$runkey, rn, h$learn, g))
  F <- vapply(SETA3_NULLSET, function(g) { r <- rd("tune", g); mean(vapply(1:1000, function(i) sel(rn, stat(rn, r, i, h$variant), h$c) > 0, TRUE)) }, 1)
  r <- rd("rep", "RC"); g <- which(vapply(1:5000, function(k) !is.na(truth_info(random_truth(BASE_RC3 + k + 9e6), r$levels)$goal_i), TRUE))
  y <- vapply(g, function(i) { j <- sel(rn, stat(rn, r, i, h$variant), h$c); if (!j) return(0); t <- random_truth(BASE_RC3 + i + 9e6); d <- r$levels[j]; p <- t$p_resp(d); as.numeric(p >= 0.5 - 1e-9 && p <= 0.6 + 1e-9 && t$p_tox(d) <= 0.3 + 1e-12) }, 1)
  f <- readRDS(job_out3(file.path(OD3, "out"), "rep", ce$runkey, "F1", 1, "RC")); hf <- ch[ch$cell_id == z[1] & ch$rule == "F1", ]
  yf <- vapply(g, function(i) { s <- f$st[i, hf$variant, ]; s[f$lev[i, 4, ] == 0] <- NA; k <- which(s >= 0.5 + hf$c - 1e-12); if (length(k)) as.numeric(f$lev[i, 1, min(k)] == 1) else 0 }, 1)
  s <- sm[sm$cell_id == z[1] & sm$rule == rn, ]; p <- pr[pr$cell_id == z[1] & pr$rule == rn & pr$versus_rule == "F1", ]
  cat(sprintf("%s %s: false selection %.3f/%.3f/%.3f (file max %.3f); correct %.6f (file %.6f); minus F1 %+.6f (file %+.6f), MCSE %.6f (file %.6f)\n", z[1], rn, F[1], F[2], F[3], h$maxF, mean(y), s$primary, mean(y - yf), p$d_primary, sd(y - yf) / sqrt(length(y)), p$d_primary_mcse))
  ## part B: the R engine
  ru <- load_rule3(base6(rn)); e <- environment(ru$recommend); cfg <- cfg3(ce); cfg$tune <- S6[[rn]]$learn[[h$learn]]; pc <- NA
  if (rn == "bqd") { rc <- ru$recommend; ru$recommend <- function(obs, state, cfg) { q <- rc(obs, state, cfg); pc <<- NA; if (any(!is.na(q$v3stat))) { cf <- cfg; cf$tune$n_post <- 1e5; M <- e$bqd2_analyse(obs, cf)$an$MU; pc <<- max(colMeans(M[, -1] > M[, 1])) }; q } }
  if (rn == "continual" && isTRUE(cfg$tune$start_draw)) { nd <- ru$next_dose; ru$next_dose <- function(obs, state, n_next, cfg) { if (is.null(obs) || !nrow(obs) || any(obs$observed & !is.na(obs$y)) || all(obs$placebo)) return(nd(obs, state, n_next, cfg))
      o <- e$ms2_opt(cfg, e$TUNE_DEFAULT_CONTINUAL); w <- e$ms2_window(e$ms2_tried(obs, o), e$ms2_start_index(cfg, o), length(o$levels)); k <- which(o$open); u <- e$ms2_util(e$ms2_fit(numeric(0), integer(0), o$model, o$pseudo[1]), o$levels[k], cfg, o)
      j <- min(max(k[e$ms_softmax_draw(u, 69 * o$eff_score)], w[1]), w[2]); list(dose = rep(o$levels[e$ms2_to_open(j, o)], n_next), state = state) } }
  le <- if (rn == "bsaL") { q <- load_rule3("stagewise"); q$make(modifyList(q$defaults, list(n_stages = 2, spread = 0))) }; if (rn == "bsaL") { rb <- ru$recommend; ru$recommend <- function(obs, state, cfg) { q <- rb(obs, state, cfg); cfg$tune <- NULL; pc <<- if (isTRUE(state$stopped)) NULL else le$recommend(obs, NULL, cfg)$v3stat; q } }
  bad <- 0; dif <- 0; ii <- g[round(seq(1, length(g), length.out = n))]
  for (i in ii) { x <- run_trial_v2(ru, random_truth(BASE_RC3 + i + 9e6), cfg, BASE3_RC + i); st <- attr(x, "v3stat"); old <- r$st[i, 1:2, ]; if (rn != "bsaL") { u <- st[1:2, ]; u[is.na(u)] <- -9; old[is.na(old)] <- -9; bad <- bad + any(u != old) } else if (!is.null(pc)) { u <- pc; w <- r$st[i, 3:4, ]; u[is.na(u)] <- -9; w[is.na(w)] <- -9; bad <- bad + any(u != w) }
    if (rn == "bqd" && !is.na(pc)) dif <- max(dif, abs(pc - max(r$st[i, 3:4, ], na.rm = TRUE)) / sqrt(max(pc * (1 - pc), 1e-5) * 2 / 1e5)) }
  cat(sprintf("   rerun with the R engine: %d trials, %d with other statistics%s\n", length(ii), bad, if (rn == "bqd") sprintf(", largest standardized difference of the 100,000-draw statistic %.2f", dif) else "")) }
