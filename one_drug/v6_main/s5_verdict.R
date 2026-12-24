## s5_verdict.R -- step 1, step 2 and step 6 for the 23 one-drug kinds. Input: out/summary_v6*.rds and out/scored_rc*.rds (tag "_final" once
## one_drug/v6_bqd_continual is merged, else the V3 values of bqd and continual), out/reps/*.rds. Output (tag appended):
##   out/verdict_long*.csv  one row per kind x adaptive design x fixed design: d, m, tau2, n, mean over tunings, df, crit, interval
##   out/verdict_design*.csv one row per kind x design: setting, c, correct selection, d and m against F1/F2/F1L, smallest lower
##                          end, eligible, better, first step, recommended
##   out/verdict_kind*.csv  one row per kind: better designs, first step, recommendation, V5 verdict, changed by which rule
## Usage: Rscript --no-init-file s5_verdict.R [tag=_final]
source("one_drug/v6_main/lib_v6a.R")
a <- commandArgs(TRUE); tag <- sub("^tag=", "", c(grep("^tag=", a, value = TRUE), "tag=")[1])
w <- readRDS(file.path(OUTA, sprintf("summary_v6a%s.rds", tag))); Y <- readRDS(file.path(OUTA, sprintf("scored_rc%s.rds", tag)))
rp <- function(cid, rn) { f <- file.path(OUTA, "reps", paste0(cid, "_", rn, ".rds")); if (file.exists(f)) readRDS(f) else NULL }
v5 <- read.csv(file.path(OD5, "out/o10_widened.csv"), stringsAsFactors = FALSE)
L <- list(); DS <- list(); KD <- list()
for (cid in CELLS$cell_id) { x <- w[w$cell_id == cid, ]; YY <- Y[[cid]]; K <- sum(!x$rule %in% c("F1", "F1L")); z <- qnorm(1 - 0.025 / K); el <- setNames(x$eligible, x$rule)
  fx <- FIXED6[el[FIXED6]]; rf <- lapply(setNames(FIXED6, FIXED6), rp, cid = cid)
  for (ad in setdiff(x$rule, FIXED6)) { q <- lapply(setNames(FIXED6, FIXED6), function(f) dm6(YY[[ad]], YY[[f]])); screen <- all(vapply(fx, function(f) q[[f]][["d"]] - z * q[[f]][["m"]] > 0, TRUE)); ra <- rp(cid, ad)
    if (screen && is.null(ra)) cat("WARNING: repeated tunings missing for", cid, ad, "\n")
    for (f in FIXED6) { d <- q[[f]][["d"]]; m <- q[[f]][["m"]]; dr <- NULL
      if (!is.null(ra) && !is.null(rf[[f]])) { stopifnot(identical(ra$y[[1]], YY[[ad]]), identical(rf[[f]]$y[[1]], YY[[f]])); n <- min(length(ra$y), length(rf[[f]]$y)); dr <- vapply(seq_len(n), function(i) mean(ra$y[[i]] - rf[[f]]$y[[i]]), 1) }
      t2 <- if (is.null(dr)) NA else var(dr); tc <- if (is.null(dr)) c(df = NA, crit = NA) else tcrit6(m^2, t2, length(dr), K); h <- tc[["crit"]] * sqrt(m^2 + t2)
      L[[length(L) + 1L]] <- data.frame(cell_id = cid, rule = ad, versus = f, elig = el[[ad]], elig_fixed = el[[f]], K = K, n_pairs = length(YY[[ad]]), diff = d, mcse = m, lo_tau0 = d - z * m, screened = screen,
        n_tunings = if (is.null(dr)) NA else length(dr), mean_diff = if (is.null(dr)) NA else mean(dr), min_diff = if (is.null(dr)) NA else min(dr), max_diff = if (is.null(dr)) NA else max(dr), tau2 = t2, tau = sqrt(t2),
        df = tc[["df"]], crit = tc[["crit"]], lower = d - h, upper = d + h) } } }
L <- do.call(rbind, L); rownames(L) <- NULL
for (cid in CELLS$cell_id) { x <- w[w$cell_id == cid, ]; YY <- Y[[cid]]; el <- setNames(x$eligible, x$rule); l <- L[L$cell_id == cid, ]
  bt <- vapply(x$rule, function(r) { q <- l[l$rule == r & l$elig_fixed, ]; !r %in% FIXED6 && el[[r]] && q$screened[1] && isTRUE(all(q$lower > 0)) }, TRUE)
  low <- vapply(x$rule, function(r) { q <- l[l$rule == r & l$elig_fixed, ]; if (nrow(q) && !anyNA(q$lower)) min(q$lower) else NA_real_ }, 1)
  first <- function(set) { s <- x$rule[x$rule %in% set & x$eligible]; b <- s[which.max(x$primary[match(s, x$rule)])]; k <- vapply(s, function(r) r == b || { q <- dm6(YY[[r]], YY[[b]]); q[["d"]] - 1.96 * q[["m"]] > -0.03 }, TRUE); list(best = b, rec = s[k]) }
  s1 <- first(setdiff(x$rule, "F1L")); s1L <- first(x$rule); fin <- intersect(s1$rec, x$rule[bt]); finL <- intersect(s1L$rec, x$rule[bt]); if (!length(fin)) fin <- "F1"; if (!length(finL)) finL <- "F1"
  g <- function(f, k) vapply(x$rule, function(r) { q <- l[l$rule == r & l$versus == f, k]; if (length(q)) q else if (r == f) NA_real_ else { z <- dm6(YY[[r]], YY[[f]]); if (k == "diff") z[["d"]] else z[["m"]] } }, 1)
  DS[[cid]] <- data.frame(cell_id = cid, N = x$N, ratio = x$ratio, policy = x$policy, lim = x$lim, tox_ratio = x$tox_ratio, n_levels = x$n_levels, rule = x$rule, learn_name = x$learn_name, variant = x$variant, c = num17(x$c), status = x$status, primary = x$primary, primary_mcse = x$primary_mcse,
    d_F1 = g("F1", "diff"), mcse_F1 = g("F1", "mcse"), d_F2 = g("F2", "diff"), mcse_F2 = g("F2", "mcse"), d_F1L = g("F1L", "diff"), mcse_F1L = g("F1L", "mcse"), max_false_held = x$max_false_held, unsafe_curves = x$unsafe_curves, duration = x$duration, meetings = x$meetings,
    eligible = x$eligible, lowest_lower = low, better = bt, step1 = x$rule %in% s1$rec, best = x$rule == s1$best, recommended = x$rule %in% fin, row.names = NULL)
  o <- v5[v5$cell == cid & v5$adaptive & v5$eligible, ]; KD[[cid]] <- data.frame(cell_id = cid, N = x$N[1], ratio = x$ratio[1], policy = x$policy[1], lim = x$lim[1], tox_ratio = x$tox_ratio[1], n_levels = x$n_levels[1], better = paste(x$rule[bt], collapse = "+"),
    best = s1$best, step1 = paste(s1$rec, collapse = "+"), recommended = paste(fin, collapse = "+"), step1_with_F1L = paste(s1L$rec, collapse = "+"), recommended_with_F1L = paste(finL, collapse = "+"), better_v5 = paste(o$design[o$better_bonf == "yes"], collapse = "+")) }
DS <- do.call(rbind, DS); KD <- do.call(rbind, KD)
## which rule changes a V5 verdict: each rule applied alone to the V5 verdict (V5: against F1, variance by number of patients, normal quantile)
v5$key <- paste(v5$cell, v5$design); L$key <- paste(L$cell_id, L$rule); t5 <- setNames(v5$tau2, v5$key); z5 <- setNames(v5$z, v5$key)
alone <- function(k) { q <- L[L$key == k & L$elig_fixed, ]; q1 <- q[q$versus == "F1", ]; t <- t5[[k]]; z <- z5[[k]]; o <- v5[v5$key == k, ]
  c(V5 = o$lower > 0, D5 = q1$diff - z * sqrt(q1$mcse^2 + t) > 0, D1 = all(q$diff - z * sqrt(q$mcse^2 + t) > 0), D2 = if (is.na(q1$lower)) NA else q1$lower > 0, all = all(!is.na(q$lower)) && all(q$lower > 0)) }
kk <- unique(c(v5$key[v5$adaptive & v5$eligible & v5$better_bonf == "yes"], paste(DS$cell_id, DS$rule)[DS$better])); AL <- as.data.frame(t(vapply(kk, alone, c(V5 = NA, D5 = NA, D1 = NA, D2 = NA, all = NA)))); AL <- cbind(key = kk, AL)
write.csv(L[, names(L) != "key"], file.path(OUTA, sprintf("verdict_long%s.csv", tag)), row.names = FALSE); write.csv(DS, file.path(OUTA, sprintf("verdict_design%s.csv", tag)), row.names = FALSE)
write.csv(KD, file.path(OUTA, sprintf("verdict_kind%s.csv", tag)), row.names = FALSE); write.csv(AL, file.path(OUTA, sprintf("verdict_changes%s.csv", tag)), row.names = FALSE)
options(width = 230); print(KD[, c("cell_id", "better", "better_v5", "best", "step1", "recommended", "step1_with_F1L", "recommended_with_F1L")], row.names = FALSE)
q <- L[!is.na(L$tau2), ]; q[, c("diff", "mcse", "mean_diff", "min_diff", "max_diff", "tau", "lower", "upper")] <- round(q[, c("diff", "mcse", "mean_diff", "min_diff", "max_diff", "tau", "lower", "upper")], 4); q$df <- round(q$df, 1); q$crit <- round(q$crit, 2)
print(q[, c("cell_id", "rule", "versus", "elig", "diff", "mcse", "n_tunings", "mean_diff", "min_diff", "max_diff", "tau", "df", "crit", "lower", "upper")], row.names = FALSE); print(AL, row.names = FALSE)
cat("kinds with a better adaptive design:", sum(KD$better != ""), "| adaptive recommended", sum(KD$recommended != "F1"), "| fixed recommended", sum(KD$recommended == "F1"), "| V5 better", sum(KD$better_v5 != ""), "| final differs with F1L in the first step", sum(KD$recommended != KD$recommended_with_F1L), "\n")
