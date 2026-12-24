# lib_tables_v4.R -- shared V4 summaries for the centers set:
# selection categories, paired differences from the fixed comparator with paired 95%, Bonferroni and max-t
# simultaneous 95% intervals (unrounded, 4 decimals in the CSVs), recommendations with several shortfall allowances.
# Sourced after common_v4.R.

# re-score the saved reporting chunks of one choice on one truth; returns the per-trial score table
rescore_v4 <- function(rd, ch, t, icc, dsg) {
  d <- DES_V3[[ch$design]]
  X <- read_runs_v3(rd, ch$design, ch$run, t)
  if (is.null(X)) stop("missing report rows ", rd, " ", ch$design, " ", t)
  sc <- score_v3(select_v3(d$kind, X$st, ch$opt, ch$c), X$rows, t, icc, dsg)
  attr(sc, "errors") <- X$errors; attr(sc, "n") <- X$n
  sc
}
# parts of a reporting truth: the random curves split into RAND (with a goal), RAND_null and the three strata
parts_v4 <- function(sc, t) if (t == "RCURVE") list(RAND = sc[sc$reachable, ], RAND_null = sc[!sc$reachable, ],
  RAND_below = sc[sc$stratum %in% "below", ], RAND_at = sc[sc$stratum %in% "at", ], RAND_above = sc[sc$stratum %in% "above", ]) else
  setNames(list(sc), t)

mm <- function(v) { v <- as.numeric(v); c(mean(v), if (length(v) > 1) sd(v) / sqrt(length(v)) else NA_real_) }
categories_v4 <- function(P) {
  out <- c(n = nrow(P))
  for (m in c("sel_none", "sel_short", "sel_correct", "sel_costly")) { s <- mm(P[[m]]); out[m] <- s[1]; out[paste0(m, "_mcse")] <- s[2] }
  out["sum4"] <- out["sel_none"] + out["sel_short"] + out["sel_correct"] + out["sel_costly"]
  out
}

# paired differences of every design in `labs` from `ref` on one part; per-trial indicator `meas`.
# A: named list design -> score table (same seeds). Returns one row per design with all three intervals.
maxt_crit_v4 <- function(R, level = 0.95, ndraw = 20000, seed = 1) {
  k <- ncol(R); if (k == 1) return(stats::qnorm(1 - (1 - level) / 2))
  e <- eigen(R, symmetric = TRUE); L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), k)
  set.seed(seed); Z <- matrix(stats::rnorm(ndraw * k), ndraw, k) %*% t(L)
  as.numeric(stats::quantile(apply(abs(Z), 1, max), level, type = 7))
}
paired_sim_v4 <- function(A, labs, ref, meas = "sel_correct", m_bonf = length(labs)) {
  B <- A[[ref]]; labs <- labs[vapply(labs, function(l) !is.null(A[[l]]), TRUE)]
  if (is.null(B) || !length(labs)) return(NULL)
  seeds <- B$seed
  for (l in labs) seeds <- intersect(seeds, A[[l]]$seed)
  yb <- as.numeric(B[[meas]][match(seeds, B$seed)])
  D <- sapply(labs, function(l) as.numeric(A[[l]][[meas]][match(seeds, A[[l]]$seed)]) - yb)
  D <- matrix(D, ncol = length(labs)); colnames(D) <- labs
  n <- nrow(D); mu <- colMeans(D); se <- apply(D, 2, sd) / sqrt(n)
  ok <- is.finite(se) & se > 0
  cz <- stats::qnorm(0.975); cb <- stats::qnorm(1 - 0.025 / max(1, m_bonf))
  cm <- if (sum(ok) >= 1) maxt_crit_v4(stats::cov2cor(stats::cov(D[, ok, drop = FALSE]) / n)) else NA_real_
  data.frame(rule = labs, ref = ref, measure = meas, n_pairs = n,
             mean_rule = vapply(labs, function(l) mean(as.numeric(A[[l]][[meas]][match(seeds, A[[l]]$seed)])), 0),
             mean_ref = mean(yb), diff = mu, mcse_paired = se,
             lo95 = mu - cz * se, hi95 = mu + cz * se, m_bonf = m_bonf, crit_bonf = cb, lo_bonf = mu - cb * se, hi_bonf = mu + cb * se,
             crit_maxt = cm, lo_maxt = mu - cm * se, hi_maxt = mu + cm * se, stringsAsFactors = FALSE, row.names = NULL)
}

# recommendation rule from a per-limit info table (one row per design) with columns
# rule, primary, shortfall, fsel_heldout, diff_best, diff_best_mcse, diff_fixed, diff_fixed_mcse; comparator `fixed`
rec_rule_v4 <- function(info, lim, allow = 0.05, fixed = "B2") {
  info$eligible <- info$fsel_heldout <= lim + 0.03
  best <- if (any(info$eligible)) info$rule[info$eligible][which.max(info$primary[info$eligible])] else NA
  info$best <- info$rule == best & !is.na(best)
  info$within_margin <- info$eligible & (info$best | (info$diff_best - 1.96 * info$diff_best_mcse > -0.03))
  sf <- info$shortfall[info$rule == fixed]
  info$shortfall_ok <- if (length(sf)) info$shortfall <= sf + allow + 1e-12 else NA
  info$recommended <- info$within_margin & info$shortfall_ok
  info$tradeoff <- info$within_margin & !info$shortfall_ok
  info$better_than_fixed <- info$rule != fixed & (info$diff_fixed - 1.96 * info$diff_fixed_mcse > 0)
  info$allowance <- allow
  info
}
rec_line_v4 <- function(R) {
  if (!any(R$eligible)) return("no design keeps false selection near the limit")
  o <- R[R$within_margin, ]; o <- o[order(o$meetings, -o$primary), ]
  sprintf("best %s; recommended {%s}; trade-off {%s}", paste(R$rule[R$best], collapse = ","),
          paste(o$rule[o$recommended], collapse = ","), paste(o$rule[o$tradeoff], collapse = ","))
}
f4 <- function(D) { for (nm in names(D)) if (is.numeric(D[[nm]])) D[[nm]] <- round(D[[nm]], 4); D }
