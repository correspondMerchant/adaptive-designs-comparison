## lib_v6a.R -- the main V6 run for one drug. Sources the fixed V5 trial engine
## (one_drug/v5/lib_v5.R, itself the V3 engine, rules, seeds and scoring) read only and adds:
##   - full-precision tuning: the cutoff stays a double from the tuning to the scoring and is saved in rds; it is
##     never read back from a csv file. Same search and same winner and fallback rules as tune_v3.R / tune_v4.R.
##   - repeated tunings: repetition r = 1..9 of a run key uses the seed offset BASE_OF(run key) + 1e6 r. Saved
##     repetitions (r = 1..5) of V4 (base 20e6), V5 (30e6, 40e6) and the independent recomputation (70e6) are used where they exist.
##   - outputs only under one_drug/v6_main/.
source("one_drug/v5/lib_v5.R")
SIM6 <- file.path(ROOT3, ".")
OA <- file.path(SIM6, "one_drug/v6_main"); OUTA <- file.path(OA, "out"); dir.create(OUTA, showWarnings = FALSE, recursive = TRUE)
OB <- file.path(SIM6, "one_drug/v6_bqd_continual")
LIM_UNSAFE <- 0.20; NTUNE <- 10L
FIXED6 <- c("F1", "F2", "F1L")
CELLS <- cells3()
RULES_OF <- function(cid) c(strsplit(CELLS$rules[CELLS$cell_id == cid], ";")[[1]], "F1L")

## ---------------------------------------------------------------- seeds of the repeated tunings
.BASES <- c(N60_r0.25_continue_t1_L5 = 30e6, N300_r0.25_continue_t1_L5 = 30e6, N100_r0.25_continue_t1_L5 = 20e6,
            N100_r0.25_pause_t1_L5 = 20e6, N200_r0.25_continue_t1_L5 = 40e6, N200_r0.5_continue_t1_L5 = 70e6,
            N200_r0.5_pause_t1_L5 = 70e6, N200_r0.25_pause_t1_L5 = 70e6, N100_r0.25_continue_t1_L10 = 70e6)
BASE_OF <- function(rk) if (rk %in% names(.BASES)) .BASES[[rk]] else 80e6
## tuning curves of (base, rep), cached here
tune_curves_rep4 <- function(nlev, rep = 0L) {
  if (rep == 0L) return(tune_curves_cached(nlev))
  f <- file.path(OUTA, "curves", sprintf("tune_curves_L%d_off%dM_rep%d.rds", as.integer(nlev), as.integer(REP_BASE5 / 1e6), as.integer(rep)))
  if (file.exists(f)) return(readRDS(f))
  lev <- .lev_of(nlev); off <- off_rep4(rep); ks <- integer(0); k <- 0L
  while (length(ks) < 1000L) { k <- k + 1L
    if (!is.na(truth_info(random_truth(BASE_RC3 + off + k + 8e6), lev)$goal_i)) ks <- c(ks, k) }
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(f, ".tmp", Sys.getpid()); saveRDS(ks, tmp); file.rename(tmp, f); ks
}

## ---------------------------------------------------------------- where trials are
## the fixed designs without an interim analysis do not pause: their trials of a paused kind are those of the
## continued kind with the same seeds
.alias <- function(rk, rn, r) { a <- sub("_pause_", "_continue_", rk)
  if (rn %in% c("F1", "F1L") && a != rk && (r == 0 || BASE_OF(a) == BASE_OF(rk))) c(rk, a) else rk }
OUTB <- file.path(OB, "out")
TDIRS0 <- function() file.path(SIM6, c("one_drug/v3/out", "one_drug/v4/out", "one_drug/v5/out"))
TDIRSR <- function() c(OUTA, file.path(SIM6, c("one_drug/v4/out", "one_drug/v5/out", "checks/independent/verdicts/runs")))
RDIRS <- function() c(OUTA, file.path(SIM6, c("one_drug/v3/out", "one_drug/v4/out", "one_drug/v5/out", "checks/independent/verdicts/runs")))
tune_file <- function(rk, rn, l, g, r = 0L, suffix = "") {
  for (k in .alias(rk, rn, r)) for (d in if (r == 0 && suffix == "") TDIRS0() else TDIRSR()) {
    f <- job_out3(d, "tune", paste0(k, suffix, if (r > 0) sprintf("_rep%d", as.integer(r)) else ""), rn, l, g); if (file.exists(f)) return(f) }
  NA_character_
}
rep_file6 <- function(rk, rn, l, g, suffix = "") {
  for (k in .alias(rk, rn, 0)) for (d in RDIRS()) { f <- job_out3(d, "rep", paste0(k, suffix), rn, l, g); if (file.exists(f)) return(f) }
  NA_character_
}

## ---------------------------------------------------------------- one comparison for tuning and scoring
## the largest cutoff at which each level is selectable; a level passes when this value is >= c (bqd: > c), in the tuning and
## in the scoring alike, so a trial exactly at the cutoff is treated the same way in both.
lthr6 <- function(rn, m, v) switch(rn,
  F1 = , F2 = , F1d5 = m[v, ] - 0.50 + 1e-12, threestage = , continual = m[v, ] - 0.50 + 1e-9,
  F1L = , stagewise = , bsaL = { z <- (m[1, ] - qlogis(0.50) + 1e-12) / m[2, ]; ifelse(m[2, ] > 0, pnorm(z), ifelse(m[1, ] - qlogis(0.50) + 1e-12 >= 0, 1, 0)) },
  cobe = m[1, ], bsa = m[v, ], bqd = m[v, ], rarlisted = if (v == 1) m[1, ] else m[2, ] - 0.50, stop("lthr6: ", rn))
select3 <- function(rn, st, v, c) { t <- lthr6(rn, st, v)
  if (rn %in% c("bsa", "bqd")) { j <- which(!is.na(t)); return(if (length(j) && (if (rn == "bqd") c <= 0 || t[j[1]] > c else t[j[1]] >= c)) j[1] else NA_integer_) }
  .first(!is.na(t) & t >= c) }
thr3 <- function(rn, st, v) vapply(seq_len(dim(st)[1]), function(i) { s <- lthr6(rn, .stm(st, i), v); s <- s[!is.na(s)]; if (length(s)) max(s) else -Inf }, 1)

## ---------------------------------------------------------------- tuning at full precision
find_c6 <- function(rn, thr, lim, lo, hi) {                     # find_c3 of tune_v3.R, unchanged
  mf <- function(c) max(vapply(thr, function(t) fsel_at3(rn, t, c), 1))
  if (mf(lo) <= lim + 1e-12) return(list(c = lo, maxF = mf(lo), bound = "range end (loosest)"))
  cand <- sort(unique(c(unlist(thr), hi)))
  cand <- cand[is.finite(cand) & cand > lo & cand <= hi]
  if (rn == "bqd") cand <- sort(unique(c(cand, cand + 1e-9)))
  a <- 1L; b <- length(cand)
  if (!length(cand) || mf(cand[b]) > lim + 1e-12) return(list(c = hi, maxF = mf(hi), bound = "range end (strictest), limit not met"))
  while (a < b) { m <- (a + b) %/% 2L; if (mf(cand[m]) <= lim + 1e-12) b <- m else a <- m + 1L }
  list(c = cand[a], maxF = mf(cand[a]), bound = "")
}
pick6 <- function(t) {                                           # winner and fallback rules of tune_v3.R, unchanged
  okF <- t$c_bound != "range end (strictest), limit not met"; okU <- t$unsafe_TR <= LIM_UNSAFE + 1e-12
  status <- "limits met"; pool <- t[okF & okU, ]
  if (!nrow(pool)) { pool <- t[okF, ]; status <- sprintf("unsafe-share limit not met (share %.3f)", min(t$unsafe_TR)) }
  if (nrow(pool)) pool <- pool[order(-pool$correct_TR, pool$maxF, pool$learn, pool$variant), ]
  else { pool <- t[order(t$maxF, -t$correct_TR, t$learn, t$variant), ]; status <- "false-selection limit not met" }
  cbind(data.frame(status = status, n_settings = nrow(t), n_meet = sum(okF & okU)), pool[1, ])
}
## tuning table of one design in one run key (all learning settings and variants) at the given limits; NULL if a file
## is missing. learns: subset of learning settings
tune_table6 <- function(rk, rn, lims, r = 0L, suffix = "", learns = NULL) {
  sp <- SPEC3[[rn]]; rows <- list()
  for (l in learns %||% seq_along(sp$learn)) {
    fs <- vapply(TUNE_GROUPS3, function(g) tune_file(rk, rn, l, g, r, suffix), "")
    if (anyNA(fs)) return(NULL)
    rs <- lapply(fs, function(f) mask_closed3(readRDS(f))); names(rs) <- TUNE_GROUPS3
    unsafe <- mean(rs$TR$scal[, "share_unsafe"], na.rm = TRUE); nerr <- sum(vapply(rs, function(x) length(x$errors), 1L))
    for (v in seq_along(sp$variants)) {
      rg <- c_range3(rn, v); thr <- lapply(rs[SETA3_NULLSET], function(x) thr3(rn, x$st, v))
      for (lim in unique(lims)) {
        fc <- find_c6(rn, thr, lim, rg[1], rg[2]); sc <- score3(rs$TR, v, fc$c)
        rows[[length(rows) + 1L]] <- data.frame(runkey = rk, rule = rn, rep = r, learn = l, learn_name = names(sp$learn)[l],
          variant = v, variant_name = sp$variants[v], lim = lim, c = fc$c, c_bound = fc$bound, maxF = fc$maxF,
          correct_TR = mean(sc$correct_sel), unsafe_TR = unsafe, n_errors = nerr) } } }
  do.call(rbind, rows)
}
## chosen setting of (cell, design, repetition)
choose6 <- function(cid, rn, r = 0L, suffix = "") {
  cl <- CELLS[CELLS$cell_id == cid, ]; t <- tune_table6(cl$runkey, rn, cl$lim, r, suffix)
  if (is.null(t)) return(NULL)
  cbind(data.frame(cell_id = cid), pick6(t))
}
## correct selection (0/1) on the reporting curves with a goal, named by seed; NULL if no reporting trials
y_rc <- function(rk, rn, l, v, c, suffix = "") {
  f <- rep_file6(rk, rn, l, "RC", suffix); if (is.na(f)) return(NULL)
  x <- readRDS(f); s <- score3(x, v, c); g <- s$ok & s$goal
  setNames(as.numeric(s$correct_sel[g]), x$scal[g, "seed"])
}

## ---------------------------------------------------------------- intervals
tcrit6 <- function(m2, tau2, n, K) { df <- if (tau2 > 0) (m2 + tau2)^2 / (tau2^2 / (n - 1)) else Inf
  c(df = df, crit = if (is.finite(df)) qt(1 - 0.025 / K, df) else qnorm(1 - 0.025 / K)) }
dm6 <- function(a, b) { stopifnot(identical(names(a), names(b))); d <- a - b; c(d = mean(d), m = sd(d) / sqrt(length(d))) }
num17 <- function(x) sprintf("%.17g", x)
## one tuning or reporting job row
mkjob <- function(rk, rn, l, g, R, phase, rep = 0L, start = 0.6, suffix = "") {
  b <- CELLS[match(rk, CELLS$runkey), ]
  data.frame(runkey = rk, rule = rn, learn = as.integer(l), group = g, R = as.integer(R), N = b$N, ratio = b$ratio,
    policy = b$policy, tox_ratio = b$tox_ratio, nlev = b$nlev, goal_nlev = b$nlev, start = start, rep = as.integer(rep),
    base = if (rep > 0) BASE_OF(rk) else 0, curves = "v3",
    out = job_out3(OUTA, phase, paste0(rk, suffix, if (rep > 0) sprintf("_rep%d", rep) else ""), rn, l, g), stringsAsFactors = FALSE)
}
