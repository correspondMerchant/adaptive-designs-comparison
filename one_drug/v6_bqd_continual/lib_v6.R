## lib_v6.R -- V6 run of the quasi-likelihood and continual designs, one drug. Sources the fixed V4 library (V3 rules, specs,
## seeds, truths, tuning repetitions) and adds:
##   run_trial6: run_trial_v2 of engine_v3.R with the patient loop in C (src/fast6b.c); same random numbers, same trials.
##   bqd:       learning unchanged (1,000 draws, saved V3 trials); st rows 1-2 = V3 statistic, rows 3-4 = the same
##              proof-of-concept statistic from 100,000 posterior draws (rows "med", "lowest").
##   continual: settings 1-7 = V3 (starting dose for all patients before the first observed outcome); 8-14 = the same seven
##              with draws from the pseudo-data fit from patient 2 on (rule of checks/independent/one_benest/lib_a.R, "prior").
##   bsa: st rows 1-2 = V3 statistics, rows 3-4 = eta_hat and se of the LAGO final rule (stagewise recommend).
## Cut-offs are compared at full precision: a level is selected when its own largest cut-off (lthr6) is >= c (bqd: > c), the
## same comparison in tuning and reporting, and c is kept in an rds file.
suppressWarnings(source("one_drug/v4/lib_v4.R"))
OD6 <- file.path(ROOT3, "one_drug/v6_bqd_continual"); OUT6 <- file.path(OD6, "out")
dyn.load(file.path(OD6, "src/fast6b.so"))
NDRAW6 <- 1e5
S6 <- SPEC3[c("F1", "F2", "F1L", "stagewise", "bqd", "continual", "bsa")]
S6$bqd$c_range <- c(0, 0.99999)
S6$continual$learn <- c(S6$continual$learn, setNames(lapply(S6$continual$learn, function(x) c(x, list(start_draw = TRUE))),
                                                      paste0(names(S6$continual$learn), "_draw")))
S6$bsaL <- list(learn = SPEC3$bsa$learn, variants = "wald", c_range = SPEC3$stagewise$c_range,
                c_name = "rec_conf of the LAGO final rule")
base6 <- function(rn) if (rn == "bsaL") "bsa" else rn

## ------------------------------------------------------------------ rules (learning code of V3, slow loops in C)
load6 <- function(rn) {
  r <- load_rule3(rn); e <- environment(r$recommend)
  if (rn == "bqd") {
    assign("bqd_analyse", function(cn, n_post = 1000, pi_up = 0.3, cf_tox = 0.9, cf_fu = 0.9) {
      aT <- 1 + cn$m; bT <- 1 + cn$n - cn$m; aE0 <- 1 + cn$s0; bE0 <- 1 + cn$n0 - cn$s0; aE1 <- 1 + cn$s1; bE1 <- 1 + cn$n1 - cn$s1
      z <- .Call("bqd_an6", cbind(aT, bT, aE0, bE0, aE1, bE1) + 0, as.integer(n_post), as.double(pi_up))
      kt <- as.numeric(z[[3]] <= cf_tox); kt[1] <- 1; ke <- as.numeric(!(z[[4]] > cf_fu)); ke[1] <- 1
      list(PI = z[[1]], MU = z[[2]], keep_tox = kt, keep_eff = ke, aT = aT, bT = bT, aE0 = aE0, bE0 = bE0, aE1 = aE1, bE1 = bE1)
    }, envir = e)
    ana <- get("bqd2_analyse", envir = e); last <- NULL
    assign("bqd2_analyse", function(obs, cfg) { last <<- ana(obs, cfg); last }, envir = e)
    rc <- r$recommend
    r$recommend <- function(obs, state, cfg) {
      z <- rc(obs, state, cfg); st <- rbind(z$v3stat, z$v3stat)
      if (any(!is.na(z$v3stat))) { a <- last$an
        v <- .Call("poc6", cbind(a$aT, a$bT, a$aE0, a$bE0, a$aE1, a$bE1) + 0, NDRAW6, cfg$seed + 7e8)
        k <- which(!is.na(st[3:4, , drop = FALSE])); q <- st[3:4, , drop = FALSE]; q[k] <- v; st[3:4, ] <- q }
      z$v3stat <- st; z }
  }
  if (rn == "bsa") {
    b1 <- get(".bsa_v1_env", envir = e); G <- get(".bsa_grid", envir = b1); tb <- new.env()
    b1$bsa_post_mean <- function(x, m, e, a, v0, v1, lo = 0, hi = 1) {
      get1 <- function(xx) { k <- sprintf("%.6f_%.6f", xx, v0); if (is.null(tb[[k]])) { F <- G$r0 + (G$r1 - G$r0) * (xx - v0) / (v1 - v0); tb[[k]] <- list(log(F), log1p(-F)) }; tb[[k]] }
      L <- lapply(x, get1)
      .Call("bsa_pm6", G$r0, G$r1, lapply(L, `[[`, 1L), lapply(L, `[[`, 2L), as.double(m), as.double(e), v0, v1, a) }
    q <- load_rule3("stagewise"); le <- q$make(modifyList(q$defaults, list(n_stages = 2, spread = 0, use_placebo = TRUE)))
    rc <- r$recommend
    r$recommend <- function(obs, state, cfg) {
      z <- rc(obs, state, cfg); st <- rbind(z$v3stat, NA_real_, NA_real_)
      if (!isTRUE(state$stopped)) { cf <- cfg; cf$tune <- NULL; st[3:4, ] <- le$recommend(obs, NULL, cf)$v3stat }
      z$v3stat <- st; z }
  }
  r
}
.df6 <- function(l, n) { attr(l, "row.names") <- .set_row_names(n); class(l) <- "data.frame"; l }
run_trial6 <- function(rule, truth, cfg, seed) {
  N <- cfg$N; Tw <- cfg$ratio * N / cfg$rate; Tt <- Tw * (cfg$tox_ratio %||% 1); lev <- cfg$levels; L <- length(lev)
  info <- truth_info(truth, matrix(lev, ncol = 1), cfg$p_goal, cfg$tox_limit, cfg$rel_delta, cfg$window)
  set.seed(seed); U <- runif(3 * N); set.seed(seed + 1e6); cfg$seed <- seed
  if ((truth$rho_rt %||% 0) != 0) stop("correlated outcomes are not in run_trial6")
  pl <- seq_len(N) %% cfg$placebo_every == 0; nr <- sum(!pl); drop <- U[3 * seq_len(N)] < cfg$dropout
  sizes <- switch(rule$when, patient = rep(1L, nr),
    cohort = { cs <- cfg$tune$cohort %||% rule$cohort %||% cfg$cohort; c(rep(as.integer(cs), nr %/% cs), if (nr %% cs) as.integer(nr %% cs)) },
    stage = stage_sizes_v2(nr, cfg$tune$n_stages %||% rule$n_stages %||% cfg$n_stages))
  state <- rule$init(cfg); sj <- which.min(abs(lev - cfg$start))
  mkobs <- function(n, t, li, tt, y, tox, final) {
    i <- seq_len(n); ob <- !drop[i] & (final | tt[i] + Tw <= t + 1e-9); obt <- !drop[i] & (final | tt[i] + Tt <= t + 1e-9)
    d <- numeric(n); k <- li[i] > 0; d[k] <- lev[li[i][k]]
    .df6(list(id = i, dose = d, y = ifelse(ob, y[i], NA_integer_), tox = ifelse(obt, tox[i], NA_integer_),
              week_enrolled = tt[i], observed = ob, placebo = pl[i]), n) }
  cb <- function(n, clock, s, open, li, tt, y, tox) {
    cf <- cfg; cf$open <- open; cf$stage <- s; cf$week <- cf$time <- clock; cf$n_done <- n; cf$T_out <- Tw
    z <- rule$next_dose(mkobs(n, clock, li, tt, y, tox, FALSE), state, sizes[s], cf)
    state <<- z$state
    list(vapply(as.numeric(z$dose), function(x) which.min(abs(lev - x)), 1L), isTRUE(z$stop)) }
  tn <- cfg$tune; native <- identical(rule$name, "continual")
  par <- if (native) c(tn$eff_score, tn$pseudo[1], tn$lambda, as.numeric(tn$model == "saturating"), as.numeric(isTRUE(tn$start_draw)), cfg$p_goal) else numeric(6)
  r <- .Call("engine6", c(N, Tw, Tt, cfg$policy == "pause", sj, truth$p_pl, truth$p_tox(0), cfg$tox_limit, cfg$safety$cut, cfg$rate,
                          cfg$placebo_every, cfg$dropout, native), U, as.double(info$p), as.double(info$t), as.double(lev), sizes, par, cb, environment())
  li <- r[[1]]; tt <- r[[2]]; y <- r[[3]]; tox <- r[[4]]; open <- r[[5]]; q <- r[[6]]; n <- q[1]; en <- seq_len(n)
  no <- tabulate(li[en][li[en] > 0 & !drop[en]], L); elig <- no >= (cfg$elig_min %||% 3L)
  cf <- cfg; cf$open <- open; cf$elig <- elig; cf$stage <- length(sizes) + 1L; cf$week <- cf$time <- q[5]; cf$n_done <- n; cf$T_out <- Tw
  rec <- rule$recommend(mkobs(n, q[5], li, tt, y, tox, TRUE), state, cf)
  rr <- if (length(rec$dose) && !is.na(rec$dose)) which.min(abs(lev - rec$dose)) else NA_integer_
  cls <- ifelse(info$unsafe | info$p > cfg$p_goal + cfg$window + SETA2_TOL, 2, ifelse(info$p < cfg$p_goal - SETA2_TOL, 0, 1))
  bi <- which(pl[en] & !drop[en]); nb <- length(bi); sb <- sum(y[bi])
  xs <- vapply(seq_len(L), function(j) sum(y[en][li[en] == j & !drop[en]]), 1)
  pp <- (xs + sb) / (no + nb); se <- sqrt(pp * (1 - pp) * (1 / no + 1 / nb)); z <- ifelse(no > 0 & nb > 0 & se > 0, (xs / no - sb / nb) / se, NA_real_)
  trt <- en[li[en] > 0]; sel <- !is.na(rr) && open[rr] && elig[rr]; net <- !is.na(rr) && open[rr] && !elig[rr]
  list(st = rec$v3stat, lev = rbind(cls, p3_power(info$p, truth$p_pl, cfg$n3, cfg$alpha3), elig, open, z),
       scal = c(seed, info$goal_i, rr, sel, sel && cls[rr] == 1, sel && is.na(info$goal_i), if (length(trt)) mean(info$unsafe[li[trt]]) else 0,
                q[5], max(0, q[2] - 1), if (n) mean(c(info$p[li[trt]], rep(truth$p_pl, sum(pl[en])))) else NA, n, q[4] != 0, q[3], net, sum(elig), NA))
}
## one job (columns as V3/V4 jobs); rep = tuning repetition with its seed offset off (0 = the V3 tuning)
group6 <- function(g, R, nlev, off = 0) {
  if (off == 0 || !g %in% c(SETA3_NULLSET, "TR")) return(group3(g, R, nlev))
  if (g != "TR") { tr <- get_truth_v2(g); return(list(seeds = BASE3_NULL + off + seq_len(R), truth = function(s) tr)) }
  lev <- .lev_of(nlev); ks <- integer(0); k <- 0L
  while (length(ks) < R) { k <- k + 1L; if (!is.na(truth_info(random_truth(BASE_RC3 + off + k + 8e6), lev)$goal_i)) ks <- c(ks, k) }
  list(seeds = BASE3_TR + off + ks, truth = function(s) random_truth(s - BASE3_TR + BASE_RC3 + 8e6), curve = ks)
}
sim6 <- function(job, idx = NULL) {
  rn <- job$rule; rule <- load6(rn); cfg <- cfg3(job); cfg$tune <- S6[[rn]]$learn[[as.integer(job$learn)]]
  gr <- group6(job$group, as.integer(job$R), as.integer(job$nlev), .nz(job$off, 0)); sd <- if (is.null(idx)) gr$seeds else gr$seeds[idx]
  n <- length(sd); L <- length(cfg$levels); nr <- if (rn == "continual") 2L else 4L
  st <- array(NA_real_, c(n, nr, L)); lv <- array(NA_real_, c(n, 5L, L)); sc <- matrix(NA_real_, n, length(SCAL3), dimnames = list(NULL, SCAL3)); er <- character(0)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) { r <- tryCatch(run_trial6(rule, gr$truth(sd[i]), cfg, sd[i]), error = function(e) conditionMessage(e))
    if (is.character(r)) { er <- c(er, sprintf("seed %.0f: %s", sd[i], r)); next }
    st[i, , ] <- r$st; lv[i, , ] <- r$lev; sc[i, ] <- r$scal }
  el <- proc.time()[["elapsed"]] - t0
  list(job = job, spec_learn = cfg$tune, levels = cfg$levels, curve = gr$curve, st = st, lev = lv, scal = sc, errors = er, elapsed = el, ms_per_trial = 1000 * el / n)
}

## ------------------------------------------------------------------ jobs and files
job_out6 <- function(ph, rk, rn, l, g) job_out3(OUT6, ph, rk, rn, l, g)
## saved trials: this folder first; V4 and V3 only for designs whose saved statistics are complete (not bqd with 100,000 draws, bsaL)
file6 <- function(ph, rk, rn, l, g) {
  b <- base6(rn); f <- job_out6(ph, rk, b, l, g); if (file.exists(f)) return(f)
  if (rn %in% c("bqd", "bsaL") || (rn == "continual" && l > 7)) return(NA_character_)
  for (d in c(file.path(OD4, "out"), file.path(OD3, "out"))) { f <- job_out3(d, ph, rk, b, l, g); if (file.exists(f)) return(f) }
  NA_character_
}
run_job6 <- function(job) {
  if (file.exists(job$out)) return("exists")
  r <- sim6(job); msg <- ""
  if (job$rule != "continual" && .nz(job$off, 0) == 0) {      # every rerun trial against the saved V3 trial
    f <- job_out3(file.path(OD3, "out"), job$phase, job$runkey, job$rule, job$learn, job$group)
    if (file.exists(f)) { o <- readRDS(f); e <- function(x, y) { x[is.na(x)] <- -99; y[is.na(y)] <- -99; apply(x == y, 1, all) }
      m <- setdiff(SCAL3, "t_rule"); r$v3_mismatch <- sum(!(e(r$st[, 1:2, , drop = FALSE], o$st) & e(r$scal[, m], o$scal[, m]))); msg <- sprintf("v3 mismatches %d of %d", r$v3_mismatch, nrow(o$scal)) } }
  dir.create(dirname(job$out), showWarnings = FALSE, recursive = TRUE); tmp <- paste0(job$out, ".tmp", Sys.getpid()); saveRDS(r, tmp); file.rename(tmp, job$out)
  sprintf("ok %d err %d %.1f ms %s", nrow(r$scal), length(r$errors), r$ms_per_trial, msg)
}
## ------------------------------------------------------------------ cut-offs at full precision
rows6 <- function(rn, v) if (rn %in% c("bqd", "bsaL")) v + 2L else v
## trials x levels: largest cut-off at which the level passes (NA = not a candidate, closed levels excluded)
lthr6 <- function(rn, res, v) {
  L <- dim(res$st)[3]; n <- dim(res$st)[1]; m <- function(k) matrix(res$st[, k, ], n, L)
  t <- switch(rn, F1 = , F2 = m(v) - 0.50 + 1e-12, continual = m(v) - 0.50 + 1e-9, bqd = m(v + 2L), bsa = , bqd0 = m(v),
    F1L = , stagewise = , bsaL = { o <- if (rn == "bsaL") 2L else 0L; a <- m(1L + o) - qlogis(0.50) + 1e-12; s <- m(2L + o); ifelse(s > 0, pnorm(a / s), ifelse(a >= 0, 1, 0)) })
  op <- matrix(res$lev[, 4, ], n, L); t[!is.na(op) & op == 0] <- NA; t
}
pass6 <- function(rn, t, c) if (rn %in% c("bqd", "bqd0")) (if (c <= 0) !is.na(t) else !is.na(t) & t > c) else !is.na(t) & t >= c
tmax6 <- function(t) { t[is.na(t)] <- -Inf; do.call(pmax, lapply(seq_len(ncol(t)), function(j) t[, j])) }
find6 <- function(rn, thr, lim, lo, hi) {      # as find_c3 of tune_v3.R
  mf <- function(c) max(vapply(thr, function(t) if (rn %in% c("bqd", "bqd0")) (if (c <= 0) mean(is.finite(t)) else mean(t > c)) else mean(t >= c), 1))
  if (mf(lo) <= lim + 1e-12) return(list(c = lo, maxF = mf(lo), bound = "range end (loosest)"))
  cand <- sort(unique(c(unlist(thr), hi))); cand <- cand[is.finite(cand) & cand > lo & cand <= hi]
  a <- 1L; b <- length(cand); if (mf(cand[b]) > lim + 1e-12) return(list(c = hi, maxF = mf(hi), bound = "range end (strictest), limit not met"))
  while (a < b) { m <- (a + b) %/% 2L; if (mf(cand[m]) <= lim + 1e-12) b <- m else a <- m + 1L }
  list(c = cand[a], maxF = mf(cand[a]), bound = "")
}
score6 <- function(rn, res, v, c) {
  ok <- pass6(rn, lthr6(rn, res, v), c); n <- nrow(ok); L <- ncol(ok); j <- rep(NA_integer_, n); for (k in L:1) j[ok[, k]] <- k
  at <- function(k, na) { x <- res$lev[cbind(seq_len(n), k, ifelse(is.na(j), 1L, j))]; x[is.na(j)] <- na; x }
  cls <- at(1, -1); goal <- !is.na(res$scal[, "goal_i"]); sel <- !is.na(j)
  data.frame(ok = !is.na(res$scal[, "seed"]), sel = sel, goal = goal, correct_sel = cls == 1, low = cls == 0, high = cls == 2, false_sel = sel & !goal,
             correct = ifelse(goal, cls == 1, !sel), p3 = at(2, 0), net = sel & at(3, 1) != 1, sel_level = j, seed = res$scal[, "seed"],
             goal_i = res$scal[, "goal_i"], share_unsafe = res$scal[, "share_unsafe"], duration = res$scal[, "duration"],
             n_meetings = res$scal[, "n_meetings"], mean_resp = res$scal[, "mean_resp"])
}
## candidate learning settings of a design in a cell
learns6 <- function(rn, cell) if (rn == "continual" && cell$ratio == 0) 1:7 else seq_along(S6[[rn]]$learn)
S6$bqd0 <- S6$bqd; S6$bqd0$c_range <- c(0, 0.9995)
base6 <- function(rn) switch(rn, bsaL = "bsa", bqd0 = "bqd", rn)
