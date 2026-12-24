## ms_nm_check.R -- the compiled optimizer (src/ms_nm.c) against ms_nm of designs/base/continual.R on the fits
## that real continual / threestage trials make. Prints the number of fits and the number that differ in any bit.
source("engine/drugs/lib_v2.R")
dyn.load("one_drug/v3/src/ms_nm.so")
e <- new.env(); sys.source(file.path(RULES_V2, "continual.R"), envir = e)
rules <- load_rules_v2(file.path(RULES_V2, "continual_v2.R"))
## record every ms2_fit call made by the V2.3 rules
calls <- list()
env <- environment(rules$continual$next_dose)
orig <- get("ms2_fit", envir = env)
assign("ms2_fit", function(x, yE, model = "weighted", wp = 0.01) {
  calls[[length(calls) + 1L]] <<- list(x = x, y = yE, wp = wp); orig(x, yE, model, wp) }, envir = env)
set.seed(1)
for (nm in c("continual", "threestage")) for (sc in c("S0", "S1", "S3", "S5", "S7")) for (s in 1:6) {
  cfg <- default_cfg_A2(N = 100, ratio = c(0, 0.25, 0.5)[s %% 3 + 1], policy = "continue")
  cfg$tune <- rules[[nm]]$tune_grid[[s %% 4 + 1]]
  invisible(run_trial_v2(rules[[nm]], get_truth_v2(sc), cfg, 20261206 + s))
}
for (k in 1:300) {   # random data sets as well, including empty and all-one outcomes
  n <- sample(0:40, 1); x <- 10 * sample(c(0, 0.2, 0.4, 0.6, 0.8, 1), n, TRUE)
  y <- if (k %% 10 == 0) rep(1L, n) else rbinom(n, 1, 0.4)
  calls[[length(calls) + 1L]] <- list(x = x, y = y, wp = c(0.01, 0, 0.05, 0.001)[k %% 4 + 1])
}
nd <- 0L; nf <- 0L; t_r <- 0; t_c <- 0
for (cl in calls) {
  de <- e$ms_eff_data(cl$x, cl$y, cl$wp)
  for (md in 1:2) {
    x0 <- if (md == 1) c(1, 5, 0.8) else c(-1, 0.6, -0.05)
    fn <- if (md == 1) function(p) e$ms_nll_sat(p, de) else function(p) e$ms_nll_peak(p, de)
    t0 <- proc.time()[[3]]; a <- e$ms_nm(fn, x0); t_r <- t_r + proc.time()[[3]] - t0
    t0 <- proc.time()[[3]]; b <- .Call("ms_nm_c", as.double(de$x), as.double(de$y), as.double(de$w), x0, as.integer(md))
    t_c <- t_c + proc.time()[[3]] - t0
    nf <- nf + 1L
    if (!identical(c(a$par, a$value, a$fcalls, a$iter), b)) nd <- nd + 1L
  }
}
cat(sprintf("ms_nm check: %d fits (%d from trials), %d differ in any bit; R %.2f s, C %.3f s\n", nf,
            2L * (length(calls) - 300L), nd, t_r, t_c))
