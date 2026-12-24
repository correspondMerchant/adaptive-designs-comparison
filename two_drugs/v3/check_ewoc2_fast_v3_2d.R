## check_ewoc2_fast_v3_2d.R -- the C loops of ewoc2_2d_v3.R give exactly the R code of designs/base/ewoc2.R.
## Part 1: every tox_ll and eff_posterior call inside whole trials (S1_2d, S0_2d; V2.3 setting 4 and the paper
##   setting 1; N 100 and 200) is evaluated by both versions and compared with identical.
## Part 2: whole trials with the fast and the R version give identical engine rows.
## Usage: Rscript --no-init-file two_drugs/v3/check_ewoc2_fast_v3_2d.R [n=3]
source("engine/drugs/lib_2d_v2_3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 3))
e <- new.env(parent = globalenv())
e$source <- function(file, ...) sys.source(file, envir = e)
sys.source("designs/v3/ewoc2_2d_v3.R", envir = e)
ft <- e$tox_ll; fe <- e$eff_posterior
nt <- 0L; bt <- 0L; ne <- 0L; be <- 0L
e$tox_ll <- function(d, x, y, z, ll = 0) {
  a <- ft(d, x, y, z, ll); b <- e$tox_ll_r(d, x, y, z, ll)
  nt <<- nt + 1L; if (!identical(a, b)) bt <<- bt + 1L
  a
}
e$eff_posterior <- function(obs, opts, start = NULL) {
  a <- fe(obs, opts, start); b <- e$eff_posterior_r(obs, opts, start)
  ne <<- ne + 1L
  if (!identical(a, b)) { be <<- be + 1L
    if (be <= 3) cat(sprintf("  eff_posterior call %d differs: max |d w| %.3g\n", ne,
                             if (length(a$w) == length(b$w)) max(abs(a$w - b$w)) else NA)) }
  a
}
rule <- e$rule_A2_ewoc2
cf <- read_config_v2("ewoc2_2d_v2_3")
for (st in list(cf$tune, rule$tune_grid[[1]])) for (N in c(100L, 200L)) for (sc in c("S1_2d", "S0_2d")) {
  tr <- get_truth_v2(sc); cfg <- cfg_2d("ewoc2", st); cfg$N <- N
  for (s in 20261206L + seq_len(n)) run_trial_v2(rule, tr, cfg, s)
  cat(sprintf("part 1 %s N %d %s: tox_ll %d calls, %d differ; eff_posterior %d calls, %d differ\n", st$label, N, sc,
              nt, bt, ne, be))
}
e$tox_ll <- ft; e$eff_posterior <- fe
tr <- get_truth_v2("S3_2d"); cfg <- cfg_2d("ewoc2", cf$tune)
t0 <- proc.time()[["elapsed"]]
ra <- do.call(rbind, lapply(20261206L + seq_len(n), function(s) run_trial_v2(rule, tr, cfg, s)))
ta <- proc.time()[["elapsed"]] - t0
options(ewoc2_fast_v3 = FALSE)
t0 <- proc.time()[["elapsed"]]
rb <- do.call(rbind, lapply(20261206L + seq_len(n), function(s) run_trial_v2(rule, tr, cfg, s)))
tb <- proc.time()[["elapsed"]] - t0
cols <- setdiff(names(ra), "t_rule")
same <- identical(ra[cols], rb[cols])
cat(sprintf("part 2 S3_2d N 100, %d trials: engine rows %s; %.2f s per trial fast, %.2f s per trial R\n", n,
            if (same) "identical" else "DIFFER", ta / n, tb / n))
cat(sprintf("EWOC2_FAST_CHECK tox_calls=%d tox_differ=%d eff_calls=%d eff_differ=%d trials_identical=%s\n",
            nt, bt, ne, be, same))
