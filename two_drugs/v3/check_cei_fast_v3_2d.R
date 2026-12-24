## check_cei_fast_v3_2d.R -- the C loops of cei_2d_v3.R give exactly the R code of designs/base/cei.R.
## Part 1: on every cei_fit and cei_step call made inside whole trials (S1_2d and S0_2d, V2.3 setting 14,
##   N 100 and 200), both versions are evaluated from the same RNG state and compared with identical.
## Part 2: whole trials with the fast and the R version give identical engine rows.
## Usage: Rscript --no-init-file two_drugs/v3/check_cei_fast_v3_2d.R [n=3]
source("engine/drugs/lib_2d_v2_3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 3))
e <- new.env(parent = globalenv())
e$source <- function(file, ...) sys.source(file, envir = e)
sys.source("designs/v3/cei_2d_v3.R", envir = e)
fastf <- e$cei_fit; fasts <- e$cei_step
nf <- 0L; bf <- 0L; ns <- 0L; bs <- 0L
e$cei_fit <- function(idx, y, beta_P, draws, D, sd_floor = 0) {
  a <- fastf(idx, y, beta_P, draws, D, sd_floor); b <- e$cei_fit_r(idx, y, beta_P, draws, D, sd_floor)
  nf <<- nf + 1L; if (!identical(a, b)) bf <<- bf + 1L
  a
}
e$cei_step <- function(fitf, fitg, cand, gdag, S = 200) {
  s0 <- get(".Random.seed", envir = globalenv())
  b <- e$cei_step_r(fitf, fitg, cand, gdag, S)
  assign(".Random.seed", s0, envir = globalenv())
  a <- fasts(fitf, fitg, cand, gdag, S)
  ns <<- ns + 1L
  if (!identical(a, b)) { bs <<- bs + 1L
    if (bs <= 3) cat(sprintf("  step %d differs: max |d cei| %.3g |d psafe| %.3g\n", ns, max(abs(a$cei - b$cei)),
                             max(abs(a$psafe - b$psafe)))) }
  a
}
rule <- e$rule_A2_cei
cf <- read_config_v2("cei_2d_v2_3")
for (N in c(100L, 200L)) for (sc in c("S1_2d", "S0_2d")) {
  tr <- get_truth_v2(sc); cfg <- cfg_2d("cei", cf$tune); cfg$N <- N
  for (s in 20261206L + seq_len(n)) run_trial_v2(rule, tr, cfg, s)
  cat(sprintf("part 1 N %d %s: cei_fit %d calls, %d differ; cei_step %d calls, %d differ\n", N, sc, nf, bf, ns, bs))
}
e$cei_fit <- fastf; e$cei_step <- fasts
tr <- get_truth_v2("S3_2d"); cfg <- cfg_2d("cei", cf$tune)
t0 <- proc.time()[["elapsed"]]
ra <- do.call(rbind, lapply(20261206L + seq_len(n), function(s) run_trial_v2(rule, tr, cfg, s)))
ta <- proc.time()[["elapsed"]] - t0
options(cei_fast_v3 = FALSE)
t0 <- proc.time()[["elapsed"]]
rb <- do.call(rbind, lapply(20261206L + seq_len(n), function(s) run_trial_v2(rule, tr, cfg, s)))
tb <- proc.time()[["elapsed"]] - t0
cols <- setdiff(names(ra), "t_rule")
same <- identical(ra[cols], rb[cols])
cat(sprintf("part 2 S3_2d N 100, %d trials: engine rows %s; %.2f s per trial fast, %.2f s per trial R\n", n,
            if (same) "identical" else "DIFFER", ta / n, tb / n))
cat(sprintf("CEI_FAST_CHECK fit_calls=%d fit_differ=%d step_calls=%d step_differ=%d trials_identical=%s\n",
            nf, bf, ns, bs, same))
