## check_ewoc2_final_v4.R -- V4 item T3, first part (b): agreement of the FINAL pair when only the end-of-trial
## computation is made more accurate. Each trial is run once with the V3 learning computation; at the end, the final
## statistics are computed for final computations F in {1, 4, 16, 64} (efficacy importance draws 5000 F x 4 rounds;
## toxicity prior draws 20000 F, fallback 10000 F at ESS < 500 F, computed afresh) with two independent seed sets
## (A: V3 seeds, B: all seeds + 1000). Agreement = same selected pair (or both none) at the V3 chosen (variant, c) of
## each limit whose learning setting is the limit-0.10 one. 30 trials of N 100 and N 200 (first 30 tuning surfaces,
## V3 trial seeds), V3 chosen setting of T100_010 / T200_010.
## Usage: Rscript --no-init-file two_drugs/v4/check_ewoc2_final_v4.R [n=30] [cores=4] [Fs=1,4,16,64]
source("two_drugs/v4/lib_2d_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 30)); cores <- as.integer(arg("cores", 4)); Fs <- as.numeric(strsplit(arg("Fs", "1,4,16,64"), ",")[[1]])
ch <- read.csv(file.path(OUT3, "tuning_choice_2d_v3.csv"), stringsAsFactors = FALSE)
chs <- ch[ch$rule == "ewoc2" & ch$kind == "tuned", ]
dir.create(file.path(OUT4, "final_check"), showWarnings = FALSE, recursive = TRUE)
final_opts <- function(o, F, s) { o$M_tox <- 20000 * F; o$ess_min <- 500 * F; o$M_adapt <- 10000 * F
  o$tox_seed <- 48301 + s; o$adapt_seed <- 48302 + s; o$eff_seed <- 48303 + s; o }
one <- function(task) {
  N <- task$N; i <- task$i
  fo <- file.path(OUT4, "final_check", sprintf("N%d_t%02d.rds", N, i))
  if (file.exists(fo)) return(readRDS(fo))
  c10 <- chs[chs$N == N & abs(chs$lim - 0.10) < 1e-9, ]
  rule <- load_rule2d3("ewoc2")
  tune <- tune_for2d3("ewoc2", c10$learn, c10$variant)
  cfg <- cfg2d3("ewoc2", N); cfg$tune <- tune
  rec <- new.env(); rec$st <- list(); rec$sec <- c()
  sh <- rule
  sh$recommend <- function(obs, state, cfg) {
    rA <- rule$recommend(obs, state, cfg)
    for (F in Fs) for (s in c(0, 1000)) {
      t0 <- proc.time()[["elapsed"]]
      sB <- state; sB$opts <- final_opts(state$opts, F, s); sB$tcache <- NULL
      cfB <- cfg; cfB$ewoc2_rec_K <- 5000 * F
      rec$st[[sprintf("F%d_s%d", F, s)]] <- rule$recommend(obs, sB, cfB)$v3stat
      rec$sec[sprintf("F%d_s%d", F, s)] <- proc.time()[["elapsed"]] - t0
    }
    rA
  }
  gr <- group2d3("TR2", i); tr <- gr$truth(gr$seeds[1])
  r <- run_trial_v2(sh, tr, cfg, gr$seeds[1])
  lv <- attr(r, "v3lev"); dimnames(lv) <- list(LEVROWS2D3, NULL); L <- cfg$levels2
  rows <- list()
  for (F in Fs) for (lim in chs$lim[chs$N == N]) {
    cc <- chs[chs$N == N & abs(chs$lim - lim) < 1e-9, ]
    if (cc$learn != c10$learn) next
    a <- select2d3("ewoc2", rec$st[[sprintf("F%d_s0", F)]], lv, L, cc$variant, cc$c)
    b <- select2d3("ewoc2", rec$st[[sprintf("F%d_s1000", F)]], lv, L, cc$variant, cc$c)
    rows[[length(rows) + 1]] <- data.frame(N = N, i = i, F = F, lim = lim, selA = a, selB = b, same = identical(a, b),
      maxdiff_prob = max(abs(rec$st[[sprintf("F%d_s0", F)]][, "prob"] - rec$st[[sprintf("F%d_s1000", F)]][, "prob"]), na.rm = TRUE),
      sec_final = rec$sec[[sprintf("F%d_s1000", F)]])
  }
  out <- do.call(rbind, rows)
  tmp <- paste0(fo, ".tmp", Sys.getpid()); saveRDS(out, tmp); file.rename(tmp, fo)
  out
}
tasks <- expand.grid(i = seq_len(n), N = c(200L, 100L))
res <- parallel::mclapply(seq_len(nrow(tasks)), function(j) tryCatch(one(as.list(tasks[j, ])),
  error = function(e) data.frame(N = tasks$N[j], i = tasks$i[j], F = NA, lim = NA, selA = NA, selB = NA, same = NA,
                                 maxdiff_prob = NA, sec_final = NA, err = conditionMessage(e))),
  mc.cores = cores, mc.preschedule = FALSE)
errs <- Filter(function(x) "err" %in% names(x), res)
for (e in errs) cat("ERROR", e$N, e$i, e$err, "\n")
tab <- do.call(rbind, Filter(function(x) !("err" %in% names(x)), res))
write.csv(tab, file.path(OUT4, "final_check_trials_v4.csv"), row.names = FALSE)
agg <- aggregate(cbind(trials = 1, same, maxdiff_prob, sec_final) ~ N + F + lim, data = tab,
                 FUN = function(v) v)
agg <- do.call(rbind, lapply(split(tab, list(tab$N, tab$F, tab$lim), drop = TRUE), function(d)
  data.frame(N = d$N[1], F = d$F[1], K_final = 5000 * d$F[1], lim = d$lim[1], trials = nrow(d), final_same = mean(d$same),
             mean_maxdiff_prob = mean(d$maxdiff_prob), sec_final = mean(d$sec_final))))
agg <- agg[order(agg$N, agg$lim, agg$F), ]
write.csv(agg, file.path(OUT4, "final_check_v4.csv"), row.names = FALSE)
print(format(agg, digits = 3), row.names = FALSE)
cat(sprintf("errors %d\n", length(errs)))
