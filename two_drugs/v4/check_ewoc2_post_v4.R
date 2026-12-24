## check_ewoc2_post_v4.R -- V4 item T3, first part: how accurate must the ewoc2 posterior be?
## For posterior computation f in {1, 4, 16} (lib_2d_v4.R ewoc2_post4: f = 1 is V3 = 5000 final importance draws x 4
## rounds; f = 4 gives 20000, f = 16 gives 80000, and every learning-time sample is scaled the same way), run 30 trials
## of N 100 and of N 200 at the V3 chosen setting of the limit-0.10 cell (paper setting; P(resp >= 0.50) >= c,
## cheapest) with computation A (V3 seeds of the draws) and, on the SAME trial (same data, same history), a second
## independent computation B (all draw seeds shifted by 1000):
##   next pair: at every allocation decision after the first, B's next pairs computed from A's state and data;
##              agreement = B's pairs equal A's;
##   final pair: selection at the cell's c from A's and from B's final statistics (no selection counts as a pair).
## Trials: the first 30 tuning surfaces (TR2, all have a goal), V3 trial seeds.
## Usage: Rscript --no-init-file two_drugs/v4/check_ewoc2_post_v4.R [n=30] [cores=6] [fs=1,4,16]
source("two_drugs/v4/lib_2d_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
n <- as.integer(arg("n", 30)); cores <- as.integer(arg("cores", 6)); fs <- as.numeric(strsplit(arg("fs", "1,4,16"), ",")[[1]])
ch <- read.csv(file.path(OUT3, "tuning_choice_2d_v3.csv"), stringsAsFactors = FALSE)
chs <- ch[ch$rule == "ewoc2" & ch$kind == "tuned", ]
dir.create(file.path(OUT4, "post_check"), showWarnings = FALSE, recursive = TRUE)

one <- function(task) {
  N <- task$N; f <- task$f; i <- task$i
  fo <- file.path(OUT4, "post_check", sprintf("N%d_f%d_t%02d.rds", N, f, i))
  if (file.exists(fo)) return(readRDS(fo))
  c10 <- chs[chs$N == N & abs(chs$lim - 0.10) < 1e-9, ]
  learn <- c10$learn; v <- c10$variant
  rule <- load_rule2d3("ewoc2")
  tune <- tune_for2d3("ewoc2", learn, v)
  cfg <- cfg2d3("ewoc2", N); cfg$tune <- tune
  cA <- ewoc2_post4(f, 0); cB <- ewoc2_post4(f, 1000)
  cfg[names(cA)] <- cA
  rec <- new.env(); rec$nd <- list(); rec$stB <- NULL
  sh <- rule
  sh$next_dose <- function(obs, state, n_next, cfg) {
    rA <- rule$next_dose(obs, state, n_next, cfg)
    if (length(state$X) > 0) {
      cfB <- cfg; cfB[names(cB)] <- cB
      sB <- state; sB$opts <- rule$init(cfB)$opts; sB$tcache <- NULL
      rB <- rule$next_dose(obs, sB, n_next, cfB)
      rec$nd[[length(rec$nd) + 1]] <- c(k = length(state$X), stage2 = length(state$X) >= state$opts$N1,
                                        same = isTRUE(all.equal(unname(rA$dose), unname(rB$dose), tolerance = 1e-9)))
    }
    rA
  }
  sh$recommend <- function(obs, state, cfg) {
    rA <- rule$recommend(obs, state, cfg)
    cfB <- cfg; cfB[names(cB)] <- cB
    sB <- state; sB$opts <- rule$init(cfB)$opts; sB$tcache <- NULL
    rec$stB <- rule$recommend(obs, sB, cfB)$v3stat
    rA
  }
  gr <- group2d3("TR2", i)
  tr <- gr$truth(gr$seeds[1])
  t0 <- proc.time()[["elapsed"]]
  r <- run_trial_v2(sh, tr, cfg, gr$seeds[1])
  el <- proc.time()[["elapsed"]] - t0
  stA <- attr(r, "v3stat"); lv <- attr(r, "v3lev"); stB <- rec$stB
  dimnames(lv) <- list(LEVROWS2D3, NULL)
  L <- cfg$levels2
  fin <- vapply(chs$lim[chs$N == N], function(lim) {
    cc <- chs[chs$N == N & abs(chs$lim - lim) < 1e-9, ]
    if (cc$learn != learn) return(NA_real_)
    a <- select2d3("ewoc2", stA, lv, L, cc$variant, cc$c); b <- select2d3("ewoc2", stB, lv, L, cc$variant, cc$c)
    as.numeric(identical(a, b))
  }, 1)
  names(fin) <- sprintf("lim%.2f", chs$lim[chs$N == N])
  nd <- do.call(rbind, rec$nd)
  out <- list(N = N, f = f, i = i, seed = gr$seeds[1], sec = el, final_same = fin,
              selA = select2d3("ewoc2", stA, lv, L, v, c10$c), selB = select2d3("ewoc2", stB, lv, L, v, c10$c),
              next_same = mean(nd[, "same"]), next_same_s1 = mean(nd[nd[, "stage2"] == 0, "same"]),
              next_same_s2 = mean(nd[nd[, "stage2"] == 1, "same"]), n_dec = nrow(nd),
              all_next_same = all(nd[, "same"] == 1), maxdiff_prob = max(abs(stA[, "prob"] - stB[, "prob"]), na.rm = TRUE),
              errors = 0L)
  tmp <- paste0(fo, ".tmp", Sys.getpid()); saveRDS(out, tmp); file.rename(tmp, fo)
  out
}
tasks <- expand.grid(i = seq_len(n), N = c(200L, 100L), f = rev(fs))
tasks <- tasks[order(-tasks$f * tasks$N), ]
cat(sprintf("%s: %d tasks on %d cores\n", format(Sys.time()), nrow(tasks), cores))
res <- parallel::mclapply(seq_len(nrow(tasks)), function(j) tryCatch(one(as.list(tasks[j, ])),
  error = function(e) list(N = tasks$N[j], f = tasks$f[j], i = tasks$i[j], errors = 1L, msg = conditionMessage(e))),
  mc.cores = cores, mc.preschedule = FALSE)
err <- Filter(function(x) x$errors > 0, res)
for (e in err) cat(sprintf("ERROR N%d f%d trial %d: %s\n", e$N, e$f, e$i, e$msg))
ok <- Filter(function(x) x$errors == 0, res)
tab <- do.call(rbind, lapply(ok, function(x) data.frame(N = x$N, f = x$f, i = x$i, sec = x$sec, final_same = x$final_same[sprintf("lim%.2f", 0.10)],
  final_same_005 = x$final_same[sprintf("lim%.2f", 0.05)], final_same_020 = x$final_same[sprintf("lim%.2f", 0.20)],
  next_same = x$next_same, next_same_s1 = x$next_same_s1, next_same_s2 = x$next_same_s2, all_next_same = x$all_next_same,
  maxdiff_prob = x$maxdiff_prob, selA = x$selA, selB = x$selB)))
write.csv(tab, file.path(OUT4, "post_check_trials_v4.csv"), row.names = FALSE)
agg <- do.call(rbind, lapply(split(tab, list(tab$N, tab$f), drop = TRUE), function(d) data.frame(N = d$N[1], f = d$f[1],
  K_final = 5000 * d$f[1], trials = nrow(d), final_same = mean(d$final_same), final_same_005 = mean(d$final_same_005, na.rm = TRUE),
  final_same_020 = mean(d$final_same_020, na.rm = TRUE), next_same = mean(d$next_same),
  next_same_stage1 = mean(d$next_same_s1, na.rm = TRUE), next_same_stage2 = mean(d$next_same_s2, na.rm = TRUE),
  trials_all_next_same = mean(d$all_next_same), mean_maxdiff_prob = mean(d$maxdiff_prob),
  sec_per_trial_2comp = mean(d$sec))))
agg <- agg[order(agg$N, agg$f), ]
write.csv(agg, file.path(OUT4, "post_check_v4.csv"), row.names = FALSE)
print(format(agg, digits = 3), row.names = FALSE)
cat(sprintf("errors %d\n", length(err)))
