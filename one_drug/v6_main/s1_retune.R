## s1_retune.R -- step 1: every design of every kind (nine V3 designs and F1L) tuned again from the saved V3 / V4
## tuning trials with the cutoff kept at full precision, then scored on the saved reporting trials. Writes
##   out/chosen_v6a.rds (doubles) and .csv (17 digits), out/summary_v6a.csv (columns of summary_v3.csv), out/scored_rc.rds
##   (0/1 correct selection on the curves with a goal), out/s1_changes.csv (rows that differ from V3 / V4).
## The rows of bqd and continual are the V3 ones and are replaced by one_drug/v6_bqd_continual in the last step.
## Usage: Rscript --no-init-file s1_retune.R [cores]
source("one_drug/v6_main/lib_v6a.R")
nc <- as.integer(c(commandArgs(TRUE), "5")[1])
todo <- do.call(rbind, lapply(CELLS$cell_id, function(cid) data.frame(cell = cid, rule = RULES_OF(cid))))
one <- function(i) { cid <- todo$cell[i]; rn <- todo$rule[i]; cl <- CELLS[CELLS$cell_id == cid, ]
  k <- choose6(cid, rn); if (is.null(k)) stop("no tuning ", cid, rn)
  fs <- vapply(REP_GROUPS3, function(g) rep_file6(cl$runkey, rn, k$learn, g), ""); if (anyNA(fs)) stop("no reporting ", cid, rn, k$learn)
  X <- lapply(fs, readRDS); S <- lapply(X, function(x) score3(x, k$variant, k$c)); names(X) <- names(S) <- REP_GROUPS3
  rc <- S$RC[S$RC$ok, ]; g <- rc$goal; F <- vapply(c("S0", "S6", "S7"), function(q) mean(S[[q]]$false_sel[S[[q]]$ok]), 1)
  sc <- X$RC$scal[S$RC$ok, ]
  w <- data.frame(cell_id = cid, N = cl$N, ratio = cl$ratio, policy = cl$policy, lim = cl$lim, tox_ratio = cl$tox_ratio, n_levels = cl$nlev,
    what = cl$what, rule = rn, column = "tuned", complete = TRUE, status = k$status, learn = k$learn, learn_name = k$learn_name, variant = k$variant_name, c = k$c,
    maxF_tune = k$maxF, primary = mean(rc$correct_sel[g]), primary_mcse = sd(rc$correct_sel[g]) / sqrt(sum(g)), low_goal = mean(rc$low[g]), high_goal = mean(rc$high[g]),
    none_goal = mean(!rc$sel[g]), n_goal_curves = sum(g),
    scen_mean = mean(vapply(c("S1", "S2", "S3", "S4", "S5", "S8"), function(t) mean(S[[t]]$correct_sel), 1)),
    max_false_held = max(F), false_S0 = F[[1]], false_S6 = F[[2]], false_S7 = F[[3]], false_null_curves = mean(rc$false_sel[!g]),
    unsafe_curves = mean(sc[, "share_unsafe"]), meetings = mean(sc[, "n_meetings"]), duration = mean(sc[, "duration"]),
    errors = sum(vapply(X, function(x) length(x$errors), 1L)), net_fired = sum(vapply(S, function(s) sum(s$net), 1)))
  list(k = k, w = w, y = setNames(as.numeric(rc$correct_sel[g]), sc[g, "seed"])) }
res <- parallel::mclapply(seq_len(nrow(todo)), one, mc.cores = nc, mc.preschedule = FALSE)
bad <- vapply(res, function(x) !is.list(x), TRUE); if (any(bad)) { print(res[bad]); stop("failed rows") }
ch <- do.call(rbind, lapply(res, `[[`, "k")); w <- do.call(rbind, lapply(res, `[[`, "w"))
Y <- list(); for (i in seq_along(res)) Y[[todo$cell[i]]][[todo$rule[i]]] <- res[[i]]$y
elig6 <- function(w) { for (cid in unique(w$cell_id)) { i <- w$cell_id == cid; fx <- w$duration[i & w$rule == "F1"]
    w$elig_false[i] <- w$max_false_held[i] <= w$lim[i] + 0.03 + 1e-12; w$elig_unsafe[i] <- w$unsafe_curves[i] <= 0.20 + 1e-12
    w$elig_duration[i] <- if (w$policy[i][1] == "pause") w$duration[i] <= 1.5 * fx + 1e-9 else TRUE }
  w$eligible <- w$elig_false & w$elig_unsafe & w$elig_duration; w }
w <- elig6(w)
saveRDS(ch, file.path(OUTA, "chosen_v6a.rds")); saveRDS(w, file.path(OUTA, "summary_v6a.rds")); saveRDS(Y, file.path(OUTA, "scored_rc.rds"))
cc <- ch; cc$c <- num17(cc$c); write.csv(cc, file.path(OUTA, "chosen_v6a.csv"), row.names = FALSE)
ww <- w; ww$c <- num17(ww$c); write.csv(ww, file.path(OUTA, "summary_v6a.csv"), row.names = FALSE)
## comparison with V3 and, for F1L, V4
o <- read.csv(file.path(OD3, "out/summary_v3.csv"), stringsAsFactors = FALSE); o <- o[o$column == "tuned", c("cell_id", "rule", "learn", "variant", "c", "primary", "max_false_held", "unsafe_curves", "duration", "eligible")]
o4 <- read.csv(file.path(OD4, "out/o4/o4_summary.csv"), stringsAsFactors = FALSE); o4 <- o4[o4$rule == "F1L", ]
m <- merge(w, o, by = c("cell_id", "rule"), suffixes = c("", ".v3"))
cat("V3 rows", nrow(m), "| setting changed", sum(m$learn != m$learn.v3 | m$variant != m$variant.v3), "| |c - c_v3| max", max(abs(m$c - m$c.v3)), "| eligibility changed", sum(m$eligible != m$eligible.v3), "\n")
x <- m[abs(m$primary - m$primary.v3) > 1e-9 | abs(m$max_false_held - m$max_false_held.v3) > 1e-9, c("cell_id", "rule", "primary.v3", "primary", "max_false_held.v3", "max_false_held")]
print(x, digits = 6, row.names = FALSE); write.csv(x, file.path(OUTA, "s1_changes.csv"), row.names = FALSE)
q <- merge(w[w$rule == "F1L", ], o4, by = "cell_id", suffixes = c("", ".v4")); cat("F1L rows", nrow(q), "max |primary - V4|", max(abs(q$primary - q$primary.v4)), "\n")
cat("errors", sum(w$errors), "net_fired", sum(w$net_fired), "\nS1_DONE\n")
