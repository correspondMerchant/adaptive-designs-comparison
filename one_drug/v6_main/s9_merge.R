## s9_merge.R -- replaces the V3 rows of bqd and continual by the corrected ones of one_drug/v6_bqd_continual and writes summary_v6a_final
## (.rds.csv) and scored_rc_final.rds. Scores come from that folder's per-trial file, checked against its own summary; its rows
## of F1, F2 and F1L are checked against mine. Then the screen of step 2 again. Usage: Rscript --no-init-file s9_merge.R tag=<the run in one_drug/v6_bqd_continual tag>
source("one_drug/v6_main/lib_v6a.R")
a <- commandArgs(TRUE); tg <- sub("^tag=", "", c(grep("^tag=", a, value = TRUE), "tag=v6")[1])
w <- readRDS(file.path(OUTA, "summary_v6a.rds")); Y <- readRDS(file.path(OUTA, "scored_rc.rds")); b <- read.csv(file.path(OUTB, sprintf("summary_%s.csv", tg)), stringsAsFactors = FALSE)
YB <- readRDS(file.path(OUTB, sprintf("Y_%s.rds", tg))); ch <- readRDS(file.path(OUTB, "tune/chosen_v6.rds")); bad <- 0
for (cid in CELLS$cell_id) for (rn in intersect(c("F1", "F2", "F1L", "bqd", "continual"), RULES_OF(cid))) { q <- YB[[cid]][[rn]]; y <- setNames(as.numeric(q$y[q$goal]), q$seed[q$goal]); s <- b[b$cell_id == cid & b$rule == rn, ]
  if (rn %in% FIXED6) { if (!identical(unname(y), unname(Y[[cid]][[rn]])) || !identical(names(y), names(Y[[cid]][[rn]]))) { bad <- bad + 1; cat("fixed design differs", cid, rn, mean(y), mean(Y[[cid]][[rn]]), "\n") }; next }
  if (abs(mean(y) - s$primary) > 1e-9) { bad <- bad + 1; cat("summary and trials differ", cid, rn, "\n") }
  i <- which(w$cell_id == cid & w$rule == rn); k <- intersect(names(w), names(s)); old <- w$primary[i]; w[i, k] <- s[1, k]; w$c[i] <- ch$c[ch$cell_id == cid & ch$rule == rn]; w$maxF_tune[i] <- ch$maxF[ch$cell_id == cid & ch$rule == rn]; Y[[cid]][[rn]] <- y
  cat(sprintf("%s %-9s correct %.4f -> %.4f  setting %s, eligible %s, status %s\n", cid, rn, old, w$primary[i], w$learn_name[i], w$eligible[i], w$status[i])) }
el <- w$max_false_held <= w$lim + 0.03 + 1e-12 & w$unsafe_curves <= 0.20 + 1e-12 & (w$policy != "pause" | w$duration <= 1.5 * w$duration[match(paste(w$cell_id, "F1"), paste(w$cell_id, w$rule))] + 1e-9); bad <- bad + sum(el != w$eligible)
saveRDS(w, file.path(OUTA, "summary_v6a_final.rds")); saveRDS(Y, file.path(OUTA, "scored_rc_final.rds")); x <- w; x$c <- num17(x$c); write.csv(x, file.path(OUTA, "summary_v6a_final.csv"), row.names = FALSE)
for (cid in CELLS$cell_id) { x <- w[w$cell_id == cid, ]; z <- qnorm(1 - 0.025 / sum(!x$rule %in% c("F1", "F1L"))); for (ad in setdiff(x$rule, FIXED6)) { q <- vapply(FIXED6[x$eligible[match(FIXED6, x$rule)]], function(f) { d <- dm6(Y[[cid]][[ad]], Y[[cid]][[f]]); d[["d"]] - z * d[["m"]] }, 1)
  if (all(q > 0)) cat("SCREEN", cid, ad, "eligible", x$eligible[x$rule == ad], "lowest", round(min(q), 4), "repeated tunings saved", file.exists(file.path(OUTA, "reps", paste0(cid, "_", ad, ".rds"))), "\n") } }
cat("errors", sum(w$errors), "net_fired", sum(w$net_fired), "\nMERGE_DONE problems", bad, "\n")
