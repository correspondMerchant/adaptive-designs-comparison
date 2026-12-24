## choice0_v6.R -- the reported tuning of V6: every design re-tuned on its saved (LAGO: new) tuning trials in the corrected
## order; one choice file tuning_choice_2d_v6.rds/.csv with the V2.3 constants kept (kind v23); compared with V3 to V5.
source("two_drugs/v6/lib_2d_v6.R")
r0 <- do.call(rbind, lapply(c(100, 200), function(N) readRDS(file.path(OUT6, sprintf("tuning_choice_r0_N%d.rds", N)))))
v3 <- read.csv(file.path(OUT3, "tuning_choice_2d_v3.csv"), stringsAsFactors = FALSE)
MAP <- c(stagewise6 = "stagewise", ewoc2v4 = "ewoc2")
r0$key <- r0$rule; r0$rule <- ifelse(r0$key %in% names(MAP), MAP[r0$key], r0$key)
old <- v3[v3$kind == "v23", ]; old$key <- ifelse(old$rule == "stagewise", "stagewise6", old$rule)
cn <- intersect(names(r0), names(old)); ch <- rbind(r0[cn], old[cn])
saveRDS(ch, file.path(OUT6, "tuning_choice_2d_v6.rds")); write.csv(ch, file.path(OUT6, "tuning_choice_2d_v6.csv"), row.names = FALSE)
t1 <- read.csv(file.path(OUT4, "tuning_choice_t1.csv")); t3 <- read.csv(file.path(OUT4, "tuning_choice_t3_rep.csv"))
r0$old_learn <- r0$old_variant <- r0$old_c <- r0$old_TR <- NA
for (i in seq_len(nrow(r0))) { k <- r0$key[i]; s <- if (k == "stagewise6") t1 else if (k == "ewoc2v4") t3 else v3[v3$kind == "tuned", ]
  q <- s[s$rule == sub("6$", "4", k) & s$N == r0$N[i] & abs(s$lim - r0$lim[i]) < 1e-9, ]; stopifnot(nrow(q) == 1)
  r0$old_learn[i] <- q$learn; r0$old_variant[i] <- q$variant; r0$old_c[i] <- q$c; r0$old_TR[i] <- q$correct_TR }
r0$same_setting <- r0$learn == r0$old_learn & r0$variant == r0$old_variant
options(width = 200); print(r0[, c("cell_id", "key", "setting", "variant_name", "c", "old_c", "correct_TR", "old_TR", "maxF", "same_setting", "old_learn", "old_variant")], row.names = FALSE, digits = 5)
cat("CHOICE0_V6 rows", nrow(r0), "same setting", sum(r0$same_setting), "same cutoff", sum(abs(r0$c - r0$old_c) < 1e-12), "\n")
