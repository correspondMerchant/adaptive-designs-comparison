## match.R -- two further checks of the LAGO design on stages of patients in A12 and A23 against the three fixed designs, with the
## critical value and the variance between tunings of widened_v6_final.csv: (1) the cutoff of one of the two designs moved until both
## have the same false selection on the random curves without a goal, (2) the best setting with three stages in A23. Writes calc/out/match.csv.
suppressWarnings(source("one_drug/v6_main/lib_v6a.R"))
D <- "analysis/supplement/out/"
ch <- readRDS(file.path(OUTA, "chosen_v6a.rds")); w <- read.csv(file.path(OUTA, "widened_v6_final.csv")); L <- NULL
CH <- function(id, rn) ch[ch$cell_id == id & ch$rule == rn, ]; RD <- function(rk, rn, l) mask_closed3(readRDS(rep_file6(rk, rn, l, "RC")))
add <- function(id, what, q, a, b) { d <- as.numeric(a) - as.numeric(b); v <- w[w$cell == id & w$design == "stagewise" & w$versus == q, ]; m <- sd(d) / sqrt(length(d)); h <- v$z * sqrt(m^2 + v$tau2)
  L <<- rbind(L, data.frame(cell_id = id, what = what, versus = q, d = mean(d), m = m, lower = mean(d) - h, upper = mean(d) + h)) }
move <- function(x, k, ng, f0) { t <- thr3(k$rule, x$st, k$variant)[ng]; cd <- sort(unique(t[is.finite(t)])); cd <- c(cd, max(cd) + 1e-9); cd[which(vapply(cd, function(c) mean(t >= c), 1) <= f0 + 1e-12)[1]] }
for (id in c("A12", "A23")) { rk <- CELLS$runkey[CELLS$cell_id == id]; ks <- CH(id, "stagewise"); X <- RD(rk, "stagewise", ks$learn); s <- score4(X, ks$variant, ks$c); g <- s$goal; ng <- !g
  for (q in c("F1", "F2", "F1L")) { k <- CH(id, q); Z <- RD(rk, q, k$learn); f <- score4(Z, k$variant, k$c); add(id, "tuned", q, s$correct_sel[g], f$correct_sel[g])
    add(id, "fixed cutoff moved", q, s$correct_sel[g], score4(Z, k$variant, move(Z, k, ng, mean(s$false_sel[ng])))$correct_sel[g])
    add(id, "LAGO cutoff moved", q, score4(X, ks$variant, move(X, ks, ng, mean(f$false_sel[ng])))$correct_sel[g], f$correct_sel[g])
    if (id == "A23") { tt <- read.csv(file.path(OD3, "out/tune/tune_table_v3.csv")); t <- tt[tt$runkey == rk & tt$rule == "stagewise" & grepl("^st3", tt$learn_name) & tt$lim == 0.1, ]; t <- t[which.max(t$correct_TR), ]
      p <- rep_file6(rk, "stagewise", t$learn, "RC"); if (is.na(p) || !file.exists(p)) { p <- Sys.glob(file.path("checks/independent", "*", "*", "*", rk, sprintf("stagewise_L%d_RC.rds", t$learn))); p <- p[1] }
      if (q == "F1") cat(t$learn_name, t$c, p, "\n"); add(id, "three stages", q, score4(mask_closed3(readRDS(p)), t$variant, t$c)$correct_sel[g], f$correct_sel[g]) } } }
print(L, digits = 3, row.names = FALSE); write.csv(L, paste0(D, "match.csv"), row.names = FALSE); cat("MATCH_DONE\n")
