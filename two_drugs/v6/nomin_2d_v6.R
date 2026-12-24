## nomin_2d_v6.R -- the supplementary table without our minimum of three observed patients at the selected pair: every
## design tuned anew without it (tuning_choice_nomin_r0_N<N>.rds), scored on the surfaces and in Scenarios 6 and 10, with
## the eligibility rule and the first step unchanged. Writes cell_2d_v6_nomin.csv (columns of cell_2d_v6.csv) for d2_2d_v6.R.
## A setting without reporting trials stops the script unless partial=yes (then the row is left out and printed).
source("two_drugs/v6/lib_2d_v6.R")
MIN3 <- FALSE; partial <- "partial=yes" %in% commandArgs(TRUE)
ch <- do.call(rbind, lapply(c(100, 200), function(N) readRDS(file.path(OUT6, sprintf("tuning_choice_nomin_r0_N%d.rds", N)))))
ref <- read.csv(file.path(OUT6, "cell_2d_v6.csv"), stringsAsFactors = FALSE); ref <- ref[ref$kind == "tuned", ]
nm <- c(stagewise6 = "stagewise", ewoc2v4 = "ewoc2"); Y <- list(); rows <- list()
for (i in seq_len(nrow(ch))) { x <- ch[i, ]; ru <- if (x$rule %in% names(nm)) nm[[x$rule]] else x$rule
  f <- list(RC2 = find_files2d("rep", x$N, x$rule, x$learn, "RC2", 10), S6 = find_files2d("rep", x$N, x$rule, x$learn, "S6_2d", 4), T10 = find_files2d("rep", x$N, x$rule, x$learn, "T10", 4))
  if (any(vapply(f, is.null, TRUE))) { cat("no reporting trials:", x$cell_id, x$rule, "L", x$learn, "\n"); if (!partial) stop("incomplete"); next }
  if (x$cell_id == "T200_010") for (g in c("S6", "T10")) f[[g]] <- c(f[[g]], Sys.glob(file.path(OUT5, "elig/N200", sprintf("%s_L%d_%s_c*.rds", x$rule, x$learn, if (g == "S6") "S6_2d" else "T10"))))
  s <- lapply(f, function(q) { r <- combine2d3(q); stopifnot(!length(r$errors)); score2d3(r, x$variant, x$c) }); g <- s$RC2[s$RC2$goal5, ]
  Y[[paste(x$cell_id, ru)]] <- g$correct_sel; o <- ref[ref$cell_id == x$cell_id & ref$rule == ru, ]
  rows[[length(rows) + 1]] <- data.frame(cell_id = x$cell_id, N = x$N, lim = x$lim, rule = ru, kind = "tuned", learn = x$learn, setting = x$setting, variant = x$variant_name, c = x$c,
    tuning_status = x$status, primary = mean(g$correct_sel), primary_mcse = sd(g$correct_sel) / sqrt(nrow(g)), n_primary = nrow(g), low_goal = mean(g$low), high_goal = mean(g$high), none_goal = mean(!g$sel),
    max_false_held = max(mean(s$S6$false_sel), mean(s$T10$false_sel)), false_S6 = mean(s$S6$false_sel), false_T10 = mean(s$T10$false_sel), n_S6 = nrow(s$S6), n_T10 = nrow(s$T10),
    unsafe_curves = mean(s$RC2$share_unsafe), sel_below3 = mean(s$RC2$net), key = x$rule, primary_with_min3 = o$primary, max_false_held_with_min3 = o$max_false_held, eligible_with_min3 = o$eligible, stringsAsFactors = FALSE) }
C <- do.call(rbind, rows); C$eligible <- C$max_false_held <= C$lim + .03 + 1e-12 & C$unsafe_curves <= LIM_UNSAFE3 + 1e-12; C$best <- NA; C$recommended <- FALSE
for (cid in unique(C$cell_id)) { w <- which(C$cell_id == cid); e <- w[C$eligible[w]]; b <- e[which.max(C$primary[e])]; C$best[w] <- C$rule[b]
  for (j in e) { d <- Y[[paste(cid, C$rule[j])]] - Y[[paste(cid, C$rule[b])]]; C$recommended[j] <- j == b || mean(d) - 1.96 * sd(d) / sqrt(length(d)) > -.03 } }
write.csv(C, file.path(OUT6, "cell_2d_v6_nomin.csv"), row.names = FALSE); options(width = 200)
print(C[, c("cell_id", "rule", "setting", "variant", "c", "primary_with_min3", "primary", "max_false_held", "n_T10", "eligible", "recommended", "sel_below3")], row.names = FALSE, digits = 3)
cat("NOMIN_2D_V6 rows", nrow(C), "of", nrow(ch), "\n")
