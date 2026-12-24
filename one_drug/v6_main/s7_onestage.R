## s7_onestage.R -- LAGO with one stage, from the independent recomputation's trials (checks/independent/one_engine/out, learning setting 6: one stage, spread
## 1), cutoff at full precision, against F1, F2, F1L and the LAGO design. One tuning, so
## intervals are paired 95% intervals. The paused kinds use the continued trials (no interim, so no pause).
source("one_drug/v6_main/lib_v6a.R")
SPEC3$stagewise$learn$st1_sp1 <- list(n_stages = 1, spread = 1, rec_conf = 0.5, use_placebo = TRUE)
AE <- file.path(SIM6, "checks/independent/one_engine/out"); Y <- readRDS(file.path(OUTA, "scored_rc.rds")); R <- NULL
for (i in seq_len(nrow(CELLS))) { cl <- CELLS[i, ]; rk <- sub("_pause_", "_continue_", cl$runkey); f <- function(p, g) readRDS(job_out3(AE, p, rk, "stagewise", 6L, g))
  thr <- lapply(SETA3_NULLSET, function(g) thr3("stagewise", mask_closed3(f("tune", g))$st, 1)); k <- find_c6("stagewise", thr, cl$lim, 0.2, 0.9999)
  x <- f("rep", "RC"); s <- score3(x, 1, k$c); g <- s$ok & s$goal; y <- setNames(as.numeric(s$correct_sel[g]), x$scal[g, "seed"]); F <- max(vapply(c("S0", "S6", "S7"), function(q) mean(score3(f("rep", q), 1, k$c)$false_sel), 1))
  q <- lapply(c(FIXED6, "stagewise"), function(r) dm6(y, Y[[cl$cell_id]][[r]])); names(q) <- c(FIXED6, "stagewise")
  o <- data.frame(cell_id = cl$cell_id, c = k$c, primary = mean(y), max_false_held = F, unsafe_curves = mean(x$scal[, "share_unsafe"]))
  for (r in names(q)) { o[[paste0("d_", r)]] <- q[[r]][["d"]]; o[[paste0("mcse_", r)]] <- q[[r]][["m"]] }; R <- rbind(R, o) }
write.csv(R, file.path(OUTA, "onestage_v6.csv"), row.names = FALSE); x <- R; x[-1] <- round(x[-1], 4); options(width = 200); print(x, row.names = FALSE)
cat("mean over 23 kinds: one stage minus F1", mean(R$d_F1), "minus F1L", mean(R$d_F1L), "minus LAGO", mean(R$d_stagewise), "\nabove F1 (paired 95%):", R$cell_id[R$d_F1 - 1.96 * R$mcse_F1 > 0], "\nLAGO above one stage (paired 95%):", R$cell_id[R$d_stagewise + 1.96 * R$mcse_stagewise < 0], "\n")
