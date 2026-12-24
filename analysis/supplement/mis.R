## mis.R -- (a) constants of the planned trial (A05) used in the other kinds, (b) their false selection in the tuning scenarios,
## (c) second set of random curves in A05, A08, A11. Needs run_mis.R finished. Read only apart from calc/out/.
suppressWarnings(source("one_drug/v6_main/lib_v6a.R"))
D <- "analysis/supplement/"; OO <- paste0(D, "out/")
ch <- readRDS(file.path(OUTA, "chosen_v6a.rds")); cb <- readRDS(file.path(OUTB, "tune/chosen_v6.rds")); NEW <- c("bqd", "continual")
CH <- function(cid, rn) { x <- if (rn %in% NEW) cb else ch; x[x$cell_id == cid & x$rule == rn, ] }
fixst <- function(res) { if (res$job$rule == "bqd" && dim(res$st)[2] == 4) res$st <- res$st[, 3:4, , drop = FALSE]; res }
first <- function(f) { f <- f[!is.na(f)]; f <- f[file.exists(f)]; if (length(f)) f[1] else NA }
FMIS <- function(rk, rn, l, g) if (rn %in% NEW) first(c(job_out3(OUTB, "rep", rk, rn, l, g), paste0(D, "mis/", rk, "/", rn, "_L", l, "_", g, ".rds"))) else
  first(c(rep_file6(rk, rn, l, g), file.path(OD3, "out/rep_mis3", rk, paste0(rn, "_L", l, "_", g, ".rds"))))
FTUN <- function(rk, rn, l, g) if (rn %in% NEW) first(c(job_out3(OUTB, "tune", rk, rn, l, g), paste0(D, "mistune/", rk, "/", rn, "_L", l, "_", g, ".rds"), if (rn == "continual" && l <= 7) tune_file(rk, rn, l, g) else NA)) else tune_file(rk, rn, l, g)
m <- function(x) mean(as.numeric(x)); M <- list(); P <- list(); U <- list(); SCM <- list()
m3 <- read.csv(file.path(OD3, "out/summary_mis3_v3.csv"), stringsAsFactors = FALSE)
for (cid in unique(m3$cell_id)) { rk <- CELLS$runkey[CELLS$cell_id == cid]; Y <- list()
  for (rn in m3$rule[m3$cell_id == cid]) { k <- CH("A05", rn); s <- lapply(setNames(c("RC", "S0", "S6", "S7"), c("RC", "S0", "S6", "S7")), function(g) { f <- FMIS(rk, rn, k$learn, g); if (is.na(f)) stop("missing ", cid, rn, g); score4(fixst(readRDS(f)), k$variant, k$c) })
    g <- s$RC[s$RC$ok & s$RC$goal, ]; Y[[rn]] <- g$correct_sel; SCM[[paste(cid, rn)]] <- do.call(rbind, lapply(c('S0', 'S6', 'S7'), function(q) data.frame(cell_id = cid, rule = rn, scen = q, false = m(s[[q]]$false_sel), se = sd(s[[q]]$false_sel) / sqrt(nrow(s[[q]]))))); M[[paste(cid, rn)]] <- data.frame(cell_id = cid, rule = rn, primary = m(g$correct_sel), max_false_held = max(vapply(s[-1], function(x) m(x$false_sel), 1)))
    ft <- vapply(SETA3_NULLSET, function(q) { f <- FTUN(rk, rn, k$learn, q); if (is.na(f)) NA_real_ else fsel_at3(rn, thr3(rn, mask_closed3(fixst(readRDS(f)))$st, k$variant), k$c) }, 1); stopifnot(!anyNA(ft)); U[[paste(cid, rn)]] <- data.frame(cell_id = cid, rule = rn, max_tune = max(ft)) }
  P[[cid]] <- cbind(cell_id = cid, paired4(Y, "F1", FALSE)) }
w <- function(L, n) write.csv(do.call(rbind, L), paste0(OO, n, ".csv"), row.names = FALSE); w(M, "mis"); w(P, "mis_paired"); w(U, "mis_tune"); w(SCM, "mis_scen")
o <- do.call(rbind, M); o3 <- m3[match(paste(o$cell_id, o$rule), paste(m3$cell_id, m3$rule)), ]; k <- !o$rule %in% c(NEW, "bsa", "rarlisted")
cat("same as the saved values where the constants did not change:", max(abs(o$primary - o3$primary)[k]), "\n"); print(cbind(o[!k, ], old = o3$primary[!k]), row.names = FALSE, digits = 4)
u <- do.call(rbind, U); print(reshape(u, idvar = "cell_id", timevar = "rule", direction = "wide"), row.names = FALSE, digits = 3); cat("MIS_DONE\n")
