## alt.R -- second set of random curves in A05, A08, A11 with the present constants, against F1 and against F1L. Writes calc/out/alt*.csv.
suppressWarnings(source("one_drug/v6_main/lib_v6a.R"))
D <- "analysis/supplement/"; OO <- paste0(D, "out/")
ch <- readRDS(file.path(OUTA, "chosen_v6a.rds")); cb <- readRDS(file.path(OUTB, "tune/chosen_v6.rds")); NEW <- c("bqd", "continual")
CH <- function(cid, rn) { x <- if (rn %in% NEW) cb else ch; x[x$cell_id == cid & x$rule == rn, ] }
fixst <- function(res) { if (res$job$rule == "bqd" && dim(res$st)[2] == 4) res$st <- res$st[, 3:4, , drop = FALSE]; res }
first <- function(f) { f <- f[!is.na(f)]; f <- f[file.exists(f)]; if (length(f)) f[1] else NA }
FMIS <- function(rk, rn, l, g) if (rn %in% NEW) first(c(job_out3(OUTB, "rep", rk, rn, l, g), paste0(D, "mis/", rk, "/", rn, "_L", l, "_", g, ".rds"))) else
  first(c(rep_file6(rk, rn, l, g), file.path(OD3, "out/rep_mis3", rk, paste0(rn, "_L", l, "_", g, ".rds"))))
FTUN <- function(rk, rn, l, g) if (rn %in% NEW) first(c(job_out3(OUTB, "tune", rk, rn, l, g), if (rn == "continual" && l <= 7) tune_file(rk, rn, l, g) else NA)) else tune_file(rk, rn, l, g)
m <- function(x) mean(as.numeric(x)); M <- list(); P <- list(); U <- list(); SCM <- list()
w <- function(L, n) write.csv(do.call(rbind, L), paste0(OO, n, ".csv"), row.names = FALSE)
A <- list(); AR <- list(); for (cid in c("A05", "A08", "A11")) { rk <- CELLS$runkey[CELLS$cell_id == cid]; Y <- list()
  for (rn in RULES_OF(cid)) { k <- CH(cid, rn); f <- if (rn %in% NEW) paste0(D, "alt/", rk, "/", rn, "_L", k$learn, "_ALT.rds") else job_out3(file.path(OD4, "out"), "rep", paste0(rk, "_alt"), rn, k$learn, "RC"); x <- fixst(readRDS(f)); x$job$group <- "RC"; x$job$curves <- "alt"
    s <- score4(x, k$variant, k$c); g <- s[s$ok & s$goal, ]; Y[[rn]] <- g$correct_sel; if (rn == "F1") sd0 <- g$seed else stopifnot(identical(sd0, g$seed)) }
  AR[[cid]] <- cbind(cell_id = cid, paired4(Y, "F1L", FALSE)); p <- paired4(Y, "F1", FALSE); A[[cid]] <- rbind(data.frame(cell_id = cid, rule = "F1", primary = m(Y$F1), diff = NA, mcse = NA, lo95 = NA, hi95 = NA), data.frame(cell_id = cid, rule = p$rule, primary = vapply(Y[p$rule], m, 1), p[, c("diff", "mcse", "lo95", "hi95")])) }
w(A, "alt"); w(AR, "alt_rule")
print(do.call(rbind, A), row.names = FALSE, digits = 3); print(do.call(rbind, AR), row.names = FALSE, digits = 3); cat("ALT_DONE\n")
