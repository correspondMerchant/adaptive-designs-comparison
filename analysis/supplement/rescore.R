## rescore.R -- trial-level quantities of the one-drug supplementary tables, at the present constants of every design.
## Read only: saved trials of v3, v4, v5, v6. Output: CSVs in analysis/supplement/out/. Usage: rescore.R cores=1
suppressWarnings(source("one_drug/v6_main/lib_v6a.R"))
D <- "analysis/supplement/"; OO <- paste0(D, "out/"); dir.create(OO, showWarnings = FALSE)
a <- commandArgs(TRUE); cores <- as.integer(sub("cores=", "", c(grep("^cores=", a, value = TRUE), "cores=1")[1]))
ch <- readRDS(file.path(OUTA, "chosen_v6a.rds")); cb <- readRDS(file.path(OUTB, "tune/chosen_v6.rds"))
YF <- readRDS(file.path(OUTA, "scored_rc_final.rds")); SN <- c("S1", "S2", "S3", "S4", "S5", "S8"); ALLS <- paste0("S", 0:8)
CH <- function(cid, rn) { x <- if (rn %in% c("bqd", "continual")) cb else ch; x[x$cell_id == cid & x$rule == rn, ] }
fixst <- function(res) { if (res$job$rule == "bqd" && dim(res$st)[2] == 4) res$st <- res$st[, 3:4, , drop = FALSE]; res }
FILE <- function(rk, rn, l, g) { if (rn %in% c("bqd", "continual")) { f <- job_out3(OUTB, "rep", rk, rn, l, g); if (file.exists(f)) return(f); if (rn == "bqd" || l > 7) return(NA) }; rep_file6(rk, rn, l, g) }
SC <- function(cid, rn, g, k = CH(cid, rn), c = k$c) { rk <- CELLS$runkey[CELLS$cell_id == cid]; f <- FILE(rk, rn, k$learn, g); if (is.na(f)) stop(cid, rn, g, " no trials"); score4(fixst(readRDS(f)), k$variant, c) }
m <- function(x) mean(as.numeric(x)); se <- function(x) sd(as.numeric(x)) / sqrt(length(x))
one <- function(cid) { cl <- CELLS[CELLS$cell_id == cid, ]; T <- list(); Y <- list()
  for (rn in RULES_OF(cid)) { k <- CH(cid, rn); s <- lapply(setNames(c("RC", ALLS), c("RC", ALLS)), function(g) SC(cid, rn, g, k)); rc <- s$RC[s$RC$ok, ]; g <- rc[rc$goal, ]; ng <- rc[!rc$goal, ]
    stopifnot(identical(as.numeric(g$correct_sel), as.numeric(YF[[cid]][[rn]])))
    b <- data.frame(cell_id = cid, rule = rn)
    T$cat[[rn]] <- cbind(b, n = nrow(g), none = m(!g$sel), below = m(g$low), correct = m(g$correct_sel), above = m(g$above), unsafe = m(g$unsafe_sel), w65 = m(g$cw65), w70 = m(g$cw70), cgo_correct = m(g$cgo & g$correct_sel),
                       rcnull = m(ng$false_sel), rcnull_se = se(ng$false_sel), unsafe_rc = m(rc$share_unsafe))
    for (q in ALLS) T$scen[[paste(rn, q)]] <- cbind(b, scen = q, n = nrow(s[[q]]), correct = m(s[[q]]$correct_sel), correct_se = se(s[[q]]$correct_sel), false = m(s[[q]]$false_sel), false_se = se(s[[q]]$false_sel),
                       unsafe = m(s[[q]]$share_unsafe), unsafe_se = se(s[[q]]$share_unsafe), cgo = m(s[[q]]$cgo), cgo_se = se(s[[q]]$cgo))
    Y$y[[rn]] <- g$correct_sel; Y$w65[[rn]] <- g$cw65; Y$w70[[rn]] <- g$cw70 }
  p <- paired4(Y$y[names(Y$y) != "F1L"], "F1"); T$pair <- list(cbind(cell_id = cid, p))
  for (w in c("w65", "w70")) T$win[[w]] <- cbind(cell_id = cid, window = w, paired4(Y[[w]][names(Y[[w]]) != "F1L"], "F1", FALSE)[, c("rule", "diff", "mcse", "lo95", "hi95")])
  ## cutoffs tuned without the toxic tuning scenario; setting of the full tuning kept
  Z <- list(); W <- list()
  for (rn in setdiff(RULES_OF(cid), "F1L")) { k <- CH(cid, rn); tf <- function(g) { if (rn %in% c("bqd", "continual")) { f <- job_out3(OUTB, "tune", cl$runkey, rn, k$learn, g); if (file.exists(f)) return(f) }; tune_file(cl$runkey, rn, k$learn, g) }
    thr <- lapply(c("C0", "C0n"), function(g) thr3(rn, mask_closed3(fixst(readRDS(tf(g))))$st, k$variant)); rg <- if (rn == "bqd") c(0, 0.99999) else c_range3(rn, k$variant); fc <- find_c6(rn, thr, cl$lim, rg[1], rg[2])
    s <- lapply(setNames(c("RC", "S0", "S6", "S7"), c("RC", "S0", "S6", "S7")), function(g) SC(cid, rn, g, k, fc$c)); rc <- s$RC[s$RC$ok, ]; g <- rc[rc$goal, ]; f <- vapply(s[-1], function(x) m(x$false_sel), 1)
    W[[rn]] <- data.frame(cell_id = cid, rule = rn, lim = cl$lim, c_full = k$c, c_two = fc$c, primary = m(g$correct_sel), false_S0 = f[[1]], false_S6 = f[[2]], false_S7 = f[[3]], max_false_held = max(f), unsafe_curves = m(rc$share_unsafe), duration = m(rc$duration), meetings = m(rc$n_meetings)); Z[[rn]] <- g$correct_sel }
  W <- do.call(rbind, W); r <- rec_rule4(W, Z, cl$lim, pause = cl$policy == "pause"); W$eligible <- r$eligible; W$best <- r$best; p <- paired4(Z, "F1"); i <- match(W$rule, p$rule)
  W$diff <- p$diff[i]; W$lo95 <- p$lo95[i]; W$hi95 <- p$hi95[i]; W$lo_maxt <- p$lo_maxt[i]; T$nulls <- list(W)
  lapply(T, function(x) do.call(rbind, x)) }
R <- parallel::mclapply(CELLS$cell_id, function(x) tryCatch(one(x), error = function(e) paste(x, conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
bad <- vapply(R, is.character, TRUE); if (any(bad)) print(unlist(R[bad])); R <- R[!bad]
for (n in c("cat", "scen", "pair", "win", "nulls")) write.csv(do.call(rbind, lapply(R, `[[`, n)), paste0(OO, n, ".csv"), row.names = FALSE)
## ten doses against the fixed design on five of them
rk <- CELLS$runkey[CELLS$cell_id == "A23"]; k5 <- read.csv(file.path(OD4, "out/o8/o8_tuning.csv"), stringsAsFactors = FALSE)
f5 <- score4(readRDS(job_out3(file.path(OD4, "out"), "rep", rk, "F1d5", 1, "RC")), k5$variant, k5$c, SETA3_LEVELS10); g5 <- f5[f5$ok & f5$goal, ]
Y <- c(list(F1d5 = as.numeric(g5$correct_sel)), YF$A23[setdiff(names(YF$A23), "F1L")]); stopifnot(all(names(YF$A23$F1) == g5$seed))
write.csv(cbind(paired4(Y, "F1d5"), primary = vapply(Y[-1], mean, 1), F1d5 = mean(Y[[1]])), paste0(OO, "tendose.csv"), row.names = FALSE)
## repeated tunings, one row per kind, design and tuning
L <- list(); for (f in list.files(file.path(OUTA, "reps"), full.names = TRUE)) { b <- sub(".rds", "", basename(f)); if (grepl("_s0", b)) next; p <- strsplit(b, "_")[[1]]; x <- readRDS(f); if (length(x$y) < 10) next
  o <- function(r) readRDS(file.path(OUTA, "reps", paste0(p[1], "_", r, ".rds")))$y
  for (i in 1:10) { d <- lapply(FIXED6, function(r) if (r == p[2]) c(NA, NA) else dm6(x$y[[i]], o(r)[[i]]))
    L[[length(L) + 1]] <- data.frame(cell_id = p[1], rule = p[2], tuning = i, learn_name = x$k$learn_name[i], variant = x$k$variant_name[i], c = x$k$c[i], primary = mean(x$y[[i]]), d_F1 = d[[1]][1], m_F1 = d[[1]][2], d_F2 = d[[2]][1], m_F2 = d[[2]][2], d_F1L = d[[3]][1], m_F1L = d[[3]][2]) } }
write.csv(do.call(rbind, L), paste0(OO, "reps.csv"), row.names = FALSE)
cat("RESCORE_DONE cells", length(R), "failed", sum(bad), "\n")
