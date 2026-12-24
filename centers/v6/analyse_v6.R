# analyse_v6.R -- V6 centers: scoring, step 1 / step 2 results, first step, step 6. Usage (from the repository root): analyse_v6.R <screen|final> <cores>
# screen: results with tau = 0 and the normal quantile (which designs need repeated tunings); needs report1 only
# final:  all tables; needs report1, report2 and the repetitions that screen asks for
source("centers/v6/common_v6.R")
a <- commandArgs(trailingOnly = TRUE); PH <- a[1]; CORES <- as.integer(a[2])
FULL <- PH == "final"; FIXED <- c("B2", "B2L"); LL <- c("0.05", "0.10", "0.20")
STAGES <- c(B2 = 3, B2L = 3, B2m = 3, B3 = 3, `B3-2` = 2, B1 = 3, B5 = 3, B5s = 3)
lb <- function(x) sprintf("%.2f", as.numeric(x))
kof <- function(cell) if (cell == "B_main_icc0.100") 7 else 4                   # designs compared with the fixed factorial (as V5)
m1 <- function(d) c(mean(d), sd(d) / sqrt(length(d)))

choices <- function(cell) {                        # one row per design and limit; mis-planned = the ICC 0.10 choice of the same size
  C <- CELLS6[CELLS6$cell_id == cell, ]; rd <- function(id) { x <- read.csv(file.path(V6B, "cells", id, "tune_table.csv"), stringsAsFactors = FALSE); x[x$chosen, ] }
  H <- rd(cell); H$lim_label <- lb(H$lim)
  if (cell != sprintf("B_%s_icc0.100", C$design)) { M <- rd(sprintf("B_%s_icc0.100", C$design)); M <- M[abs(M$lim - 0.10) < 1e-9, ]; M$lim_label <- "misplanned"; H <- rbind(H, M) }
  if (is_main_cell(C$design, C$icc)) for (ch in fromJSON(file.path(V3B, "cells", cell, "chosen.json"), simplifyVector = FALSE)) if (ch$design %in% OLD6) {
    x <- H[1, ]; x[] <- NA; x$cell_id <- cell; x$design <- ch$design; x$setting <- ch$setting; x$run <- ch$run; x$opt <- ch$opt; x$learning <- ch$learning; x$lim <- ch$lim
    x$c <- ch$c; x$fsel_max <- ch$fsel_max; x$tune_correct <- ch$tune_correct; x$tune_status <- ch$status; x$lim_label <- lb(ch$lim); x$stage_term <- "-"; H <- rbind(H, x) }
  H
}
.RD <- new.env()
score1 <- function(C, ch, t, need_test = TRUE) {   # score table of one choice on one truth
  if (ch$design %in% OLD6) { X <- read_runs_v3(saved_dir(C$cell_id, "report"), ch$design, ch$run, t); S <- select_v3(DES_V3[[ch$design]]$kind, X$st, ch$opt, ch$c) }
  else { k <- paste(C$cell_id, ch$alloc, ch$alloc_run, t); if (is.null(.RD[[k]])) .RD[[k]] <- read_rep6(C$cell_id, ch$alloc, ch$alloc_run, t, need_test); X <- .RD[[k]]
    S <- sel6(DES6[[ch$design]]$kind, ch$alloc, ch$opt, X$st, ch$c) }
  s <- score_v3(S, X$rows, t, C$icc, C$design); attr(s, "errors") <- X$errors; s
}
first_step <- function(info, lim, cand, allow = 0.05) {   # V3 rule among the designs `cand`
  info$eligible <- info$fsel_heldout <= lim + 0.03; e <- info$eligible & info$rule %in% cand
  info$best <- FALSE; if (any(e)) info$best[which(e)[which.max(info$primary[e])]] <- TRUE
  info$shortfall_ok <- info$shortfall <= info$shortfall[info$rule == "B2"] + allow + 1e-12
  info$cand <- info$rule %in% cand; info
}
within <- function(info, D) { b <- info$rule[info$best]; vapply(seq_len(nrow(info)), function(i) { if (!info$eligible[i] || !info$cand[i] || !length(b)) return(FALSE)
  if (info$rule[i] == b) return(TRUE); d <- m1(D[[info$rule[i]]] - D[[b]]); d[1] - 1.96 * d[2] > -0.03 }, TRUE) }

one_cell <- function(cell) {
  C <- use_cell(cell); .SV3 <<- list(icc = C$icc, k = MATCH_K, S = scen_v3(C$icc)); CH <- choices(cell)
  if (!FULL) CH <- CH[CH$lim_label != "misplanned", ]
  tr <- if (FULL) c(rep_scen_v3(C$design, C$icc), "RCURVE") else c("BS0", "BS7", "RCURVE"); NC <- c(main = "24+8", large = "48+16")[[C$design]]
  O <- list(sum = list(), pair = list(), rec = list(), sim = list(), cat = list(), tst = list(), al = list(), s5 = list(), share = list(), res = list())
  add <- function(w, x) O[[w]][[length(O[[w]]) + 1]] <<- x
  key <- function(ll) data.frame(cell_id = cell, design = C$design, centers = NC, icc = C$icc, lim = ll, stringsAsFactors = FALSE)
  for (ll in unique(CH$lim_label)) { H <- CH[CH$lim_label == ll, ]; H <- H[order(match(H$design, c(names(DES6), OLD6))), ]; SC <- list(); lim <- if (ll == "misplanned") 0.10 else as.numeric(ll)
    for (i in seq_len(nrow(H))) { SC[[H$design[i]]] <- list(); for (t in tr) { s <- score1(C, H[i, ], t, FULL); P <- parts_v4(s, t); for (p in names(P)) SC[[H$design[i]]][[p]] <- P[[p]]
        if (FULL) for (p in names(P)) add("sum", cbind(data.frame(cell_id = cell, N = c(main = 32, large = 64)[[C$design]], ratio = NA, policy = NA, lim = ll, tox_ratio = NA, n_levels = NA, centers = NC,
          icc = C$icc, stages = STAGES[[H$design[i]]], rule = H$design[i], object = if (H$design[i] %in% OLD6) DES_V3[[H$design[i]]]$obj else H$alloc[i], scen = p, design = C$design, reps = nrow(P[[p]]), failed = attr(s, "errors"),
          setting = H$setting[i], learning = H$learning[i], opt = H$opt[i], c_name = if (H$design[i] %in% OLD6) DES_V3[[H$design[i]]]$c_name else DES6[[H$design[i]]]$c_name, c = H$c[i], tune_status = H$tune_status[i],
          tune_fsel_max = H$fsel_max[i], tune_correct = H$tune_correct[i], reachable = if (nrow(P[[p]])) P[[p]]$reachable[1] else NA, net_fired = sum(P[[p]]$net_fired), stringsAsFactors = FALSE),
          summ_v21(P[[p]]), data.frame(meetings = MEET_V4[[H$design[i]]], stage_term = H$stage_term[i], stringsAsFactors = FALSE))) } }
    labs <- H$design; ids <- lapply(SC, function(s) s$RAND$i); stopifnot(all(vapply(ids, identical, TRUE, ids[[1]])))
    D <- lapply(SC, function(s) as.numeric(s$RAND$sel_correct)); mn <- function(l, p, m) mean(SC[[l]][[p]][[m]])
    info <- data.frame(rule = labs, setting = H$setting, stage_term = H$stage_term, c = H$c, primary = vapply(D, mean, 0), primary_mcse = vapply(D, function(d) m1(d)[2], 0),
      shortfall = vapply(labs, mn, 0, "RAND", "sel_short"), costly = vapply(labs, mn, 0, "RAND", "sel_costly"), none = vapply(labs, mn, 0, "RAND", "sel_none"),
      fsel_BS0 = vapply(labs, mn, 0, "BS0", "false_sel"), fsel_BS7 = vapply(labs, mn, 0, "BS7", "false_sel"), meetings = MEET_V4[labs], stringsAsFactors = FALSE, row.names = NULL)
    info$fsel_heldout <- pmax(info$fsel_BS0, info$fsel_BS7); info$shortfall_diff <- info$shortfall - info$shortfall[info$rule == "B2"]
    x0 <- first_step(info, lim, labs); fx <- c(if (x0$eligible[x0$rule == "B2"]) "B2", if (x0$eligible[x0$rule == "B2L"] && x0$shortfall_ok[x0$rule == "B2L"]) "B2L")
    info <- first_step(info, lim, setdiff(labs, setdiff("B2L", fx))); info$within_margin <- within(info, D); info$recommended <- info$within_margin & info$shortfall_ok; info$tradeoff <- info$within_margin & !info$shortfall_ok
    y <- first_step(info, lim, setdiff(labs, "B2L")); y$within_margin <- within(y, D); info$recommended_noB2L <- y$within_margin & y$shortfall_ok; info$best_noB2L <- y$best
    info$fixed <- info$rule %in% FIXED; info$fixed_eligible <- info$rule %in% fx
    for (rf in FIXED) { z <- vapply(D, function(d) m1(d - D[[rf]]), c(0, 0)); info[[paste0("d_", rf)]] <- z[1, ]; info[[paste0("m_", rf)]] <- z[2, ] }
    b <- info$rule[info$best]; z <- vapply(D, function(d) if (length(b)) m1(d - D[[b]]) else c(NA, NA), c(0, 0)); info$diff_best <- z[1, ]; info$diff_best_mcse <- z[2, ]
    info$K <- kof(cell); zq <- qnorm(1 - 0.025 / info$K)
    info$above_tau0 <- !info$fixed & info$eligible & vapply(seq_len(nrow(info)), function(i) all(vapply(fx, function(rf) info[[paste0("d_", rf)]][i] - zq[i] * info[[paste0("m_", rf)]][i] > 0, TRUE)), TRUE)
    if (FULL) { gs <- setdiff(rep_scen_v3(C$design, C$icc), c("BS0", "BS7", "BS4")); info$scen_mean <- vapply(labs, function(l) mean(vapply(gs, function(p) mn(l, p, "sel_correct"), 0)), 0)
      info$scen_short_mean <- vapply(labs, function(l) mean(vapply(gs, function(p) mn(l, p, "sel_short"), 0)), 0); info$ph3 <- vapply(labs, mn, 0, "RAND", "ph3"); info$fsel_RANDnull <- vapply(labs, mn, 0, "RAND_null", "false_sel")
      for (rf in unique(c("B2", "B2L", b))) for (l in setdiff(labs, rf)) for (p in c("RAND", "RAND_null", rep_scen_v3(C$design, C$icc))) add("pair", cbind(paired_v21(SC[[l]][[p]], SC[[rf]][[p]], data.frame(cell_id = cell, lim = ll, scen = p), l, rf),
        ref_kind = if (identical(rf, b) && rf %in% FIXED) "fixed=best" else if (rf %in% FIXED) "fixed" else "best"))
      for (p in names(SC[[1]])) { for (m in c("sel_correct", "sel_short")) { q <- paired_sim_v4(lapply(SC, `[[`, p), setdiff(labs, "B2"), "B2", m, kof(cell)); add("sim", cbind(key(ll), data.frame(part = p), q)) }
        for (i in seq_along(labs)) add("cat", cbind(key(ll), data.frame(rule = labs[i], setting = H$setting[i], c = H$c[i], part = p, reachable = SC[[i]][[p]]$reachable[1], t(categories_v4(SC[[i]][[p]])), false_sel = mean(SC[[i]][[p]]$false_sel)))) }
      for (l in labs) { s <- mm(SC[[l]]$BS0$test_sig); add("tst", cbind(key(ll), data.frame(rule = l, n = nrow(SC[[l]]$BS0), reject_BS0 = s[1], reject_BS0_mcse = s[2], level = ALPHA_V21[[C$design]], reject_minus_level = s[1] - ALPHA_V21[[C$design]], sel_and_reject_BS0 = mean(SC[[l]]$BS0$conf_go))))
        s <- m1(SC[[l]]$BS5$sel_correct); u <- m1(SC[[l]]$BS5$sel_short); add("s5", cbind(key(ll), data.frame(rule = l, setting = info$setting[info$rule == l], n = nrow(SC[[l]]$BS5), correct = s[1], correct_mcse = s[2], shortfall = u[1], shortfall_mcse = u[2],
          d_B2 = mean(SC[[l]]$BS5$sel_correct) - mean(SC$B2$BS5$sel_correct), d_B2_mcse = m1(SC[[l]]$BS5$sel_correct - SC$B2$BS5$sel_correct)[2], none = mean(SC[[l]]$BS5$sel_none), above = mean(SC[[l]]$BS5$sel_costly)))) }
      for (al in c(0.02, 0.03, 0.05, 0.10)) { w <- info; w$shortfall_ok <- w$shortfall <= w$shortfall[w$rule == "B2"] + al + 1e-12; w$recommended <- w$within_margin & w$shortfall_ok; w$tradeoff <- w$within_margin & !w$shortfall_ok; w$allowance <- al
        w$diff_fixed <- w$d_B2; w$diff_fixed_mcse <- w$m_B2; w$row_text <- rec_line_v4(w); w$better_than_fixed <- w$rule != "B2" & w$d_B2 - 1.96 * w$m_B2 > 0; add("al", cbind(key(ll), w[, c("rule", "primary", "primary_mcse", "shortfall", "fsel_heldout", "meetings", "diff_best", "diff_best_mcse", "diff_fixed", "diff_fixed_mcse", "eligible", "best", "within_margin", "shortfall_ok", "recommended", "tradeoff", "better_than_fixed", "allowance", "row_text")])) }
      for (l in c("B3", "B3-2", "B2m")) { g <- m1(D[[l]] - D$B2); f <- m1(D$B2L - D$B2); h <- m1(D[[l]] - D$B2L); s <- function(x, y) mean(SC[[x]]$RAND$sel_short) - mean(SC[[y]]$RAND$sel_short)
        if (l != "B2m") add("share", cbind(key(ll), data.frame(rule = l, gain = g[1], gain_mcse = g[2], final_rule = f[1], final_rule_mcse = f[2], allocation = h[1], allocation_mcse = h[2], share_final_rule = f[1] / g[1], short_final_rule = s("B2L", "B2"), short_allocation = s(l, "B2L")))) } }
    add("rec", cbind(key(ll), info)); O$res[[ll]] <- D
  }
  c(lapply(O[setdiff(names(O), "res")], function(x) do.call(rbind, x)), list(res = O$res))
}
R <- mclapply(CELLS6$cell_id, one_cell, mc.cores = min(CORES, 8), mc.preschedule = FALSE); names(R) <- CELLS6$cell_id
for (x in R) if (inherits(x, "try-error")) stop(as.character(x))
J <- function(w) do.call(rbind, c(lapply(unname(R), `[[`, w), list(make.row.names = FALSE))); wr <- function(x, f) write.csv(x, file.path(V6B, f), row.names = FALSE)
V <- J("rec")
show <- function(x) for (i in seq_len(nrow(x))) cat(sprintf("%-18s %s %-4s %-18s c %.4f corr %.4f short %.4f held %.3f elig %d | B2 %+.4f (%.4f) B2L %+.4f (%.4f) fixelig %d step1 %s%s above0 %s\n", x$cell_id[i], x$lim[i], x$rule[i], x$setting[i], x$c[i], x$primary[i], x$shortfall[i],
  x$fsel_heldout[i], x$eligible[i], x$d_B2[i], x$m_B2[i], x$d_B2L[i], x$m_B2L[i], x$fixed_eligible[i], if (x$best[i]) "best " else "", if (x$recommended[i]) "rec" else if (x$tradeoff[i]) "tradeoff" else "-", x$above_tau0[i]))
if (!FULL) { wr(V, "out/screen_tau0.csv"); show(V); N <- V[V$above_tau0, c("cell_id", "lim", "rule")]; cat("\nNEED REPEATED TUNINGS:\n"); print(N, row.names = FALSE); cat("SCREEN_DONE\n"); quit(save = "no") }

# ---------------------------------------------------------------- step 2: repeated tunings
Q <- V[V$lim %in% LL, ]; need <- Q[Q$above_tau0, ]; nc <- unique(Q$cell_id)
al_of <- function(l) unique(sets6(l)$alloc); have <- function(cell, l) all(vapply(1:(NTUNINGS - 1L), function(r) all(vapply(al_of(l), function(al) { s <- src6(cell, "tune", r, al); length(list.files(s$dir, pattern = paste0("^", s$lab, "_r.*_TCURVE_c.*rds$"))) >= 4 }, TRUE)), TRUE))
RP <- expand.grid(cell = nc, rep = 1:(NTUNINGS - 1L), stringsAsFactors = FALSE)
rep_one <- function(cell, r) {
  labs <- names(DES6)[vapply(names(DES6), function(l) have(cell, l), TRUE)]; if (!all(FIXED %in% labs)) return(NULL)
  TT <- tune6(cell, r, labs); C <- use_cell(cell, 0L); TT <- TT[TT$chosen, ]; o <- list()
  for (ll in LL) { H <- TT[lb(TT$lim) == ll, ]; S <- lapply(seq_len(nrow(H)), function(i) { s <- score1(C, H[i, ], "RCURVE", FALSE); s[s$reachable, ] }); names(S) <- H$design
    hf <- function(i) { f <- function(t) { if (is.null(read6(cell, "report", 0L, H$alloc[i], H$alloc_run[i], t))) return(NA); mean(score1(C, H[i, ], t, FALSE)$false_sel) }; max(f("BS0"), f("BS7")) }   # NA: screening run without trials on BS0, BS7
    for (i in seq_len(nrow(H))) { l <- H$design[i]; d <- m1(S[[l]]$sel_correct - S$B2$sel_correct); e <- m1(S[[l]]$sel_correct - S$B2L$sel_correct)
      o[[length(o) + 1]] <- data.frame(cell_id = cell, rep = r, lim = ll, rule = l, setting = H$setting[i], c = H$c[i], option = H$opt[i], met = H$met[i], tune_fsel_max = H$fsel_max[i], tune_correct = H$tune_correct[i],
        primary = mean(S[[l]]$sel_correct), shortfall = mean(S[[l]]$sel_short), diff_B2 = d[1], diff_B2_mcse = d[2], diff_B2L = e[1], diff_B2L_mcse = e[2], short_diff_B2 = mean(S[[l]]$sel_short) - mean(S$B2$sel_short), fsel_heldout = hf(i), stringsAsFactors = FALSE) } }
  do.call(rbind, o)
}
rr <- mclapply(seq_len(nrow(RP)), function(k) rep_one(RP$cell[k], RP$rep[k]), mc.cores = CORES, mc.preschedule = FALSE); for (x in rr) if (inherits(x, "try-error")) stop(as.character(x))
Z <- do.call(rbind, rr); P0 <- Q[!(Q$rule %in% OLD6), ]
r0 <- data.frame(cell_id = P0$cell_id, rep = 0, lim = P0$lim, rule = P0$rule, setting = P0$setting, c = P0$c, option = sub("^r[0-9]_", "", P0$setting), met = TRUE, tune_fsel_max = NA, tune_correct = NA, primary = P0$primary, shortfall = P0$shortfall,
  diff_B2 = P0$d_B2, diff_B2_mcse = P0$m_B2, diff_B2L = P0$d_B2L, diff_B2L_mcse = P0$m_B2L, short_diff_B2 = P0$shortfall_diff, fsel_heldout = P0$fsel_heldout)
Z <- rbind(r0, Z); Z$diff_B2_lo95 <- Z$diff_B2 - 1.96 * Z$diff_B2_mcse; Z$diff_B2_hi95 <- Z$diff_B2 + 1.96 * Z$diff_B2_mcse; Z <- Z[order(Z$cell_id, Z$lim, Z$rule, Z$rep), ]; wr(Z, "reps_centers_v6.csv")
for (rf in FIXED) for (nm in c("tau2_", "n_", "mean_", "df_", "crit_", "lo_", "hi_")) Q[[paste0(nm, rf)]] <- NA_real_
for (i in seq_len(nrow(Q))) { z <- Z[Z$cell_id == Q$cell_id[i] & Z$lim == Q$lim[i] & Z$rule == Q$rule[i], ]
  for (rf in FIXED) if (Q$rule[i] != rf) { d <- z[[paste0("diff_", rf)]]; n <- length(d); m <- Q[[paste0("m_", rf)]][i]; D0 <- Q[[paste0("d_", rf)]][i]; p <- 1 - 0.025 / Q$K[i]
    t2 <- if (n == NTUNINGS) var(d) else 0; df <- if (t2 > 0) (m^2 + t2)^2 / (t2^2 / (n - 1)) else Inf; cr <- qt(p, df); se <- sqrt(m^2 + t2)
    v <- c(t2, max(n, 1), if (n) mean(d) else D0, df, cr, D0 - cr * se, D0 + cr * se); for (j in 1:7) Q[[paste0(c("tau2_", "n_", "mean_", "df_", "crit_", "lo_", "hi_")[j], rf)]][i] <- v[j] } }
miss <- need[!vapply(seq_len(nrow(need)), function(i) have(need$cell_id[i], need$rule[i]), TRUE), c("cell_id", "lim", "rule")]; if (nrow(miss)) { cat("MISSING REPETITIONS\n"); print(miss) }
fxel <- function(cell, ll) Q$rule[Q$cell_id == cell & Q$lim == ll & Q$fixed_eligible]
Q$better <- vapply(seq_len(nrow(Q)), function(i) !Q$fixed[i] && Q$eligible[i] && all(vapply(fxel(Q$cell_id[i], Q$lim[i]), function(rf) Q[[paste0("lo_", rf)]][i] > 0, TRUE)), TRUE)
Q$final <- FALSE
for (cell in nc) for (ll in LL) { k <- which(Q$cell_id == cell & Q$lim == ll); w <- k[Q$recommended[k] & Q$better[k]]; if (length(w)) Q$final[w] <- TRUE else { f <- k[Q$fixed_eligible[k]]; Q$final[f[which.max(Q$primary[f])]] <- TRUE } }
Q$final_noB2L <- FALSE; for (cell in nc) for (ll in LL) { k <- which(Q$cell_id == cell & Q$lim == ll); w <- k[Q$recommended_noB2L[k] & Q$better[k]]; if (length(w)) Q$final_noB2L[w] <- TRUE else Q$final_noB2L[k[Q$rule[k] == "B2"]] <- TRUE }

# ---------------------------------------------------------------- step 6: change from V5, one rule after the other (limit 0.10, six kinds)
V5B <- list(B_main_icc0.020 = c("B3", "B3-2"), B_main_icc0.100 = c("B3", "B3-2"), B_main_icc0.362 = character(0), B_large_icc0.020 = c("B3", "B3-2"), B_large_icc0.100 = c("B3", "B3-2"), B_large_icc0.362 = character(0))
V5F <- list(B_main_icc0.020 = "B2", B_main_icc0.100 = c("B3", "B3-2"), B_main_icc0.362 = "B2", B_large_icc0.020 = "B3-2", B_large_icc0.100 = "B3", B_large_icc0.362 = "B2")
T5 <- (0.0121^2 + 0.0085^2) / 2; c4 <- read.csv(file.path(V4B, "c4_reps.csv")); c4 <- c4[c4$lim == 0.1, ]; T5 <- mean(vapply(c("B3", "B3-2"), function(l) var(c4$diff_B2[c4$rule == l]), 0))
ch <- list(); for (cell in names(V5B)) { q <- Q[Q$cell_id == cell & Q$lim == "0.10", ]; zq <- qnorm(1 - 0.025 / q$K); ad <- !q$fixed & q$eligible; f <- fxel(cell, "0.10")
  s1 <- ad & q$d_B2 - zq * sqrt(q$m_B2^2 + T5) > 0; s2 <- s1; if ("B2L" %in% f) s2 <- s2 & q$d_B2L - zq * sqrt(q$m_B2L^2 + T5) > 0
  j <- function(x) if (length(x)) paste(sort(x), collapse = " ") else "none"; rc <- function(b, col) j(if (any(b & q[[col]])) q$rule[b & q[[col]]] else "fixed")
  ch[[cell]] <- data.frame(cell_id = cell, better_V5 = j(V5B[[cell]]), better_D3 = j(q$rule[s1]), better_D3_D1 = j(q$rule[s2]), better_V6 = j(q$rule[q$better]), rec_V5 = j(ifelse(V5F[[cell]] == "B2", "fixed", V5F[[cell]])),
    rec_D3 = rc(s1, "recommended_noB2L"), rec_D3_D1 = rc(s2, "recommended"), rec_V6 = j(q$rule[q$final]), step1_V6 = j(q$rule[q$recommended]), fixed_eligible = j(f)) }
ch <- do.call(rbind, ch); wr(ch, "changes_centers_v6.csv")

# ---------------------------------------------------------------- files
S <- J("sum"); wr(S, "summary_centers_v6.csv"); P <- J("pair"); wr(P, "paired_centers_v6.csv"); wr(J("sim"), "c1_paired_v6.csv"); wr(J("cat"), "c1_categories_v6.csv"); wr(J("tst"), "c1_test_BS0_v6.csv"); wr(J("al"), "c1_rec_v6.csv")
V$diff_fixed <- V$d_B2; V$diff_fixed_mcse <- V$m_B2; V$better_than_fixed <- V$rule != "B2" & V$d_B2 - 1.96 * V$m_B2 > 0; wr(V, "rec_inputs_centers_v6.csv"); wr(Q, "verdicts_centers_v6.csv")
s5 <- J("s5"); wr(s5, "scenario5_centers_v6.csv"); sh <- J("share"); wr(sh, "shares_centers_v6.csv")
G <- J("cat"); mx <- do.call(rbind, lapply(split(G, list(G$cell_id, G$lim, G$rule), drop = TRUE), function(x) { sc <- x[x$part %in% setdiff(unique(x$part[grepl("^BS", x$part)]), c("BS0", "BS7")), ]; rn <- x[x$part %in% c("RAND", "RAND_below", "RAND_at", "RAND_above"), ]
  data.frame(x[1, c("cell_id", "design", "centers", "icc", "lim", "rule")], mcse_max_scen = max(sc$sel_correct_mcse), mcse_max_scen_at = sc$part[which.max(sc$sel_correct_mcse)], mcse_RAND = rn$sel_correct_mcse[rn$part == "RAND"], mcse_max_random = max(rn$sel_correct_mcse, na.rm = TRUE)) })); wr(mx, "c1_mcse_max_v6.csv")
TT <- do.call(rbind, lapply(nc, function(c) read.csv(file.path(V6B, "cells", c, "tune_table.csv")))); TT$lim <- lb(TT$lim); wr(TT, "tuning_centers_v6.csv")
A <- read.csv(file.path(V3B, "rec_inputs_centers_v3.csv")); cat(sprintf("trial errors in reporting %d, net_fired %d\n", sum(S$failed), sum(S$net_fired)))
show(V[V$lim == "0.10", ]); print(ch, row.names = FALSE); cat("FINAL_DONE\n"); saveRDS(list(Q = Q, Z = Z, ch = ch, s5 = s5, sh = sh, res = lapply(R, `[[`, "res"), miss = miss), file.path(V6B, "out", "final.rds"))
