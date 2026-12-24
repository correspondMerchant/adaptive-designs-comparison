## rescore_o12_v4.R -- items O1 and O2: re-scoring of the saved V3 reporting trials
## of every one-drug cell x design at the V3 chosen constants (tuned column of one_drug/v3/out/tune/chosen_v3.csv;
## the V3 files are only read). With extra=F1L (after item O4) the F1L column is added from the V4 reporting trials.
## Tables (one CSV per table, under out/o1/ and out/o2/):
##  O1 categories.csv   selection categories (none, below the goal, correct, effective above the window, unsafe) on
##                      the reporting curves with a goal and per numbered scenario S1-S5, S8; they add to 1
##     phase3.csv       P(phase III success) on the curves with a goal and on all curves
##     scenarios.csv    correct selection per numbered scenario with MCSE, scenario mean
##     false.csv        false selection in S0, S6, S7 and on the random curves without a goal, with MCSE
##     unsafe.csv       share of patients on unsafe doses: mean over the curves, mean and largest over S0-S8
##     goalpos.csv      correct selection by goal position (below / at / above the start dose 0.6), counts
##     paired.csv       paired differences from F1 on the curves with a goal (mean of per-curve differences, 4
##                      decimals), MCSE, paired 95%, Bonferroni (K = designs other than F1 in the cell), max-t 95%
##     equivN.csv       fixed-design equivalent N of the primary and of the ends of the paired 95% interval
##     finaltest.csv    rejection rate of the one-sided final test (confirmed go: selection and the concurrent-placebo
##                      z test, one-sided 0.025) in S0; P(confirmed selection) and P(confirmed correct selection) on
##                      the curves with a goal
##     learning.csv     learning settings and analysis variants tuned per cell x design
##  O2 window.csv       correct selection with the upper end of the window at 0.60 (V3), 0.65, 0.70 (primary and
##                      scenario mean); paired_window.csv: paired differences from F1 with paired 95% intervals
## Usage: Rscript --no-init-file one_drug/v4/rescore_o12_v4.R [cores=3] [cells=all] [extra=F1L] [tag=]
source("one_drug/v4/lib_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
cores <- as.integer(arg("cores", "3")); extra <- arg("extra", ""); tag <- arg("tag", "")
cells <- cells3(); wc <- arg("cells", "all"); if (wc != "all") cells <- cells[cells$cell_id %in% strsplit(wc, ",")[[1]], ]
ch <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
ch4f <- file.path(OD4, "out", "tune", "chosen_v4.csv")
ch4 <- if (file.exists(ch4f)) read.csv(ch4f, stringsAsFactors = FALSE) else NULL
tt <- read.csv(file.path(OD3, "out", "tune", "tune_table_v3.csv"), stringsAsFactors = FALSE)
SN <- c("S1", "S2", "S3", "S4", "S5", "S8")
r4 <- function(x) round(x, 4)

one_cell <- function(i) {
  cl <- cells[i, ]; rk <- cl$runkey
  rules <- strsplit(cl$rules, ";")[[1]]; if (nzchar(extra)) rules <- c(rules, strsplit(extra, ",")[[1]])
  T <- list(); Y <- list(); W <- list()
  for (rn in rules) {
    k <- if (rn == "F1L") { if (is.null(ch4)) next; ch4[ch4$cell_id == cl$cell_id & ch4$rule == rn, ] }
         else ch[ch$cell_id == cl$cell_id & ch$rule == rn, ]
    if (!nrow(k) || is.na(k$learn[1])) next
    sc <- load_col4(rk, rn, k$learn[1], k$variant[1], k$c[1])
    if (is.null(sc)) { message(cl$cell_id, " ", rn, ": reporting trials missing"); next }
    rc <- sc$RC[sc$RC$ok, ]; g <- rc[rc$goal, ]
    st_i <- which.min(abs(attr(sc$RC, "levels") - 0.6))
    base <- data.frame(cell_id = cl$cell_id, N = cl$N, ratio = cl$ratio, policy = cl$policy, lim = cl$lim,
                       tox_ratio = cl$tox_ratio, n_levels = cl$nlev, rule = rn, learn_name = k$learn_name[1],
                       variant = k$variant_name[1], c = k$c[1])
    cat_rows <- rbind(cbind(truth = "RC_goal", cats4(g)), do.call(rbind, lapply(SN, function(t) cbind(truth = t, cats4(sc[[t]])))))
    T$categories[[rn]] <- cbind(base, cat_rows)
    T$phase3[[rn]] <- cbind(base, p3_goal = mean(g$p3), p3_all = mean(rc$p3), n_goal = nrow(g), n_all = nrow(rc))
    sm <- do.call(cbind, lapply(SN, function(t) setNames(data.frame(mean(sc[[t]]$correct_sel), mcse4(sc[[t]]$correct_sel)),
                                                         c(t, paste0(t, "_mcse")))))
    T$scenarios[[rn]] <- cbind(base, sm, scen_mean = mean(vapply(SN, function(t) mean(sc[[t]]$correct_sel), 1)))
    ng <- rc[!rc$goal, ]
    fs <- do.call(cbind, lapply(c("S0", "S6", "S7"), function(t) setNames(data.frame(mean(sc[[t]]$false_sel),
                  mcse4(sc[[t]]$false_sel)), c(t, paste0(t, "_mcse")))))
    T$false[[rn]] <- cbind(base, fs, RC_nogoal = mean(ng$false_sel), RC_nogoal_mcse = mcse4(ng$false_sel), n_nogoal = nrow(ng),
                           max_held = max(vapply(c("S0", "S6", "S7"), function(t) mean(sc[[t]]$false_sel), 1)))
    us <- vapply(SETA2_SCENARIOS, function(t) mean(sc[[t]]$share_unsafe), 1)
    T$unsafe[[rn]] <- cbind(base, unsafe_curves = mean(rc$share_unsafe), unsafe_scen_mean = mean(us),
                            unsafe_scen_max = max(us), unsafe_scen_argmax = names(us)[which.max(us)])
    gp <- function(x) data.frame(mean(g$correct_sel[x]), mcse4(g$correct_sel[x]), sum(x))
    T$goalpos[[rn]] <- cbind(base, setNames(cbind(gp(g$goal_i < st_i), gp(g$goal_i == st_i), gp(g$goal_i > st_i)),
      c("below", "below_mcse", "n_below", "at", "at_mcse", "n_at", "above", "above_mcse", "n_above")))
    T$finaltest[[rn]] <- cbind(base, reject_S0 = mean(sc$S0$cgo), reject_S0_mcse = mcse4(sc$S0$cgo),
                               sel_S0 = mean(sc$S0$sel), cgo_goal = mean(g$cgo), cgo_correct_goal = mean(g$cgo & g$correct_sel),
                               primary = mean(g$correct_sel))
    nl <- length(SPEC3[[rn]]$learn); nv <- length(SPEC3[[rn]]$variants)
    T$learning[[rn]] <- cbind(base, n_learning = nl, n_variants = nv, n_tuned = nl * nv,
      n_meeting_limit = if (rn == "F1L") NA else k$n_meet[1])
    T$window[[rn]] <- cbind(base, primary_060 = mean(g$cw60), primary_065 = mean(g$cw65), primary_070 = mean(g$cw70),
      scen_060 = mean(vapply(SN, function(t) mean(sc[[t]]$cw60), 1)), scen_065 = mean(vapply(SN, function(t) mean(sc[[t]]$cw65), 1)),
      scen_070 = mean(vapply(SN, function(t) mean(sc[[t]]$cw70), 1)),
      check_060 = isTRUE(all.equal(g$cw60, g$correct_sel)))
    Y[[rn]] <- data.frame(seed = g$seed, y = g$correct_sel, w65 = g$cw65, w70 = g$cw70)
  }
  if (!"F1" %in% names(Y)) return(lapply(T, function(x) do.call(rbind, x)))
  seeds <- Reduce(intersect, lapply(Y, `[[`, "seed"))
  al <- function(col) lapply(Y, function(d) d[[col]][match(seeds, d$seed)])
  pf <- paired4(al("y"), "F1")
  T$paired <- list(cbind(cell_id = cl$cell_id, lim = cl$lim, pf))
  f1p <- mean(Y$F1$y)
  eq <- data.frame(cell_id = cl$cell_id, ratio = cl$ratio, rule = c("F1", pf$rule), primary = c(f1p, f1p + pf$diff),
                   lo95 = c(NA, f1p + pf$lo95), hi95 = c(NA, f1p + pf$hi95))
  eq$equivN <- equivN4(eq$primary, cl$ratio); eq$equivN_lo <- equivN4(eq$lo95, cl$ratio); eq$equivN_hi <- equivN4(eq$hi95, cl$ratio)
  eq$N <- cl$N
  T$equivN <- list(eq)
  pw <- rbind(cbind(window = 0.60, paired4(al("y"), "F1", FALSE)), cbind(window = 0.65, paired4(al("w65"), "F1", FALSE)),
              cbind(window = 0.70, paired4(al("w70"), "F1", FALSE)))
  T$paired_window <- list(cbind(cell_id = cl$cell_id, pw[, c("window", "rule", "versus", "n_pairs", "diff", "mcse", "lo95", "hi95")]))
  lapply(T, function(x) do.call(rbind, x))
}
res <- parallel::mclapply(seq_len(nrow(cells)), function(i) tryCatch(one_cell(i), error = function(e) {
  message("cell ", cells$cell_id[i], ": ", conditionMessage(e)); NULL }), mc.cores = min(cores, nrow(cells)), mc.preschedule = FALSE)
res <- res[!vapply(res, is.null, TRUE)]
o1 <- c("categories", "phase3", "scenarios", "false", "unsafe", "goalpos", "paired", "equivN", "finaltest", "learning")
o2 <- c("window", "paired_window")
for (nm in c(o1, o2)) {
  d <- do.call(rbind, lapply(res, `[[`, nm)); if (is.null(d)) next
  num <- vapply(d, is.numeric, TRUE); keep <- c("N", "ratio", "lim", "tox_ratio", "n_levels", "c", "n_pairs", "K", "n_goal", "n_all")
  for (k in names(d)[num & !names(d) %in% keep]) d[[k]] <- r4(d[[k]])
  dd <- file.path(OD4, "out", if (nm %in% o1) "o1" else "o2"); dir.create(dd, showWarnings = FALSE, recursive = TRUE)
  write.csv(d, file.path(dd, paste0(nm, tag, ".csv")), row.names = FALSE)
  cat(sprintf("%s%s: %d rows\n", nm, tag, nrow(d)))
}
ft <- do.call(rbind, lapply(res, `[[`, "finaltest")); w <- do.call(rbind, lapply(res, `[[`, "window"))
cat(sprintf("rescore_o12_v4: %d cells; window 0.60 equals the V3 correct selection in every row: %s\n", length(res), all(w$check_060)))
