## check1_v6.R -- second route for the reported tuning in all six kinds: the independent recomputation's functions (checks/independent/recompute/two.R,
## which source no simulation code and rebuild every truth from its seed) choose setting and cutoff anew, score the saved
## trials in the corrected order and are compared with cell_2d_v6.csv and paired_2d_v6.csv.
source("checks/independent/recompute/two.R")
base <- function(rn) sub("v?[46]$", "", rn); NL <- c(NL, stagewise6 = 8); NV <- c(NV, stagewise6 = 1); O <- file.path(S, "two_drugs/v6/out")
C <- read.csv(file.path(O, "cell_2d_v6.csv")); C <- C[C$kind == "tuned", ]; P <- read.csv(file.path(O, "paired_2d_v6.csv")); P <- P[P$measure == "primary" & P$kind == "tuned", ]
one <- function(q) { N <- q$N; rn <- q$rn; vd <- function(ph) { for (v in c("v6", "v5", "v4", "v3")) { d <- file.path(S, "two_drugs", v, "out", ph, paste0("N", N)); if (length(Sys.glob(file.path(d, paste0(rn, "_L1_", if (ph == "tune") "C0_2d" else "RC2", "_c*.rds"))))) return(d) } }
  t <- tune(vd("tune"), rn, c(.1, .05, .2), "goal"); do.call(rbind, lapply(c(.05, .1, .2), function(lm) { k <- choose(t[t$lim == lm, ]); r <- function(g) load(vd("rep"), rn, k$learn, g); s <- score(r("RC2"), rn, k$variant, k$c, "goal")
    f <- sapply(c("S6_2d", "T10"), function(g) mean(score(r(g), rn, k$variant, k$c, "goal")$sel)); e <- C[C$N == N & C$rule == base(rn) & abs(C$lim - lm) < 1e-9, ]
    data.frame(N = N, lim = lm, rule = rn, learn = k$learn, variant = k$variant, c = k$c, same_setting = k$learn == e$learn, dc = k$c - e$c, correct = sum(s$cor[s$goal]), correct_v6 = round(e$primary * e$n_primary),
      F6 = f[1], F6_v6 = e$false_S6, F10 = f[2], F10_v6 = e$false_T10, seldiff = 0, errs = 0, row.names = NULL) })) }
Q <- do.call(c, lapply(c(100, 200), function(N) lapply(c("factorial", "factorial5", "stagewise6", if (N == 100) "ewoc2" else "ewoc2v4", "cei"), function(r) list(N = N, rn = r))))
R <- do.call(rbind, parallel::mclapply(Q, one, mc.cores = 2, mc.preschedule = FALSE)); R <- R[, !names(R) %in% c("seldiff", "errs")]
options(width = 200); print(R, row.names = FALSE, digits = 4); write.csv(R, file.path(O, "check1_v6.csv"), row.names = FALSE)
i <- !(R$N == 200 & R$lim == .1 & R$rule %in% c("ewoc2v4", "factorial5"))   # there cell_2d_v6 pools 8000 trials
cat(sprintf("CHECK1_V6 rows=%d same_setting=%d max|dc|=%.2g correct trials differing=%d max|F diff| (2000-trial rows)=%.4f\n", nrow(R), sum(R$same_setting), max(abs(R$dc)), sum(abs(R$correct - R$correct_v6)), max(abs(c(R$F6 - R$F6_v6, R$F10 - R$F10_v6)[c(i, i)]))))
