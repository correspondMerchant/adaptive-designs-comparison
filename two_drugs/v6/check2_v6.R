## check2_v6.R -- second route for the headline numbers. Uses the independent recomputation's own functions (checks/independent/recompute/two.R: truths
## rebuilt from the seeds, own statistics, own cutoff search and own choice of setting; it sources no simulation code) on
## the saved trials: six tunings, d, tau, df, interval for the pairs that step 2 asks for; compared with d2_2d_v6.csv.
source("checks/independent/recompute/two.R")
base <- function(rn) sub("v?[46]$", "", rn); NL <- c(NL, stagewise6 = 8); NV <- c(NV, stagewise6 = 1)
O <- file.path(S, "two_drugs/v6/out")
dirs <- function(ph) file.path(S, "two_drugs", c("v6", "v5", "v4", "v3"), "out", ph)
fnd <- function(ph, N, rn) { for (d in dirs(ph)) { p <- file.path(d, paste0("N", N)); if (length(Sys.glob(file.path(p, paste0(rn, "_L1_C0_2d_c*.rds"))))) return(p) }; stop("no tuning files ", ph, N, rn) }
rep2 <- function(N, rn, l) { for (d in dirs("rep")) { r <- load(file.path(d, paste0("N", N)), rn, l, "RC2"); if (!is.null(r)) return(r) }; stop("no reporting") }
.Y <- new.env()
Yof <- function(N, k) { q <- paste(N, k$rule, k$learn, k$variant, sprintf("%.17g", k$c)); if (is.null(.Y[[q]])) { s <- score(rep2(N, k$rule, k$learn), k$rule, k$variant, k$c, "goal"); .Y[[q]] <- s$cor[s$goal] }; .Y[[q]] }
.T <- new.env()
Ch <- function(r, N, rn, lm) { q <- paste(r, N, rn); if (is.null(.T[[q]])) .T[[q]] <- tune(fnd(if (r == 0) "tune" else paste0("tune_r", r), N, rn), rn, LMS, "goal"); t <- .T[[q]]; choose(t[t$lim == lm, ]) }
LMS <- c(.1, .05, .2); D <- read.csv(file.path(O, "d2_2d_v6.csv")); out <- NULL
Q <- list(c("T200_010", "ewoc2v4", "factorial"), c("T200_010", "ewoc2v4", "factorial5"), c("T200_020", "cei", "factorial"), c("T200_020", "cei", "factorial5"), c("T100_005", "stagewise6", "factorial"),
          c("T100_005", "stagewise6", "factorial5"), c("T100_005", "ewoc2", "factorial"), c("T100_005", "ewoc2", "factorial5"))
for (q in Q) { N <- as.numeric(substr(q[1], 2, 4)); lm <- as.numeric(substr(q[1], 6, 8)) / 100; e <- D[D$cell_id == q[1] & D$rule == base(q[2]) & D$vs == q[3], ]
  d <- m <- NULL; for (r in 0:5) { a <- Yof(N, Ch(r, N, q[2], lm)); b <- Yof(N, Ch(r, N, q[3], lm)); d <- c(d, mean(a - b)); m <- c(m, sd(a - b) / sqrt(length(a))) }
  t2 <- var(d); s2 <- m[1]^2 + t2; f <- s2^2 / (t2^2 / 5); cr <- qt(1 - .025 / 4, f)
  out <- rbind(out, data.frame(cell = q[1], rule = q[2], vs = q[3], d = d[1], d_d2 = e$d, mean = mean(d), mean_d2 = e$d_mean, tau = sqrt(t2), tau_d2 = e$tau, df = f, df_d2 = e$df, lo = d[1] - cr * sqrt(s2), lo_d2 = e$lo, each = paste(sprintf("%+.4f", d), collapse = " "))) }
options(width = 220); print(out, row.names = FALSE, digits = 4); write.csv(out, file.path(O, "check2_v6.csv"), row.names = FALSE)
cat(sprintf("CHECK2_V6 pairs=%d max|d diff|=%.5f max|lo diff|=%.5f same sign of lo=%s\n", nrow(out), max(abs(out$d - out$d_d2)), max(abs(out$lo - out$lo_d2)), all(sign(out$lo) == sign(out$lo_d2))))
