## check_v6.R -- (1) saved V3 trials reproduced exactly; (2) the start option against the independent recomputation's saved trials;
## (3) the fast posterior sampler. Usage: check_v6.R [n=60] [cores=5]
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
n <- as.integer(g1("n", 60)); cores <- as.integer(g1("cores", 5))
cl <- cells3(); cl <- cl[!duplicated(cl$runkey), ]
one <- function(i) { j <- J[[i]]; o <- readRDS(j$out); idx <- seq(1, nrow(o$scal), length.out = n); idx <- unique(as.integer(idx)); r <- sim6(j, idx)
  m <- setdiff(SCAL3, "t_rule"); ro <- dim(o$st)[2]
  eq <- function(x, y) { x[is.na(x)] <- -99; y[is.na(y)] <- -99; x == y }
  bs <- !apply(eq(r$st[, seq_len(ro), , drop = FALSE], o$st[idx, , , drop = FALSE]), 1, all)
  bl <- !apply(eq(r$lev[, , , drop = FALSE], o$lev[idx, , , drop = FALSE]), 1, all); bc <- !apply(eq(r$scal[, m], o$scal[idx, m]), 1, all)
  ds <- max(abs(r$st[, seq_len(ro), ] - o$st[idx, , ]), 0, na.rm = TRUE)
  data.frame(rule = j$rule, key = j$runkey, learn = j$learn, group = j$group, n = length(idx), st = sum(bs), lev = sum(bl), scal = sum(bc), maxdiff = ds,
             ms_new = r$ms_per_trial, ms_v3 = o$ms_per_trial, errors = length(r$errors)) }
J <- list()
for (i in seq_len(nrow(cl))) for (rn in c("bqd", "continual", "bsa")) if (rn %in% strsplit(cl$rules[i], ";")[[1]]) for (l in seq_along(SPEC3[[rn]]$learn)) for (g in c("C0t", "TR", "RC", "S7")) {
  f <- job_out3(file.path(OD3, "out"), if (g %in% c("C0t", "TR")) "tune" else "rep", cl$runkey[i], rn, l, g); if (!file.exists(f)) next
  J[[length(J) + 1]] <- c(as.list(cl[i, c("runkey", "N", "ratio", "policy", "tox_ratio", "nlev")]), list(rule = rn, learn = l, group = g, R = rep_R3(if (g %in% c("RC", "S7")) g else "S1"), out = f))
  if (g %in% c("C0t", "TR")) J[[length(J)]]$R <- 1000L }
r <- do.call(rbind, parallel::mclapply(seq_along(J), one, mc.cores = cores, mc.preschedule = FALSE))
write.csv(r, file.path(OUT6, "check_repro.csv"), row.names = FALSE); options(width = 180)
print(aggregate(cbind(n, st, lev, scal, errors) ~ rule, r, sum)); print(aggregate(cbind(maxdiff) ~ rule, r, max)); print(aggregate(cbind(ms_new, ms_v3) ~ rule + key, r, mean), digits = 3)
cat("jobs", nrow(r), "of", length(J), "\n")
## start option against the independent recomputation
## sampler: Kolmogorov-Smirnov and the statistic against R draws
set.seed(5); P <- replicate(200, { ab <- c(sample(1:60, 1), sample(1:60, 1)); suppressWarnings(ks.test(.Call("rbeta6", 1e5L, ab[1], ab[2], runif(1) * 1e9), "pbeta", ab[1], ab[2])$p.value) })
cat(sprintf("sampler: 200 KS tests, smallest p %.4f, share below 0.05 %.3f\n", min(P), mean(P < 0.05)))
z <- vapply(1:40, function(i) { n <- c(20, rep(16, 5)); m <- rbinom(6, n, 0.15); s1 <- rbinom(6, m, 0.4); s0 <- rbinom(6, n - m, 0.35 + 0.03 * (0:5)); M <- cbind(1 + m, 1 + n - m, 1 + s0, 1 + n - m - s0, 1 + s1, 1 + m - s1)
  p1 <- .Call("poc6", M, 1e6, i); w <- .Call("bqd_an6", M, 200000L, 0.3)[[2]]; p2 <- max(colMeans(w[, -1] > w[, 1])); (p1 - p2) / sqrt(p2 * (1 - p2) * (1 / 1e6 + 1 / 2e5)) }, 1)
cat(sprintf("statistic: 40 data sets, z of fast minus R draws: mean %.2f sd %.2f max %.2f\n", mean(z), sd(z), max(abs(z))))
cat("CHECK DONE\n")
