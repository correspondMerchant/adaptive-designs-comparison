## checks/independent/verdicts: own re-scoring code for the one-drug set (does not source lib_v3.R)
S <- "./"
AD <- paste0(S, "checks/independent/verdicts/")
lo50 <- 0  # logit(0.50)
## matrix trials x levels of "largest cutoff at which this level is selectable" (selection iff c <= T), -Inf if never
Tmat <- function(res, rn, v) {
  st <- res$st; L <- dim(st)[3]; n <- dim(st)[1]
  g <- function(k) matrix(st[, k, ], n, L)
  T <- switch(rn,
    F1 = , F2 = , F1d5 = g(v) - 0.5 + 1e-12, threestage = , continual = g(v) - 0.5 + 1e-9,
    stagewise = , F1L = { e <- g(1); s <- g(2); z <- pnorm((e - lo50 + 1e-12) / s); z[!is.na(s) & s <= 0] <- as.numeric(e[!is.na(s) & s <= 0] >= 0); z },
    cobe = g(1), bsa = g(v), bqd = g(v), rarlisted = if (v == 1) g(1) else g(2) - 0.5)
  T[is.na(T)] <- -Inf
  op <- matrix(res$lev[, 4, ], n, L); T[!is.na(op) & op == 0] <- -Inf      # closed at the end
  T
}
RNG <- list(F1 = c(-.1, .3), F2 = c(-.1, .3), F1d5 = c(-.1, .3), stagewise = c(.2, .9999), F1L = c(.2, .9999), threestage = c(-.1, .3), continual = c(-.1, .3),
            cobe = c(.2, .9999), bsa = c(0, .9999), bqd = c(0, .9995))
rng <- function(rn, v) if (rn == "rarlisted") (if (v == 1) c(.2, .9999) else c(-.1, .3)) else RNG[[rn]]
NV <- c(F1 = 6, F2 = 6, F1d5 = 6, stagewise = 1, F1L = 1, threestage = 1, continual = 1, cobe = 1, bsa = 2, bqd = 2, rarlisted = 2)
NL <- c(F1 = 1, F2 = 1, F1d5 = 1, stagewise = 5, F1L = 1, threestage = 7, continual = 7, cobe = 10, bsa = 2, bqd = 4, rarlisted = 4)
rowmax <- function(T) do.call(pmax, as.data.frame(T))
## false selection at c given the per-trial maxima (bqd: strict, or gate off at c <= 0)
fs <- function(rn, m, c) if (rn == "bqd") mean(if (c <= 0) is.finite(m) else m > c) else mean(m >= c)
## smallest admissible cutoff: my own order-statistic search
find_c <- function(rn, ms, lim, r) {
  if (max(sapply(ms, function(m) fs(rn, m, r[1]))) <= lim + 1e-12) return(list(c = r[1], met = TRUE))
  if (max(sapply(ms, function(m) fs(rn, m, r[2]))) > lim + 1e-12) return(list(c = r[2], met = FALSE))
  ## (k+1)-th largest of each null must be excluded
  t0 <- max(sapply(ms, function(m) { k <- floor(lim * length(m) + 1e-9); sort(m, decreasing = TRUE)[k + 1] }))
  if (rn == "bqd") return(list(c = max(t0, 0), met = TRUE))
  a <- unlist(ms); a <- a[a > t0]
  list(c = max(r[1], min(c(a, r[2]))), met = TRUE)
}
sel <- function(rn, T, c) { ok <- if (rn == "bqd") (if (c <= 0) is.finite(T) else T > c) else T >= c
  j <- max.col(ok, "first"); j[!ok[cbind(seq_along(j), j)]] <- NA
  if (rn %in% c("bsa", "bqd")) { f <- max.col(is.finite(T), "first"); f[!is.finite(T[cbind(seq_along(f), f)])] <- NA; j <- ifelse(!is.na(j) & j == f, j, NA) }
  j }
correct <- function(res, j) { cl <- matrix(res$lev[, 1, ], dim(res$lev)[1]); x <- cl[cbind(seq_along(j), j)]; as.numeric(!is.na(j) & !is.na(x) & x == 1) }
unsafeshare <- function(res) mean(res$scal[, "share_unsafe"], na.rm = TRUE)
NUL <- c("C0", "C0n", "C0t")
tune_all <- function(dir, rn, nulls = NUL) lapply(seq_len(NL[[rn]]), function(l) {
  f <- file.path(dir, sprintf("%s_L%d_%s.rds", rn, l, c(nulls, "TR")))
  if (!all(file.exists(f))) return(NULL)
  r <- lapply(f, readRDS); names(r) <- c(nulls, "TR")
  lapply(seq_len(NV[[rn]]), function(v) list(l = l, v = v, m = lapply(r[nulls], function(x) rowmax(Tmat(x, rn, v))),
    T = Tmat(r$TR, rn, v), cls = matrix(r$TR$lev[, 1, ], dim(r$TR$lev)[1]), us = unsafeshare(r$TR))) })
## choose setting; wN: list of index vectors for resampling the null trials, wT: index for TR
pick <- function(A, rn, lim, iN = NULL, iT = NULL) {
  R <- NULL
  for (al in A) for (a in al) {
    m <- if (is.null(iN)) a$m else Map(function(x, i) x[i], a$m, iN)
    fc <- find_c(rn, m, lim, rng(rn, a$v)); j <- sel(rn, a$T, fc$c)
    x <- a$cls[cbind(seq_along(j), j)]; y <- as.numeric(!is.na(j) & !is.na(x) & x == 1); if (!is.null(iT)) y <- y[iT]
    R <- rbind(R, data.frame(l = a$l, v = a$v, c = fc$c, met = fc$met, F = max(sapply(m, function(q) fs(rn, q, fc$c))), y = mean(y), us = a$us)) }
  P <- R[R$met & R$us <= .2, ]; if (!nrow(P)) P <- R[R$met, ]
  w <- if (nrow(P)) P[order(-round(P$y, 10), round(P$F, 10), P$l, P$v), ][1, ] else R[order(round(R$F, 10), -round(R$y, 10), R$l, R$v), ][1, ]
  w$n <- nrow(R); w }
rd <- function(f) read.csv(paste0(S, f), stringsAsFactors = FALSE)
