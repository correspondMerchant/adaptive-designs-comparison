# second_route_v6.R -- headline numbers by a second route: own selection code, own marginal probability (numerical integration over the
# center effect instead of the engine's quadrature), own goal cost (root of the goal line instead of the grid), own bisection-free cutoff
# (order statistic of the null trials), own interval. Shares only the stored end-of-trial fits and the random models. Run from the repository root.
source("centers/v6/common_v6.R")          # for file locations and constants only
F <- readRDS(file.path(V6B, "out", "final.rds")); Q <- F$Q
gl <- local({ x <- seq(-8, 8, length.out = 2001); w <- dnorm(x); list(x = x, w = w / sum(w)) })
pmarg <- function(eta, sd) vapply(eta, function(e) sum(gl$w * plogis(e + sd * gl$x)), 0)
own_pick_fit <- function(R, cut) { if (is.null(R)) return(c(NA, NA)); k <- which(plogis(R[, 1]) >= 0.60 + cut); if (length(k)) R[min(k), 2:3] else c(NA, NA) }
own_pick_lago <- function(o, conf) { if (!isTRUE(o$ok) || !isTRUE(o$reached)) return(c(NA, NA)); if (conf <= 0.5) return(o$gx)
  R <- o$R; k <- which(R[, "eta"] - qnorm(conf) * R[, "se"] >= log(0.6 / 0.4) - 1e-9); if (length(k)) R[min(k), c("x1", "x2")] else c(NA, NA) }
own_score <- function(cell, S, ids) { C <- use_cell(cell); CT <- curve_table_v3("report", C$icc); T <- CT[match(ids, CT$i), ]; sd <- sqrt(C$icc * pi^2 / 3 / (1 - C$icc))
  b0 <- uniroot(function(b) pmarg(b + BZ * Z_BAR, sd) - 0.25, c(-6, 4), tol = 1e-10)$root; g <- uniroot(function(e) pmarg(e, sd) - 0.60, c(-3, 6), tol = 1e-10)$root - b0 - BZ * Z_BAR
  reach <- T$b1 * 5 + T$b2 * 40 >= g; cst <- function(b1, b2) { r <- g - b1 - b2; if (r <= 0) return(sum(B_COST)); a1 <- 1 + pmin(4, r / b1); v1 <- if (b1 * 4 >= r) B_COST[1] * (1 + r / b1) + B_COST[2] else B_COST[1] * 5 + B_COST[2] * (1 + (r - 4 * b1) / b2)
    v2 <- if (b2 * 39 >= r) B_COST[1] + B_COST[2] * (1 + r / b2) else B_COST[2] * 40 + B_COST[1] * (1 + (r - 39 * b2) / b1); min(v1, v2) }
  oc <- mapply(cst, T$b1, T$b2); p <- rep(NA, nrow(S)); k <- !is.na(S[, 1]); p[k] <- pmarg(b0 + T$b1[k] * S[k, 1] + T$b2[k] * S[k, 2] + BZ * Z_BAR, sd)
  data.frame(ok = k & p >= 0.6 - 1e-9 & p <= 0.65 & S[, 1] * B_COST[1] + S[, 2] * B_COST[2] <= 1.1 * oc, short = k & p < 0.6 - 1e-9)[reach, ] }
own_design <- function(cell, ll, l) { q <- Q[Q$cell_id == cell & Q$lim == ll & Q$rule == l, ]; s <- sets6(l); s <- s[s$id == q$setting, ]; kind <- DES6[[l]]$kind; o <- sub("^(no|yes)_", "", s$opt); term <- startsWith(s$opt, "yes")
  g <- function(x) if (kind == "fit") x[[if (term) "fitS" else "fitN"]]$R else if (s$alloc %in% c("L3n", "L3s")) x[[o]] else x[[if (term) "wS" else "wN"]][[o]]
  stat <- function(x) { x <- g(x); if (kind == "fit") if (is.null(x)) -Inf else plogis(max(x[, 1])) - 0.6 else if (!isTRUE(x$ok) || !isTRUE(x$reached)) -Inf else max(0.5, pnorm(max(x$R[, "z"]))) }
  cuts <- vapply(NULLSET_V3, function(t) { v <- sort(vapply(read6(cell, "tune", 0L, s$alloc, s$run, t)$st, stat, 0), decreasing = TRUE); v[floor(as.numeric(ll) * 1000) + 1] }, 0)
  cut <- max(cuts, DES6[[l]]$crange[1]) + if (kind == "fit") 1e-12 else 1e-10; X <- read6(cell, "report", 0L, s$alloc, s$run, "RCURVE")
  S <- t(vapply(X$st, function(x) as.numeric(if (kind == "fit") own_pick_fit(g(x), cut) else own_pick_lago(g(x), cut)), c(0, 0))); r <- own_score(cell, S, X$rows$i)
  cat(sprintf("%s %s %-4s %-14s cutoff own %.5f table %.5f | correct own %.4f table %.4f | shortfall own %.4f table %.4f | n %d\n", cell, ll, l, q$setting, cut, q$c, mean(r$ok), q$primary, mean(r$short), q$shortfall, nrow(r))); r }
a <- commandArgs(trailingOnly = TRUE)              # cell limit design ...
for (z in strsplit(a, ",")) { A <- own_design(z[1], z[2], z[3]); q <- Q[Q$cell_id == z[1] & Q$lim == z[2] & Q$rule == z[3], ]
  for (rf in z[-(1:3)]) { B <- own_design(z[1], z[2], rf); x <- A$ok - B$ok; r <- F$Z[F$Z$cell_id == z[1] & F$Z$lim == z[2] & F$Z$rule == z[3], paste0("diff_", rf)]; n <- length(r); t2 <- if (n > 1) sum((r - mean(r))^2) / (n - 1) else 0
    m2 <- sum((x - mean(x))^2) / (length(x) - 1) / length(x); df <- if (t2 > 0) (m2 + t2)^2 * (n - 1) / t2^2 else 1e9; h <- qt(0.025 / q$K, df, lower.tail = FALSE) * sqrt(m2 + t2)
    cat(sprintf("  minus %s: own %+.4f (%.4f) interval [%.4f, %.4f] | table %+.4f (%.4f) [%.4f, %.4f] tunings %d\n", rf, mean(x), sqrt(m2), mean(x) - h, mean(x) + h, q[[paste0("d_", rf)]], q[[paste0("m_", rf)]], q[[paste0("lo_", rf)]], q[[paste0("hi_", rf)]], n)) } }
cat("SECOND_ROUTE_DONE\n")
