## s8_second.R -- second route for the results: tuning, cutoff search, selection and scoring by the independent recomputation's own code
## (checks/independent/verdicts/lib1.R, which does not source the project library), own t interval, for given kinds and one design.
## Usage: Rscript --no-init-file s8_second.R cells=A07,A10 rule=stagewise [tag=_final]
source("checks/independent/verdicts/lib1.R")
A6 <- paste0(S, "one_drug/v6_main/out/"); a <- commandArgs(TRUE); g <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(paste0("^", k, "="), "", x[1]) else d }
cs <- strsplit(g("cells", ""), ",")[[1]]; ad <- g("rule", "stagewise"); tag <- g("tag", ""); C <- rd("one_drug/v3/out/cells_v3.csv"); V <- read.csv(paste0(A6, "verdict_long", tag, ".csv"))
D0 <- paste0(S, c("one_drug/v3/out/", "one_drug/v4/out/")); DR <- paste0(S, c("one_drug/v6_main/out/", "one_drug/v4/out/", "one_drug/v5/out/", "checks/independent/verdicts/runs/")); DP <- paste0(S, c("one_drug/v6_main/out/", "one_drug/v3/out/", "one_drug/v4/out/", "one_drug/v5/out/", "checks/independent/verdicts/runs/"))
ff <- function(dirs, sub, k, r, rn, l, q) { ks <- unique(c(k, if (rn %in% c("F1", "F1L")) sub("pause", "continue", k))); p <- unlist(lapply(ks, function(z) sprintf("%s%s/%s%s/%s_L%d_%s.rds", dirs, sub, z, if (r > 0) paste0("_rep", r) else "", rn, l, q))); p <- p[file.exists(p)]; if (!length(p)) stop("missing ", k, rn, l, q, r); p[1] }
ta <- function(k, r, rn) lapply(seq_len(NL[[rn]]), function(l) if (rn == "cobe" && l > 8) NULL else { q <- c(NUL, "TR"); R <- lapply(setNames(q, q), function(z) readRDS(ff(if (r == 0) D0 else DR, "tune", k, r, rn, l, z)))
  lapply(seq_len(NV[[rn]]), function(v) list(l = l, v = v, m = lapply(R[NUL], function(x) rowmax(Tmat(x, rn, v))), T = Tmat(R$TR, rn, v), cls = matrix(R$TR$lev[, 1, ], dim(R$TR$lev)[1]), us = unsafeshare(R$TR))) })
DB <- paste0(S, c("one_drug/v6_main/out/bqd_continual/", "one_drug/v6_bqd_continual/out/", "one_drug/v3/out/")); if (ad == "continual") { NL["continual"] <- 14; D0 <- c(DB, D0); DR <- c(DB[1], DR); DP <- c(DB, DP) }   # 14 settings, trials of one_drug/v6_bqd_continual first
bad <- 0
for (cc in cs) { cl <- C[C$cell_id == cc, ]; Y <- parallel::mclapply(expand.grid(r = 0:9, rn = c("F1", "F2", "F1L", ad), stringsAsFactors = FALSE) |> (\(e) split(e, seq_len(nrow(e))))(), function(e) { w <- pick(ta(cl$runkey, e$r, e$rn), e$rn, cl$lim); x <- readRDS(ff(DP, "rep", cl$runkey, 0, e$rn, w$l, "RC")); correct(x, sel(e$rn, Tmat(x, e$rn, w$v), w$c))[!is.na(x$scal[, "goal_i"])] }, mc.cores = 5)
  y <- function(rn, r) Y[[match(rn, c("F1", "F2", "F1L", ad)) * 10 - 10 + r + 1]]
  for (f in c("F1", "F2", "F1L")) { d <- sapply(0:9, function(r) mean(y(ad, r)) - mean(y(f, r))); z <- y(ad, 0) - y(f, 0); m2 <- var(z) / length(z); s2 <- sum((d - mean(d))^2) / 9; K <- V$K[V$cell_id == cc][1]; nu <- (m2 + s2)^2 / (s2^2 / 9); lo <- d[1] + qt(0.025 / K, nu) * sqrt(m2 + s2)
    v <- V[V$cell_id == cc & V$rule == ad & V$versus == f, ]; ok <- abs(d[1] - v$diff) < 1e-9 && abs(lo - v$lower) < 1e-7 && abs(s2 - v$tau2) < 1e-10; bad <- bad + !ok
    cat(sprintf("%s %s - %s: d %.4f tau %.4f df %.1f lower %.4f | main route d %.4f tau %.4f lower %.4f | same %s\n", cc, ad, f, d[1], sqrt(s2), nu, lo, v$diff, v$tau, v$lower, ok)) } }
cat("SECOND_DONE different", bad, "\n")
