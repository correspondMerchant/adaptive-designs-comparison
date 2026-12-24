## d2_2d_v6.R -- step 1, step 2 and step 6 for two drugs. Reads the tunings (0 = reported, r = 1..5
## with new seeds; tuning_choice_<pre>r<r>_N<N>.rds of tune_2d_v6.R), scores each on the same 5000 reporting surfaces and
## computes, per kind of trial, design and fixed factorial: d of the reported tuning, paired MCSE m, tau^2 = variance
## (divisor n - 1) of d over the tunings, Satterthwaite df = (m^2 + tau^2)^2 / (tau^4 / (n - 1)), interval
## d +/- qt(1 - 0.025 / K, df) sqrt(m^2 + tau^2), K = 4 (the designs of a kind other than the 3 by 3 factorial, as V5).
## need = eligible and d - qnorm(1 - 0.025 / K) m > 0 against every eligible fixed factorial (only these can be better).
## Eligibility: cell_2d_v6<tag>.csv (8000 trials at T200_010 as V5). Second step: designs of the first step that are
## better, else the eligible fixed factorial with the higher correct selection.
## Usage: Rscript --no-init-file d2_2d_v6.R tag=<tag> [pre=nomin_] [min3=no] [reps=1,2,3,4,5]
source("two_drugs/v6/lib_2d_v6.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
tag <- arg("tag", ""); pre <- arg("pre", ""); MIN3 <- arg("min3", "yes") != "no"; reps <- as.integer(strsplit(arg("reps", "1,2,3,4,5"), ",")[[1]])
K <- 4; zb <- qnorm(1 - 0.025 / K); BASE_OF <- c(stagewise6 = "stagewise", ewoc2v4 = "ewoc2"); nm <- function(k) ifelse(k %in% names(BASE_OF), BASE_OF[k], k)
cw <- read.csv(file.path(OUT6, paste0("cell_2d_v6", tag, ".csv")), stringsAsFactors = FALSE); cw <- cw[cw$kind == "tuned", ]
cache <- new.env()
corr <- function(N, x) { k <- paste(N, x$rule, x$learn, x$variant, format(x$c, digits = 17)); if (!is.null(cache[[k]])) return(cache[[k]])
  f <- find_files2d("rep", N, x$rule, x$learn, "RC2", 10); if (is.null(f)) return(NULL)
  s <- score2d3(combine2d3(f), x$variant, x$c); stopifnot(all(s$ok), nrow(s) == 5000); cache[[k]] <- s$correct_sel[s$goal5]; cache[[k]] }
rows <- list()
for (N in c(100, 200)) for (r in c(0, reps)) { f <- file.path(OUT6, sprintf("tuning_choice_%sr%d_N%d.rds", pre, r, N)); if (!file.exists(f)) next
  ch <- readRDS(f)
  for (i in seq_len(nrow(ch))) { x <- ch[i, ]; y <- corr(N, x); fx <- lapply(c("factorial", "factorial5"), function(q) corr(N, ch[ch$rule == q & ch$lim == x$lim, ]))
    st <- function(b) if (is.null(y)) c(NA, NA) else c(mean(y - b), sd(y - b) / sqrt(length(b))); a <- st(fx[[1]]); b <- st(fx[[2]])
    rows[[length(rows) + 1]] <- data.frame(cell_id = x$cell_id, tuning = r, lim = x$lim, N = N, rule = nm(x$rule), key = x$rule, learn = x$learn, setting = x$setting,
      variant = x$variant_name, c = x$c, maxF = x$maxF, correct_TR = x$correct_TR, primary = if (is.null(y)) NA else mean(y), primary_mcse = if (is.null(y)) NA else sd(y) / sqrt(length(y)),
      status = x$status, d_f3 = a[1], d_f3_mcse = a[2], d_f5 = b[1], d_f5_mcse = b[2], stringsAsFactors = FALSE) } }
A <- do.call(rbind, rows); write.csv(A, file.path(OUT6, paste0("tunings_2d_v6", tag, ".csv")), row.names = FALSE)
D <- list(); CE <- c("T100_010", "T200_010", "T100_005", "T200_005", "T100_020", "T200_020")
for (cid in CE) { el <- setNames(cw$eligible[cw$cell_id == cid], cw$rule[cw$cell_id == cid])
  for (ru in c("factorial5", "stagewise", "ewoc2", "cei")) for (rf in c("factorial", "factorial5")) { if (ru == rf) next
    s <- if (rf == "factorial") "d_f3" else "d_f5"; q <- A[A$cell_id == cid & A$rule == ru, ]; q <- q[order(q$tuning), ]; z <- q[q$tuning == 0, ]
    d <- z[[s]]; m <- z[[paste0(s, "_mcse")]]; v <- q[[s]]; miss <- sum(is.na(v)); v <- v[!is.na(v)]; n <- length(v)
    t2 <- if (n > 1) var(v) else NA; se2 <- m^2 + t2; df <- if (is.na(t2)) NA else if (t2 == 0) Inf else se2^2 / (t2^2 / (n - 1)); cr <- if (is.na(df)) NA else qt(1 - 0.025 / K, df)
    D[[length(D) + 1]] <- data.frame(cell_id = cid, rule = ru, vs = rf, setting = z$setting, variant = z$variant, c = z$c, primary = z$primary, d = d, mcse = m, k_family = K,
      lo_z = d - zb * m, hi_z = d + zb * m, n_tunings = n, missing_reporting = miss, d_mean = mean(v), d_min = min(v), d_max = max(v), tau2 = t2, tau = sqrt(t2), df = df, crit = cr,
      lo = d - cr * sqrt(se2), hi = d + cr * sqrt(se2), eligible = el[[ru]], ref_eligible = el[[rf]], stringsAsFactors = FALSE) } }
D <- do.call(rbind, D); R <- list(); D$need <- FALSE; D$better <- FALSE; D$recommended <- FALSE
for (cid in CE) { x <- cw[cw$cell_id == cid, ]; fx <- x[x$eligible & x$rule %in% c("factorial", "factorial5"), ]; top <- fx$rule[which.max(fx$primary)]
  ad <- intersect(c("stagewise", "ewoc2", "cei"), x$rule[x$eligible]); g <- function(a) D$cell_id == cid & D$rule == a & D$vs %in% fx$rule
  need <- Filter(function(a) all(D$lo_z[g(a)] > 0), ad); better <- Filter(function(a) all(!is.na(D$lo[g(a)]) & D$lo[g(a)] > 0), need)
  nt <- Filter(function(a) any(is.na(D$lo[g(a)])) || any(D$n_tunings[g(a)] < 6), need)
  s1 <- x$rule[x$recommended]; fin <- intersect(s1, better); if (!length(fin)) fin <- top
  D$need[D$cell_id == cid & D$rule %in% need] <- TRUE; D$better[D$cell_id == cid & D$rule %in% better] <- TRUE; D$recommended[D$cell_id == cid & D$rule %in% fin] <- TRUE
  p <- function(v) if (length(v)) paste(v, collapse = "; ") else "none"
  R[[cid]] <- data.frame(tag = tag, cell_id = cid, fixed_eligible = p(fx$rule), fixed_design = top, eligible_adaptive = p(ad), best = x$best[1], step1 = p(s1), needs_tunings = p(need),
    better = p(better), final = p(fin), needed_but_fewer_than_6_tunings = p(nt), stringsAsFactors = FALSE) }
R <- do.call(rbind, R); write.csv(D, file.path(OUT6, paste0("d2_2d_v6", tag, ".csv")), row.names = FALSE); write.csv(R, file.path(OUT6, paste0("rec_2d_v6", tag, ".csv")), row.names = FALSE)
options(width = 230); print(D[, c("cell_id", "rule", "vs", "primary", "d", "mcse", "lo_z", "n_tunings", "missing_reporting", "d_mean", "tau", "df", "crit", "lo", "hi", "eligible", "ref_eligible", "need", "better", "recommended")], row.names = FALSE, digits = 3)
print(R[, -1], row.names = FALSE)
cat(sprintf("D2_2D_V6%s tunings=%d missing_reporting=%d kinds_better=%d kinds_adaptive=%d\n", tag, nrow(A), sum(is.na(A$primary)), sum(R$better != "none"), sum(!R$final %in% c("factorial", "factorial5"))))
