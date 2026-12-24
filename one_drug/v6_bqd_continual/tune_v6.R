## tune_v6.R -- tuning as tune_v3.R (same search, winner and fallback rules), cut-offs compared and stored at full precision
## (out/tune/chosen_v6.rds; the CSV is a copy for reading). rules=...; rows of other rules in the files are kept.
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
rules <- strsplit(g1("rules", "F1,F2,F1L,continual"), ",")[[1]]; cl <- cells3(); LU <- 0.20
key <- function(rk) { ce <- cl[cl$runkey == rk, ]; R <- list()
  for (rn in rules) { bn <- if (rn == "F1L") "F1" else base6(rn); if (!bn %in% strsplit(ce$rules[1], ";")[[1]]) next
    for (l in learns6(rn, ce[1, ])) { fs <- vapply(TUNE_GROUPS3, function(g) file6("tune", rk, rn, l, g), ""); if (anyNA(fs)) stop("missing ", rk, " ", rn, " ", l)
      rs <- lapply(fs, readRDS); names(rs) <- TUNE_GROUPS3; if (rn == "bqd" && any(vapply(rs, function(r) dim(r$st)[2], 1L) < 4)) stop("old bqd file")
      for (v in seq_along(S6[[rn]]$variants)) { th <- lapply(rs[SETA3_NULLSET], function(r) tmax6(lthr6(rn, r, v))); rg <- S6[[rn]]$c_range
        for (lim in unique(ce$lim)) { fc <- find6(rn, th, lim, rg[1], rg[2]); s <- score6(rn, rs$TR, v, fc$c); Fn <- vapply(rs[SETA3_NULLSET], function(r) mean(score6(rn, r, v, fc$c)$sel), 1)
          R[[length(R) + 1L]] <- data.frame(runkey = rk, rule = rn, learn = l, learn_name = names(S6[[rn]]$learn)[l], variant = v, variant_name = S6[[rn]]$variants[v], lim = lim,
            c = fc$c, c_bound = fc$bound, maxF = fc$maxF, F_C0 = Fn[1], F_C0n = Fn[2], F_C0t = Fn[3], correct_TR = mean(s$correct_sel), correct_TR_mcse = sd(s$correct_sel) / sqrt(nrow(s)),
            unsafe_TR = mean(rs$TR$scal[, "share_unsafe"]), n_errors = sum(vapply(rs, function(r) length(r$errors), 1L)), check_F = abs(max(Fn) - fc$maxF), row.names = NULL) } } } }
  do.call(rbind, R) }
tb <- do.call(rbind, parallel::mclapply(unique(cl$runkey), key, mc.cores = as.integer(g1("cores", 2)), mc.preschedule = FALSE)); stopifnot(is.data.frame(tb))
pick <- function(t) { okF <- t$c_bound != "range end (strictest), limit not met"; okU <- t$unsafe_TR <= LU + 1e-12; st <- "limits met"; p <- t[okF & okU, ]
  if (!nrow(p)) { p <- t[okF, ]; st <- "unsafe-share limit not met" }
  if (nrow(p)) p <- p[order(-p$correct_TR, p$maxF, p$learn, p$variant), ] else { p <- t[order(t$maxF, -t$correct_TR, t$learn, t$variant), ]; st <- "false-selection limit not met" }
  cbind(data.frame(status = st, n_settings = nrow(t), n_meet = sum(okF & okU)), p[1, ]) }
ch <- list(); for (i in seq_len(nrow(cl))) for (rn in rules) { t <- tb[tb$runkey == cl$runkey[i] & tb$rule == rn & tb$lim == cl$lim[i], ]; if (nrow(t)) ch[[length(ch) + 1L]] <- cbind(data.frame(cell_id = cl$cell_id[i]), pick(t)) }
ch <- do.call(rbind, ch); d <- file.path(OUT6, "tune")
for (o in list(list("tune_table_v6", tb), list("chosen_v6", ch))) { f <- file.path(d, paste0(o[[1]], ".rds")); x <- o[[2]]; if (file.exists(f)) { y <- readRDS(f); x <- rbind(y[!y$rule %in% rules, ], x) }
  saveRDS(x, f); write.csv(x, sub("rds$", "csv", f), row.names = FALSE) }
v3 <- read.csv(file.path(OD3, "out/tune/chosen_v3.csv")); m <- merge(ch, v3, by = c("cell_id", "rule"), suffixes = c("", ".v3"), sort = FALSE)
cat("rows", nrow(ch), "errors", sum(tb$n_errors), "largest difference of false selection between the two routes", max(tb$check_F), "\n"); print(table(ch$rule, ch$status))
m$same <- m$learn == m$learn.v3 & m$variant == m$variant.v3; print(aggregate(cbind(same, dc = abs(c - c.v3)) ~ rule, m, function(x) round(c(mean = mean(x), max = max(x)), 6)))
