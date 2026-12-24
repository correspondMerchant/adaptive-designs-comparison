## s4_reps.R -- repeated tunings: chosen setting, cutoff (full precision) and correct selection on the reporting curves
## with a goal for every tuning r = 0..9 of the given designs. Writes out/reps/<cell>_<design><suffix>.rds.
## Usage: Rscript --no-init-file s4_reps.R cells=A07.. rules=F1,F2,F1L,stagewise [suffix=_s0.4] [cores=5]
source("one_drug/v6_main/lib_v6a.R")
if (file.exists(file.path(OA, "lib_b.R"))) source(file.path(OA, "lib_b.R"))
a <- commandArgs(TRUE); g <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(paste0("^", k, "="), "", x[1]) else d }
cs <- strsplit(g("cells", ""), ",")[[1]]; rl <- strsplit(g("rules", "F1,F2,F1L,stagewise"), ",")[[1]]; sf <- g("suffix", ""); nt <- as.integer(g("n", NTUNE))
D <- file.path(OUTA, "reps"); dir.create(D, showWarnings = FALSE)
todo <- expand.grid(rn = rl, cid = cs, r = 0:(nt - 1L), stringsAsFactors = FALSE)
one <- function(i) { cid <- todo$cid[i]; rn <- todo$rn[i]; r <- todo$r[i]; rk <- CELLS$runkey[CELLS$cell_id == cid]
  k <- choose6(cid, rn, r, sf); if (is.null(k)) return(sprintf("tuning missing %s %s %d", cid, rn, r))
  y <- y_rc(rk, rn, k$learn, k$variant, k$c, sf); if (is.null(y)) return(sprintf("no reporting trials %s %s r%d L%d", cid, rn, r, k$learn))
  list(k = k, y = y) }
R <- parallel::mclapply(seq_len(nrow(todo)), one, mc.cores = as.integer(g("cores", "5")), mc.preschedule = FALSE)
bad <- vapply(R, function(x) !is.list(x), TRUE); if (any(bad)) { cat(unique(unlist(R[bad])), sep = "\n"); stop(sum(bad), " missing") }
for (cid in cs) for (rn in rl) { i <- which(todo$cid == cid & todo$rn == rn); i <- i[order(todo$r[i])]
  o <- list(k = do.call(rbind, lapply(R[i], `[[`, "k")), y = lapply(R[i], `[[`, "y")); saveRDS(o, file.path(D, paste0(cid, "_", rn, sf, ".rds")))
  cat(sprintf("%s %-10s%s c %s | correct %s | settings %s | errors %d | limits met %d of %d\n", cid, rn, sf, paste(sprintf("%.3f", o$k$c), collapse = " "), paste(sprintf("%.3f", vapply(o$y, mean, 1)), collapse = " "),
    paste(o$k$learn, o$k$variant, sep = ".", collapse = " "), sum(o$k$n_errors), sum(o$k$status == "limits met"), nrow(o$k))) }
cat("S4_DONE\n")
