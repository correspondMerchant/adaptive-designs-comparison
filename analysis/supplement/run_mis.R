## run_mis.R -- trials that no other script runs, for two printed results of the quasi-likelihood and continual designs with their
## present constants: (a) the constants of the planned trial (A05) used in the other kinds of trial (Table supp_v3_one),
## (b) the second set of random curves in A05, A08, A11 (Table supp_v4_one_curves). Engine, rules and seeds are those of
## one_drug/v6_bqd_continual/lib_v6.R (read only). Output only under analysis/supplement/. Usage: run_mis.R cores=3 [n=0]
source("one_drug/v6_bqd_continual/lib_v6.R")
D <- "analysis/supplement/"
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
g60 <- group6
group6 <- function(g, R, nlev, off = 0) if (identical(g, "ALT")) group4("RC", R, nlev, 0L, "alt") else g60(g, R, nlev, off)
cl <- cells3(); ch <- readRDS(file.path(OUT6, "tune/chosen_v6.rds"))
m3 <- read.csv(file.path(OD3, "out/summary_mis3_v3.csv"), stringsAsFactors = FALSE); J <- list()
job <- function(ce, rn, l, g, R, tag) data.frame(phase = tag, runkey = ce$runkey, rule = rn, learn = l, group = g, R = R, N = ce$N, ratio = ce$ratio,
  policy = ce$policy, tox_ratio = ce$tox_ratio, nlev = ce$nlev, off = 0, out = paste0(D, tag, "/", ce$runkey, "/", rn, "_L", l, "_", g, ".rds"))
for (rn in c("bqd", "continual")) {
  l <- ch$learn[ch$cell_id == "A05" & ch$rule == rn]
  for (cid in setdiff(m3$cell_id[m3$rule == rn], "A05")) { ce <- cl[cl$cell_id == cid, ]
    for (g in c("RC", "S0", "S6", "S7")) { f <- file6("rep", ce$runkey, rn, l, g); if (is.na(f)) J[[length(J) + 1]] <- job(ce, rn, l, g, if (g %in% c("RC", "S0")) 5000 else 2000, "mis") } }
  for (cid in c("A05", "A08", "A11")) { ce <- cl[cl$cell_id == cid, ]; J[[length(J) + 1]] <- job(ce, rn, ch$learn[ch$cell_id == cid & ch$rule == rn], "ALT", 5000, "alt") } }
J <- do.call(rbind, J); write.csv(J, paste0(D, "jobs_mis.csv"), row.names = FALSE); J <- J[!file.exists(as.character(J$out)), ]
w <- J$R * ifelse(J$rule == "bqd", 25, 0.09 * J$N); J <- J[order(J$phase != "alt", -w), ]
cat(format(Sys.time()), "jobs", nrow(J), "trials", sum(J$R), "core hours", round(sum(w) / 3.6e6, 2), "\n")
r <- parallel::mclapply(seq_len(nrow(J)), function(i) { j <- as.list(J[i, ]); m <- tryCatch({ x <- sim6(j); dir.create(dirname(j$out), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(j$out, ".tmp"); saveRDS(x, tmp); file.rename(tmp, j$out); sprintf("ok %d err %d %.1f ms", nrow(x$scal), length(x$errors), x$ms_per_trial) }, error = function(e) paste("FAILED", conditionMessage(e)))
  cat(format(Sys.time(), "%H:%M:%S"), i, j$phase, j$runkey, j$rule, j$learn, j$group, m, "\n"); m }, mc.cores = as.integer(g1("cores", 3)), mc.preschedule = FALSE)
cat("RUN DONE failed", sum(!grepl("^ok", unlist(r))), "of", length(r), format(Sys.time()), "\n")
