## run_mistune.R -- the setting of the continual design of the planned trial on the tuning scenarios of the kinds without a delay,
## which no other script runs (the drawn start was tuned only with a delay). Adapted from run_mis.R, same engine and seeds.
source("one_drug/v6_bqd_continual/lib_v6.R")
D <- "analysis/supplement/"
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
g60 <- group6
group6 <- function(g, R, nlev, off = 0) if (identical(g, "ALT")) group4("RC", R, nlev, 0L, "alt") else g60(g, R, nlev, off)
cl <- cells3(); ch <- readRDS(file.path(OUT6, "tune/chosen_v6.rds"))
m3 <- read.csv(file.path(OD3, "out/summary_mis3_v3.csv"), stringsAsFactors = FALSE); J <- list()
job <- function(ce, rn, l, g, R, tag) data.frame(phase = tag, runkey = ce$runkey, rule = rn, learn = l, group = g, R = R, N = ce$N, ratio = ce$ratio,
  policy = ce$policy, tox_ratio = ce$tox_ratio, nlev = ce$nlev, off = 0, out = paste0(D, tag, "/", ce$runkey, "/", rn, "_L", l, "_", g, ".rds"))
l <- ch$learn[ch$cell_id == "A05" & ch$rule == "continual"]
for (cid in c("A01", "A04", "A07", "A10")) { ce <- cl[cl$cell_id == cid, ]; for (g in SETA3_NULLSET) J[[length(J) + 1]] <- job(ce, "continual", l, g, 1000, "mistune") }
J <- do.call(rbind, J); write.csv(J, paste0(D, "jobs_mistune.csv"), row.names = FALSE); J <- J[!file.exists(as.character(J$out)), ]
w <- J$R * ifelse(J$rule == "bqd", 25, 0.09 * J$N); J <- J[order(J$phase != "alt", -w), ]
cat(format(Sys.time()), "jobs", nrow(J), "trials", sum(J$R), "core hours", round(sum(w) / 3.6e6, 2), "\n")
r <- parallel::mclapply(seq_len(nrow(J)), function(i) { j <- as.list(J[i, ]); m <- tryCatch({ x <- sim6(j); dir.create(dirname(j$out), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(j$out, ".tmp"); saveRDS(x, tmp); file.rename(tmp, j$out); sprintf("ok %d err %d %.1f ms", nrow(x$scal), length(x$errors), x$ms_per_trial) }, error = function(e) paste("FAILED", conditionMessage(e)))
  cat(format(Sys.time(), "%H:%M:%S"), i, j$phase, j$runkey, j$rule, j$learn, j$group, m, "\n"); m }, mc.cores = as.integer(g1("cores", 3)), mc.preschedule = FALSE)
cat("RUN DONE failed", sum(!grepl("^ok", unlist(r))), "of", length(r), format(Sys.time()), "\n")
