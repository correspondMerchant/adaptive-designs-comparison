## rescore_check_v3.R -- every saved job (tuning and reporting): re-scoring the saved statistics at the cut-off and
## variant built into the learning setting (the V2.3 variant and c of the design) must give the selection the
## engine made in that trial (scal rec_i where sel, none otherwise). Prints mismatches per rule (must be 0).
## Usage: Rscript --no-init-file one_drug/v3/tools/rescore_check_v3.R [out=out] [phase=tune,rep] [cores=8]
source("one_drug/v3/lib_v3.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
out <- file.path(OD3, arg("out", "out")); cores <- as.integer(arg("cores", "8"))
fs <- unlist(lapply(strsplit(arg("phase", "tune,rep"), ",")[[1]], function(ph)
  list.files(file.path(out, ph), pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)))
one <- function(f) {
  r <- readRDS(f); rn <- r$job$rule; p <- SPEC3[[rn]]$v23
  s <- score3(r, p$variant, p$c)
  eng <- ifelse(r$scal[, "sel"] == 1, r$scal[, "rec_i"], NA)
  ok <- s$ok
  mm <- sum(ok & !((is.na(eng) & is.na(s$sel_level)) | (!is.na(eng) & !is.na(s$sel_level) & eng == s$sel_level)))
  data.frame(rule = rn, n = sum(ok), mismatch = mm, net = sum(s$net[ok]), engine_net = sum(r$scal[ok, "net_fired"]),
             errors = length(r$errors))
}
tab <- do.call(rbind, parallel::mclapply(fs, one, mc.cores = cores, mc.preschedule = TRUE))
ag <- aggregate(cbind(n, mismatch, net, engine_net, errors) ~ rule, tab, sum)
print(ag, row.names = FALSE)
cat(sprintf("rescore_check_v3: %d job files, %d trials, %d mismatches, net %d, engine net %d, trial errors %d\n", length(fs),
            sum(tab$n), sum(tab$mismatch), sum(tab$net), sum(tab$engine_net), sum(tab$errors)))
