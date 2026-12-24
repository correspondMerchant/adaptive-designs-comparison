## make_jobs6.R -- job list. phase=tune: new learning settings (continual 8-14 in kinds with a delay, bqd 1-4, bsa 1-2);
## phase=rep: settings chosen in out/tune/chosen_v6.rds that have no usable saved reporting trials. rules=bqd,continual,bsa name=<list>
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
ph <- g1("phase", "tune"); rules <- strsplit(g1("rules", "bqd,continual,bsa"), ",")[[1]]; cl <- cells3(); J <- list()
add <- function(ce, rn, l, g, R) J[[length(J) + 1L]] <<- data.frame(phase = ph, runkey = ce$runkey, rule = rn, learn = l, group = g, R = R, N = ce$N, ratio = ce$ratio,
  policy = ce$policy, tox_ratio = ce$tox_ratio, nlev = ce$nlev, off = 0, out = job_out6(ph, ce$runkey, rn, l, g))
ch <- if (ph == "rep") readRDS(file.path(OUT6, "tune/chosen_v6.rds"))
for (i in seq_len(nrow(cl))) for (rn in rules) { ce <- cl[i, ]; if (!rn %in% strsplit(ce$rules, ";")[[1]]) next
  if (ph == "tune") { ls <- if (rn == "continual") setdiff(learns6(rn, ce), 1:7) else learns6(rn, ce)
    for (l in ls) for (g in TUNE_GROUPS3) add(ce, rn, l, g, 1000L)
  } else { rs <- if (rn == "bsa") "bsaL" else rn; l <- ch$learn[ch$cell_id == ce$cell_id & ch$rule == rs]
    for (g in REP_GROUPS3) if (is.na(file6("rep", ce$runkey, rs, l, g))) add(ce, rn, l, g, rep_R3(g)) } }
J <- do.call(rbind, J); J <- J[!duplicated(J$out), ]; f <- file.path(OUT6, sprintf("jobs_%s_%s.csv", ph, g1("name", paste(rules, collapse = "_"))))
write.csv(J, f, row.names = FALSE); cat("jobs", nrow(J), "trials", sum(J$R), "existing", sum(file.exists(as.character(J$out))), f, "\n")
