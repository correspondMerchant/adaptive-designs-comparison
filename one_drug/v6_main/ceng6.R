## ceng6.R -- jobs of this folder on the C patient loop of one_drug/v6_bqd_continual (copies of its fast6.c, fast6.so and lib_v6.R in src/). Same rules, seeds and output format as run_job4; checked against it by tools/check_c.R.
local({ s <- readLines(file.path(OB, "lib_v6.R")); i <- grep("^\\.df6 <- |^run_trial6 <- ", s); j <- grep("^## one job", s)
  eval(parse(text = s[i[1]:(j[1] - 1)]), envir = globalenv()) })
dyn.load(file.path(OB, "src/fast6b.so"))
run_jobC <- function(job) {
  if (file.exists(job$out)) return(invisible("exists"))
  rn <- job$rule; sp <- SPEC3[[rn]]; rule <- load_rule3(rn); cfg <- cfg4(job); cfg$tune <- sp$learn[[as.integer(job$learn)]]
  if (rn == "stagewise") rule <- rule$make(modifyList(rule$defaults, cfg$tune))
  gr <- group4(job$group, as.integer(job$R), as.integer(job$nlev), .nz(job$rep, 0L), "v3")
  L <- length(cfg$levels); n <- length(gr$seeds); st <- array(NA_real_, c(n, max(length(sp$variants), 2L), L)); lv <- array(NA_real_, c(n, 5L, L))
  sc <- matrix(NA_real_, n, length(SCAL3), dimnames = list(NULL, SCAL3)); errs <- character(0); t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) { s <- gr$seeds[i]; r <- tryCatch(run_trial6(rule, gr$truth(s), cfg, s), error = function(e) conditionMessage(e))
    if (is.character(r)) { errs <- c(errs, sprintf("seed %.0f: %s", s, r)); next }
    st[i, seq_len(nrow(r$st)), ] <- r$st; lv[i, , ] <- r$lev; sc[i, ] <- r$scal }
  el <- proc.time()[["elapsed"]] - t0
  res <- list(job = job, spec_learn = cfg$tune, levels = cfg$levels, start = cfg$start, curve = gr$curve, st = st, lev = lv, scal = sc,
              errors = errs, elapsed = el, ms_per_trial = 1000 * el / n, date = format(Sys.time()), engine = "C loop")
  dir.create(dirname(job$out), showWarnings = FALSE, recursive = TRUE); tmp <- paste0(job$out, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, job$out)
  invisible(res) }
