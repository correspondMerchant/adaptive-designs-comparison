## s6_start.R -- starting doses 0.4 and 0.8 (supplement only) in the kinds given. phase=jobs: tuning trials (repetition 0 and,
## with n=10, repetitions 1..9 on the seeds of the kind) of the given adaptive designs at the start; phase=rep: reporting
## trials (RC; S0, S6, S7 for the reported tuning) of the settings chosen; phase=sum: step 1 and step 2 against F1, F2 and F1L,
## which do not depend on the starting dose. Trials saved by V4 (A05, A08) are not reused, all files are in out/.
## Usage: Rscript --no-init-file s6_start.R phase=jobs|rep|sum cells=A07,A10 rules=stagewise [n=10] [starts=0.4,0.8]
source("one_drug/v6_main/lib_v6a.R")
if (file.exists(file.path(OA, "lib_b.R"))) source(file.path(OA, "lib_b.R"))
a <- commandArgs(TRUE); g <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(paste0("^", k, "="), "", x[1]) else d }
ph <- g("phase", "jobs"); cs <- strsplit(g("cells", ""), ",")[[1]]; rl <- strsplit(g("rules", "stagewise"), ",")[[1]]; nt <- as.integer(g("n", "10")); ss <- strsplit(g("starts", "0.4,0.8"), ",")[[1]]; tag <- g("tag", "start")
if (ph %in% c("jobs", "rep")) { J <- list(); add <- function(x) if (!file.exists(x$out)) J[[length(J) + 1L]] <<- x
  for (cid in cs) for (s in ss) for (rn in rl) for (r in 0:(nt - 1L)) { rk <- CELLS$runkey[CELLS$cell_id == cid]; sf <- paste0("_s", s)
    if (ph == "jobs") for (l in seq_along(SPEC3[[rn]]$learn)) for (gr in TUNE_GROUPS3) add(mkjob(rk, rn, l, gr, 1000L, "tune", r, as.numeric(s), sf))
    else { REP_BASE5 <- BASE_OF(rk); k <- choose6(cid, rn, r, sf); if (is.null(k)) stop("tuning incomplete ", cid, s, rn, r)
      for (gr in if (r == 0) c("RC", "S0", "S6", "S7") else "RC") add(mkjob(rk, rn, k$learn, gr, rep_R3(gr), "rep", 0L, as.numeric(s), sf)) } }
  J <- if (length(J)) do.call(rbind, J) else mkjob(CELLS$runkey[1], "F1", 1, "RC", 0L, "rep")[0, ]; J <- J[!duplicated(J$out), ]; f <- file.path(OUTA, sprintf("jobs_%s_%s.csv", ph, tag)); write.csv(J, f, row.names = FALSE); cat(ph, "jobs", nrow(J), "trials", sum(J$R), f, "\n") }
if (ph == "sum") { R <- NULL; w <- readRDS(file.path(OUTA, "summary_v6a.rds")); Y0 <- readRDS(file.path(OUTA, "scored_rc.rds"))
  for (cid in cs) for (rn in rl) for (s in ss) { cl <- CELLS[CELLS$cell_id == cid, ]; o <- readRDS(file.path(OUTA, "reps", paste0(cid, "_", rn, "_s", s, ".rds"))); k <- o$k[1, ]; K <- sum(w$cell_id == cid & !w$rule %in% c("F1", "F1L"))
    rf <- function(q) { f <- if (rn %in% c("continual", "bqd")) job_out3(file.path(OUTA, "bqd_continual"), "rep", paste0(cl$runkey, "_s", s), rn, k$learn, q) else rep_file6(cl$runkey, rn, k$learn, q, paste0("_s", s)); x <- readRDS(f)
      if (rn == "bqd") x$st <- x$st[, 3:4, , drop = FALSE]; x }      # bqd: the statistic from 100,000 draws
    F <- vapply(c("S0", "S6", "S7"), function(q) mean(score3(rf(q), k$variant, k$c)$false_sel), 1); rc <- rf("RC")
    e <- max(F) <= cl$lim + 0.03 + 1e-12 && mean(rc$scal[, "share_unsafe"]) <= 0.20 && (cl$policy != "pause" || mean(rc$scal[, "duration"]) <= 1.5 * w$duration[w$cell_id == cid & w$rule == "F1"] + 1e-9)
    for (f in FIXED6) { z <- dm6(o$y[[1]], Y0[[cid]][[f]]); fr <- readRDS(file.path(OUTA, "reps", paste0(cid, "_", f, ".rds"))); n <- length(o$y); dr <- vapply(seq_len(n), function(i) mean(o$y[[i]] - fr$y[[i]]), 1); t2 <- if (n > 1) var(dr) else NA
      tc <- if (n > 1) tcrit6(z[["m"]]^2, t2, n, K) else c(df = NA, crit = NA); h <- tc[["crit"]] * sqrt(z[["m"]]^2 + t2)
      R <- rbind(R, data.frame(cell_id = cid, start = s, rule = rn, learn_name = k$learn_name, c = k$c, primary = mean(o$y[[1]]), max_false_held = max(F), eligible = e, versus = f, diff = z[["d"]], mcse = z[["m"]], lo_tau0 = z[["d"]] - qnorm(1 - 0.025 / K) * z[["m"]], n_tunings = n, mean_diff = mean(dr), tau = sqrt(t2), df = tc[["df"]], crit = tc[["crit"]], lower = z[["d"]] - h, upper = z[["d"]] + h)) } }
  R$better <- R$eligible & ave(R$lower, R$cell_id, R$start, R$rule, FUN = min) > 0; write.csv(R, file.path(OUTA, sprintf("start_v6%s.csv", if (tag == "start") "" else paste0("_", tag))), row.names = FALSE); x <- R; for (k in names(x)) if (is.numeric(x[[k]])) x[[k]] <- round(x[[k]], 4); options(width = 220); print(x, row.names = FALSE) }
