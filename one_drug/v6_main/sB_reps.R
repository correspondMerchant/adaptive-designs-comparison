## sB_reps.R -- repeated tunings of the two designs of one_drug/v6_bqd_continual (continual with 14 settings, bqd with 100,000 draws), run
## with that folder's library (sourced read only) on the repetition seeds of this folder. Also starting doses for them.
## phase=tune|rep writes job lists and runs them; phase=sum writes out/reps/<cell>_<rule><suffix>.rds in the format of s4_reps.R.
## Usage: Rscript --no-init-file sB_reps.R phase=tune|rep|sum cells=A23 rule=continual [start=0.4] [cores=5] [n=10]
source("one_drug/v6_bqd_continual/lib_v6.R")
OA <- file.path(ROOT3, "one_drug/v6_main"); OUTA <- file.path(OA, "out"); OB2 <- file.path(OUTA, "bqd_continual")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub("^[^=]*=", "", x[1]) else d }
ph <- g1("phase", "tune"); cs <- strsplit(g1("cells", ""), ",")[[1]]; rn <- g1("rule", "continual"); s0 <- g1("start", ""); nc <- as.integer(g1("cores", "5")); nt <- as.integer(g1("n", "10"))
sf <- if (nzchar(s0)) paste0("_s", s0) else ""; cl <- cells3()
.B <- parse(text = grep("^\\.BASES|^            N1|^            N2|^BASE_OF", readLines(file.path(OA, "lib_v6a.R")), value = TRUE)); for (e in .B) eval(e)      # the seed bases of lib_v6a.R
.cfg0 <- cfg3; cfg3 <- function(cell) { cf <- .cfg0(cell); st <- suppressWarnings(as.numeric(.nz(cell$start, NA))); if (!is.na(st)) cf$start <- st; cf }
fo <- function(p, rk, l, g, r) file.path(OB2, p, paste0(rk, sf, if (r > 0) sprintf("_rep%d", r) else ""), sprintf("%s_L%d_%s.rds", rn, l, g))
fl <- function(p, rk, l, g, r) { f <- fo(p, rk, l, g, r); if (file.exists(f)) f else if (r == 0 && sf == "") file6(p, rk, rn, l, g) else NA_character_ }
jb <- function(ce, p, l, g, R, r) data.frame(phase = p, runkey = ce$runkey, rule = rn, learn = l, group = g, R = R, N = ce$N, ratio = ce$ratio, policy = ce$policy, tox_ratio = ce$tox_ratio, nlev = ce$nlev,
  off = if (r > 0) BASE_OF(ce$runkey) + 1e6 * r else 0, start = if (nzchar(s0)) s0 else NA, out = fo(p, ce$runkey, l, g, r))
pick <- function(t) { okF <- t$c_bound != "range end (strictest), limit not met"; okU <- t$unsafe_TR <= 0.20 + 1e-12; st <- "limits met"; p <- t[okF & okU, ]
  if (!nrow(p)) { p <- t[okF, ]; st <- "unsafe-share limit not met" }
  if (nrow(p)) p <- p[order(-p$correct_TR, p$maxF, p$learn, p$variant), ] else { p <- t[order(t$maxF, -t$correct_TR, t$learn, t$variant), ]; st <- "false-selection limit not met" }
  cbind(data.frame(status = st), p[1, ]) }
choose <- function(ce, r) { R <- list()
  for (l in learns6(rn, ce)) { fs <- vapply(TUNE_GROUPS3, function(g) fl("tune", ce$runkey, l, g, r), ""); if (anyNA(fs)) stop("tuning missing ", ce$cell_id, " ", l, " rep ", r); rs <- lapply(fs, readRDS); names(rs) <- TUNE_GROUPS3
    for (v in seq_along(S6[[rn]]$variants)) { th <- lapply(rs[SETA3_NULLSET], function(x) tmax6(lthr6(rn, x, v))); rg <- S6[[rn]]$c_range; fc <- find6(rn, th, ce$lim, rg[1], rg[2]); s <- score6(rn, rs$TR, v, fc$c)
      R[[length(R) + 1L]] <- data.frame(cell_id = ce$cell_id, rule = rn, rep = r, learn = l, learn_name = names(S6[[rn]]$learn)[l], variant = v, variant_name = S6[[rn]]$variants[v], lim = ce$lim, c = fc$c, c_bound = fc$bound, maxF = fc$maxF,
        correct_TR = mean(s$correct_sel), unsafe_TR = mean(rs$TR$scal[, "share_unsafe"]), n_errors = sum(vapply(rs, function(x) length(x$errors), 1L))) } }
  pick(do.call(rbind, R)) }
rr <- 0:(nt - 1L); G <- expand.grid(r = rr, cid = cs, stringsAsFactors = FALSE); ce_of <- function(cid) cl[cl$cell_id == cid, ]
if (ph != "sum") { J <- list()
  if (ph == "tune") { for (i in seq_len(nrow(G))) { ce <- ce_of(G$cid[i]); for (l in learns6(rn, ce)) for (g in TUNE_GROUPS3) if (is.na(fl("tune", ce$runkey, l, g, G$r[i]))) J[[length(J) + 1L]] <- jb(ce, "tune", l, g, 1000L, G$r[i]) } }
  else for (i in seq_len(nrow(G))) { ce <- ce_of(G$cid[i]); k <- choose(ce, G$r[i]); for (g in if (G$r[i] == 0) c("RC", "S0", "S6", "S7") else "RC") if (is.na(fl("rep", ce$runkey, k$learn, g, 0))) J[[length(J) + 1L]] <- jb(ce, "rep", k$learn, g, rep_R3(g), 0) }
  J <- if (length(J)) do.call(rbind, J) else NULL; if (!is.null(J)) { J <- J[!duplicated(J$out), ]; cat(ph, "jobs", nrow(J), "trials", sum(J$R), "\n"); t0 <- Sys.time()
    r <- unlist(parallel::mclapply(seq_len(nrow(J)), function(i) tryCatch(run_job6(as.list(J[i, ])), error = function(e) paste("FAILED", conditionMessage(e))), mc.cores = nc, mc.preschedule = FALSE)); print(head(r, 2))
    cat("RUN_DONE failed", sum(!grepl("^(ok|exists)", r)), "trial errors", sum(grepl("err [1-9]", r)), format(Sys.time() - t0), "\n") } else cat(ph, "nothing to run\n")
} else for (cid in cs) { ce <- ce_of(cid); R <- parallel::mclapply(rr, function(r) { k <- choose(ce, r); x <- readRDS(fl("rep", ce$runkey, k$learn, "RC", 0)); s <- score6(rn, x, k$variant, k$c); g <- s$ok & s$goal; list(k = k, y = setNames(as.numeric(s$correct_sel[g]), s$seed[g])) }, mc.cores = nc)
  o <- list(k = do.call(rbind, lapply(R, `[[`, "k")), y = lapply(R, `[[`, "y")); saveRDS(o, file.path(OUTA, "reps", paste0(cid, "_", rn, sf, ".rds"))); print(o$k[, c("cell_id", "rep", "learn_name", "variant_name", "c", "maxF", "status")], row.names = FALSE); cat("correct", round(vapply(o$y, mean, 1), 4), "\n") }
