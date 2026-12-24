## Shared helpers of the Set A trial engine, version 2 (sourced by calibrate_v2.R, run_v2.R, accept_v2.R).
##   load_rules_v2(files)    every object rule_A_* (one drug) or, with two = TRUE, rule_A2_* with next_dose and
##                           recommend, from each file, each file in its own environment. source calls inside a
##                           rule file are redirected into that environment so helpers of different rule files
##                           cannot overwrite each other. Label = rule$name, else the part after rule_A_.
##   default_rule_files_v2(two) engine/drugs/rules_fixed_v2.R and every designs/base/*_v2.R that defines rule_A_* (two = TRUE: rule_A2_*)
##                           (V1 rule files are not V2 rules and are skipped).
##   run_cell_v2 R trials of one rule on one truth (seeds base + r), on <= 3 cores.
##   summarise_v2 mean, MCSE (sd / sqrt(n) over trials where the measure is defined) and n per measure.
##   read_config_v2(name) the fixed config/<name>.json (NULL if absent).
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
ROOT_V2 <- "."
SETA_V2 <- file.path(ROOT_V2, "engine/drugs")
RULES_V2 <- file.path(ROOT_V2, "designs/base")
CONFIG_V2 <- file.path(ROOT_V2, "config")
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(SETA_V2, "truth_v2.R"))
source(file.path(SETA_V2, "engine_v2.R"))

sha256_v2 <- function(f) if (requireNamespace("digest", quietly = TRUE)) digest::digest(file = f, algo = "sha256") else NA

default_rule_files_v2 <- function(two = FALSE) {
  fs <- sort(list.files(RULES_V2, pattern = "_v2\\.R$", full.names = TRUE))
  fs <- fs[!grepl("^(smoke|accept|check|debug|wait|standin|probe)", basename(fs))]
  pat <- if (two) "^rule_A2_[A-Za-z0-9_]+ *<-" else "^rule_A_[A-Za-z0-9_]+ *<-"
  fs <- fs[vapply(fs, function(f) any(grepl(pat, readLines(f, warn = FALSE))), TRUE)]
  if (two) c(file.path(SETA_V2, "rules_fixed_v2.R"), fs) else c(file.path(SETA_V2, "rules_fixed_v2.R"), fs)
}

load_rules_v2 <- function(files, two = FALSE) {
  out <- list(); src <- character(0)
  pat <- if (two) "^rule_A2_" else "^rule_A_"
  for (f in files) {
    e <- new.env(parent = globalenv())
    e$source <- function(file, ...) {
      ff <- if (file.exists(file)) file else file.path(ROOT_V2, file)
      sys.source(ff, envir = e)
    }
    owd <- setwd(ROOT_V2); on.exit(setwd(owd), add = TRUE)
    ok <- tryCatch({ sys.source(f, envir = e); TRUE }, error = function(err) {
      message("could not load ", f, ": ", conditionMessage(err)); FALSE })
    setwd(owd)
    if (!ok) next
    for (n in grep(pat, ls(e), value = TRUE)) {
      r <- get(n, envir = e)
      if (is.list(r) && is.function(r$next_dose) && is.function(r$recommend)) {
        lab <- r$name %||% sub(pat, "", n)
        if (!is.null(out[[lab]])) lab <- paste0(lab, "_", sub(pat, "", n))
        r$object <- n
        out[[lab]] <- r; src[lab] <- f
      }
    }
  }
  attr(out, "file") <- src
  out
}

read_config_v2 <- function(name) {
  f <- file.path(CONFIG_V2, paste0(name, ".json"))
  if (!file.exists(f)) return(NULL)
  jsonlite::fromJSON(f, simplifyVector = FALSE)
}

## R trials; truth_fun(r) gives the truth of replicate r (fixed scenario: function(r) tr)
run_cell_v2 <- function(rule, truth_fun, cfg, seeds, cores = 3) {
  cores <- min(cores, as.integer(Sys.getenv("SETA_MAX_CORES", "16")))
  one <- function(s) tryCatch(run_trial_v2(rule, truth_fun(s), cfg, s),
                              error = function(e) data.frame(seed = s, error = conditionMessage(e)))
  lst <- if (cores > 1) parallel::mclapply(seeds, one, mc.cores = cores, mc.preschedule = TRUE)
         else lapply(seeds, one)
  err <- vapply(lst, function(x) !is.data.frame(x) || "error" %in% names(x), TRUE)
  ok <- lst[!err]
  cols <- Reduce(union, lapply(ok, names))
  ok <- lapply(ok, function(d) { for (cc in setdiff(cols, names(d))) d[[cc]] <- NA; d[cols] })
  list(res = if (length(ok)) do.call(rbind, ok) else NULL,
       errors = if (any(err)) lapply(lst[err], function(x) if (is.data.frame(x)) x else data.frame(error = as.character(x)))
                else NULL)
}

MEASURES_V2 <- c("sel", "sel_correct", "sel_low", "sel_high", "sel_none", "sel_unsafe", "false_sel", "correct",
                 "sel_correct_rel", "sel_low_rel", "sel_high_rel", "false_sel_rel", "correct_rel",
                 "p3", "p3_sel",
                 "cgo", "cgo_correct", "cgo_low", "cgo_high", "cgo_unsafe", "false_cgo", "correct_cgo",
                 "cgo_correct_rel", "false_cgo_rel", "correct_cgo_rel", "p3_cgo", "p3_cgo_given",
                 "share_unsafe", "share_unsafe_all", "mean_resp", "mean_resp_trt", "duration",
                 "n_meetings", "n_levels", "n_clamped", "stopped", "rec_na", "rec_closed", "err", "cover",
                 "n_enrolled", "n_rec_obs", "info_mcp_sig", "t_rule",
                 ## V2.3: eligibility, safety net and the old scoring (any open level)
                 "net_fired", "sel_untried", "n_elig", "sel_old", "sel_correct_old", "sel_low_old", "sel_high_old",
                 "sel_none_old", "sel_unsafe_old", "false_sel_old", "correct_old", "sel_untried_old", "sel_inelig_old")

summarise_v2 <- function(res, measures = MEASURES_V2) {
  row <- list()
  for (m in measures) {
    v <- if (is.null(res[[m]])) numeric(0) else as.numeric(res[[m]])
    v <- v[!is.na(v)]; n <- length(v)
    row[[m]] <- if (n) mean(v) else NA_real_
    row[[paste0(m, "_mcse")]] <- if (n > 1) sd(v) / sqrt(n) else NA_real_
    row[[paste0(m, "_n")]] <- n
  }
  as.data.frame(row)
}
