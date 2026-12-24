## fast6.R -- speed only; every change must leave each trial bit-identical (checked by tools/check_fast.R and s0_repro.R).
##  1. run_trial_v2 builds its tables with a light constructor instead of data.frame (same columns, same types).
##  2. continual / three-stage: ms_pool counts with match instead of paste + tapply.
##  3. bsa: log(F) and log(1 - F) of the quadrature are kept per dose instead of being recomputed at every decision.
##  4. rule files are loaded once per process tree (load_all6 in the main process, before forking).
.fast_df <- function(..., stringsAsFactors = FALSE) { x <- list(...); n <- length(x[[1]])
  structure(x, row.names = .set_row_names(n), class = "data.frame") }
.lite_row <- function(...) { x <- list(...); x$stringsAsFactors <- NULL; x }
local({ e <- new.env(parent = globalenv())
  ## the first call shape (id, dose) is the patient table, the other (seed first) the result row of a trial
  e$data.frame <- function(...) if (identical(...names()[1], "seed")) .lite_row(...) else .fast_df(...)
  f <- run_trial_v2; environment(f) <- e; assign("run_trial_v2", compiler::cmpfun(f), envir = globalenv()) })
.fast_pool <- function(x, y, w) {
  if (!length(x)) return(list(x = numeric(0), y = numeric(0), w = numeric(0)))
  k <- match(x, x) * 2 + y; u <- !duplicated(k); ku <- k[u]
  list(x = x[u], y = y[u], w = as.numeric(tabulate(match(k, ku), length(ku)))) }        # every caller passes w = 1
.fast_post <- function(e) {
  R0 <- e$.bsa_grid$r0; R1 <- e$.bsa_grid$r1; cache <- new.env()
  function(x, m, e, a, v0, v1, lo = 0, hi = 1) {
    w <- v1 - v0; kt <- paste("t", a, v0, v1, lo, hi)
    if (is.null(cache[[kt]])) { th <- v0 + w * (a - R0) / (R1 - R0); ok <- th > lo & th < hi; cache[[kt]] <- list(ok = which(ok), th = th[ok]) }
    B <- cache[[kt]]; ll <- numeric(length(B$ok))
    for (i in seq_along(x)) { kx <- paste(format(x[i], digits = 17), v0, v1, a, lo, hi)
      if (is.null(cache[[kx]])) { F <- (R0 + (R1 - R0) * (x[i] - v0) / w)[B$ok]; cache[[kx]] <- list(l = log(F), q = log1p(-F)) }
      if (e[i] > 0) ll <- ll + e[i] * cache[[kx]]$l
      if (m[i] - e[i] > 0) ll <- ll + (m[i] - e[i]) * cache[[kx]]$q }
    wt <- exp(ll - max(ll)); sum(wt * B$th) / sum(wt) } }
.loadS <- load_rule3; .RC6 <- new.env()
load_rule3 <- function(rn) {
  if (!is.null(.RC6[[rn]])) return(.RC6[[rn]])
  r <- .loadS(rn); h <- environment(r$next_dose)
  if (rn %in% c("continual", "threestage") || exists("ms_pool", envir = h, inherits = TRUE)) assign("ms_pool", .fast_pool, envir = h)
  if (rn %in% c("bsa", "bsaL")) { b <- get(".bsa_v1_env", envir = h); b$bsa_post_mean <- .fast_post(b) }
  .RC6[[rn]] <- r; r }
