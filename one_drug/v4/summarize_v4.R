## summarize_v4.R -- summaries of the V4 new-run items. Each item writes its
## own CSVs under out/<item>/; an item whose trials are not complete is skipped with a message.
##   item=O4  F1L in the 23 V3 cells: primary (and the V3 summary measures), paired differences F1L - F1 and
##            stagewise - F1L (paired 95%) per cell; F1 and stagewise at their V3 chosen constants.
##   item=O5  start dose 0.4 (A05, A08) and 0.8 (A05): every design tuned anew; primary, goal position split relative
##            to the start dose, paired differences from F1, eligibility, the V3 recommendation rule.
##   item=O6  alternative random curves (A05, A08, A11) at the V3 chosen constants: share of curves with a goal and its
##            position, primary, goal-position split, paired differences from F1.
##   item=O7  tuning repetitions in A05: per repetition setting, c, primary and paired difference from F1; SD over the
##            six tunings (V3 + 5).
##   item=O8  F1d5 in A23: tuned constants, primary; paired differences of stagewise, continual and F1 (ten doses)
##            from F1d5.
## Usage: Rscript --no-init-file one_drug/v4/summarize_v4.R item=O4 [cores=4]
source("one_drug/v4/lib_v4.R")
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
item <- arg("item", "O4"); cores <- as.integer(arg("cores", "4"))
c3 <- cells3(); c4 <- cells4()
ch3 <- read.csv(file.path(OD3, "out", "tune", "chosen_v3.csv"), stringsAsFactors = FALSE)
ch4f <- file.path(OD4, "out", "tune", "chosen_v4.csv")
ch4 <- if (file.exists(ch4f)) read.csv(ch4f, stringsAsFactors = FALSE) else ch3[0, ]
od <- file.path(OD4, "out", tolower(item)); dir.create(od, showWarnings = FALSE, recursive = TRUE)
r4f <- function(d) { keep <- c("N", "ratio", "lim", "n_pairs", "K", "c", "start", "rep", "n_curves", "n_goal_curves")
  for (k in names(d)) if (is.numeric(d[[k]]) && !k %in% keep) d[[k]] <- round(d[[k]], 4); d }
wr <- function(d, nm) { write.csv(r4f(d), file.path(od, nm), row.names = FALSE); cat(sprintf("%s: %d rows\n", nm, nrow(d))) }
## constants of (cell, rule): V4 tuning if present for that cell, else V3
const4 <- function(cell, rn, v4cell = cell) {
  k <- ch4[ch4$cell_id == v4cell & ch4$rule == rn, ]
  if (!nrow(k)) k <- ch3[ch3$cell_id == cell & ch3$rule == rn, ]
  if (!nrow(k) || is.na(k$learn[1])) return(NULL)
  list(learn = k$learn[1], v = k$variant[1], c = k$c[1], learn_name = k$learn_name[1], variant = k$variant_name[1],
       status = k$status[1], maxF = k$maxF[1], correct_TR = k$correct_TR[1])
}
goalY <- function(sc) { g <- sc$RC[sc$RC$ok & sc$RC$goal, ]; setNames(g$correct_sel, g$seed) }
alignY <- function(Y) { s <- Reduce(intersect, lapply(Y, names)); lapply(Y, function(y) y[s]) }
## one column: summary row of rule rn in run key rk at constants k
col_row <- function(rk, rn, k, start = 0.6, groups = REP_GROUPS3, goal_levels = NULL) {
  sc <- load_col4(rk, rn, k$learn, k$v, k$c, groups, goal_levels)
  if (is.null(sc)) return(NULL)
  gl <- goal_levels %||% attr(sc$RC, "levels"); st_i <- which.min(abs(gl - start))
  list(row = cbind(data.frame(rule = rn, learn_name = k$learn_name, variant = k$variant, c = k$c, status = k$status),
                   col_summary4(sc, st_i)), Y = goalY(sc), sc = sc)
}

if (item == "O4") {
  one <- function(i) {
    cl <- c3[i, ]; rk <- cl$runkey; R <- list(); Y <- list()
    for (rn in c("F1", "stagewise", "F1L")) { k <- const4(cl$cell_id, rn); if (is.null(k)) next
      x <- col_row(rk, rn, k); if (is.null(x)) next; R[[rn]] <- x$row; Y[[rn]] <- x$Y }
    if (length(R) < 3) { message(cl$cell_id, ": incomplete"); return(NULL) }
    w <- cbind(data.frame(cell_id = cl$cell_id, N = cl$N, ratio = cl$ratio, policy = cl$policy, lim = cl$lim,
                          tox_ratio = cl$tox_ratio, n_levels = cl$nlev), do.call(rbind, R))
    Y <- alignY(Y)
    p1 <- paired4(Y[c("F1", "F1L")], "F1", FALSE); p2 <- paired4(Y[c("F1L", "stagewise")], "F1L", FALSE)
    list(w = w, p = cbind(data.frame(cell_id = cl$cell_id, lim = cl$lim), rbind(p1, p2)))
  }
  res <- parallel::mclapply(seq_len(nrow(c3)), one, mc.cores = cores, mc.preschedule = FALSE)
  res <- res[!vapply(res, is.null, TRUE)]
  w <- do.call(rbind, lapply(res, `[[`, "w")); p <- do.call(rbind, lapply(res, `[[`, "p"))
  wr(w, "o4_summary.csv"); wr(p, "o4_paired.csv")
  tn <- ch4[ch4$item == "O4", ]; wr(tn, "o4_tuning.csv")
  cat(sprintf("O4: %d cells; F1L above F1 (paired 95%% lower > 0) in %d cells, below in %d; stagewise above F1L in %d, below in %d; errors %d, net %d\n",
              length(res), sum(p$rule == "F1L" & p$lo95 > 0), sum(p$rule == "F1L" & p$hi95 < 0),
              sum(p$rule == "stagewise" & p$lo95 > 0), sum(p$rule == "stagewise" & p$hi95 < 0), sum(w$errors), sum(w$net_fired)))
}

if (item == "O5") {
  out <- list(); pd <- list(); rec <- list()
  for (cid in c("A05s0.4", "A08s0.4", "A05s0.8")) {
    cl <- c4[c4$cell_id == cid, ]; if (!nrow(cl)) next
    R <- list(); Y <- list()
    for (rn in strsplit(cl$rules, ";")[[1]]) {
      k <- ch4[ch4$cell_id == cid & ch4$rule == rn, ]
      if (!nrow(k) || is.na(k$learn[1])) { message(cid, " ", rn, ": not tuned"); next }
      k <- list(learn = k$learn[1], v = k$variant[1], c = k$c[1], learn_name = k$learn_name[1], variant = k$variant_name[1], status = k$status[1])
      x <- col_row(cl$runkey, rn, k, start = cl$start)
      if (is.null(x)) { message(cid, " ", rn, ": reporting incomplete"); next }
      R[[rn]] <- x$row; Y[[rn]] <- x$Y }
    if (!length(R)) next
    w <- cbind(data.frame(cell_id = cid, base = cl$base, N = cl$N, ratio = cl$ratio, start = cl$start, lim = cl$lim), do.call(rbind, R))
    Y <- alignY(Y)
    if (!"F1" %in% names(Y)) next
    pf <- paired4(Y, "F1"); pd[[cid]] <- cbind(data.frame(cell_id = cid, start = cl$start), pf)
    r <- rec_rule4(w, Y, cl$lim)
    w$eligible <- r$eligible; w$best <- r$best; w$recommended <- r$recommended; w$better_than_fixed <- r$better_than_fixed
    w$d_fixed <- r$d_fixed; w$lo95_fixed <- r$lo95_fixed
    out[[cid]] <- w
    rec[[cid]] <- data.frame(cell_id = cid, start = cl$start, text = attr(r, "text"))
  }
  ## the V3 start-0.6 cells for comparison (same designs, V3 constants; F1L from O4)
  for (cid in c("A05", "A08")) {
    cl <- c3[c3$cell_id == cid, ]; R <- list()
    for (rn in c(strsplit(cl$rules, ";")[[1]], "F1L")) { k <- const4(cid, rn); if (is.null(k)) next
      x <- col_row(cl$runkey, rn, k, start = 0.6); if (!is.null(x)) R[[rn]] <- x$row }
    out[[cid]] <- cbind(data.frame(cell_id = cid, base = cid, N = cl$N, ratio = cl$ratio, start = 0.6, lim = cl$lim), do.call(rbind, R))
  }
  nm <- Reduce(union, lapply(out, names))
  w <- do.call(rbind, lapply(out, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[nm] }))
  wr(w, "o5_summary.csv"); wr(do.call(rbind, pd), "o5_paired.csv"); wr(do.call(rbind, rec), "o5_rec.csv")
  wr(ch4[ch4$item == "O5", ], "o5_tuning.csv")
}

if (item == "O6") {
  out <- list(); pd <- list(); sh <- list()
  for (cid in c("A05alt", "A08alt", "A11alt")) {
    cl <- c4[c4$cell_id == cid, ]; R <- list(); Y <- list()
    for (rn in strsplit(cl$rules, ";")[[1]]) {
      k <- const4(cl$base, rn, v4cell = cl$base); if (is.null(k)) next
      x <- col_row(cl$runkey, rn, k, groups = "RC"); if (is.null(x)) { message(cid, " ", rn, ": incomplete"); next }
      R[[rn]] <- x$row; Y[[rn]] <- x$Y
      if (is.null(sh[[cid]])) { rc <- x$sc$RC; gi <- rc$goal_i[rc$ok & rc$goal]
        sh[[cid]] <- data.frame(cell_id = cid, base = cl$base, curves = "alt", n_curves = sum(rc$ok), share_goal = mean(rc$goal[rc$ok]),
          goal_0.2 = mean(gi == 1), goal_0.4 = mean(gi == 2), goal_0.6 = mean(gi == 3), goal_0.8 = mean(gi == 4), goal_1.0 = mean(gi == 5)) }
    }
    if (!length(R)) next
    out[[cid]] <- cbind(data.frame(cell_id = cid, base = cl$base, N = cl$N, curves = "alt"), do.call(rbind, R))
    Y <- alignY(Y); pd[[cid]] <- cbind(data.frame(cell_id = cid, base = cl$base, curves = "alt"), paired4(Y, "F1", FALSE))
    ## the V3 curves in the base cell, same constants (for comparison)
    b <- c3[c3$cell_id == cl$base, ]; R0 <- list(); Y0 <- list()
    for (rn in names(R)) { k <- const4(cl$base, rn); x <- col_row(b$runkey, rn, k, groups = "RC"); if (is.null(x)) next
      R0[[rn]] <- x$row; Y0[[rn]] <- x$Y
      if (is.null(sh[[cl$base]])) { rc <- x$sc$RC; gi <- rc$goal_i[rc$ok & rc$goal]
        sh[[cl$base]] <- data.frame(cell_id = cl$base, base = cl$base, curves = "v3", n_curves = sum(rc$ok), share_goal = mean(rc$goal[rc$ok]),
          goal_0.2 = mean(gi == 1), goal_0.4 = mean(gi == 2), goal_0.6 = mean(gi == 3), goal_0.8 = mean(gi == 4), goal_1.0 = mean(gi == 5)) } }
    out[[cl$base]] <- cbind(data.frame(cell_id = cl$base, base = cl$base, N = cl$N, curves = "v3"), do.call(rbind, R0))
    Y0 <- alignY(Y0); pd[[cl$base]] <- cbind(data.frame(cell_id = cl$base, base = cl$base, curves = "v3"), paired4(Y0, "F1", FALSE))
  }
  nm <- Reduce(union, lapply(out, names))
  w <- do.call(rbind, lapply(out, function(d) { for (k in setdiff(nm, names(d))) d[[k]] <- NA; d[nm] }))
  wr(w, "o6_summary.csv"); wr(do.call(rbind, pd), "o6_paired.csv"); wr(do.call(rbind, sh), "o6_goals.csv")
}

if (item == "O7") {
  rk0 <- c3$runkey[c3$cell_id == "A05"]; rows <- list(); pd <- list()
  for (r in 0:5) {
    cid <- if (r == 0) "A05" else sprintf("A05r%d", r); Y <- list()
    for (rn in c("F1", "stagewise", "threestage", "continual")) {
      k <- if (r == 0) ch3[ch3$cell_id == "A05" & ch3$rule == rn, ] else ch4[ch4$cell_id == cid & ch4$rule == rn, ]
      if (!nrow(k) || is.na(k$learn[1])) { message(cid, " ", rn, ": not tuned"); next }
      kk <- list(learn = k$learn[1], v = k$variant[1], c = k$c[1], learn_name = k$learn_name[1], variant = k$variant_name[1], status = k$status[1])
      x <- col_row(rk0, rn, kk)
      if (is.null(x)) { message(cid, " ", rn, ": reporting incomplete"); next }
      src <- rep_file4(rk0, rn, kk$learn, "RC")
      rows[[length(rows) + 1L]] <- cbind(data.frame(rep = r, cell_id = cid, maxF_tune = k$maxF[1], correct_TR = k$correct_TR[1],
        reporting = if (grepl("/v4/", src)) "new V4 reporting trials" else "V3 reporting trials re-scored"), x$row)
      Y[[rn]] <- x$Y }
    if (length(Y) == 4) { Y <- alignY(Y); pd[[length(pd) + 1L]] <- cbind(data.frame(rep = r, cell_id = cid), paired4(Y, "F1", FALSE)) }
  }
  w <- do.call(rbind, rows); p <- do.call(rbind, pd)
  sdt <- do.call(rbind, lapply(split(p, p$rule), function(d) data.frame(rule = d$rule[1], n_tunings = nrow(d), mean_diff = mean(d$diff),
    sd_diff = sd(d$diff), min_diff = min(d$diff), max_diff = max(d$diff), mean_mcse = mean(d$mcse), n_above = sum(d$lo95 > 0))))
  sdp <- do.call(rbind, lapply(split(w, w$rule), function(d) data.frame(rule = d$rule[1], n_tunings = nrow(d), mean_primary = mean(d$primary),
    sd_primary = sd(d$primary), n_settings = length(unique(paste(d$learn_name, d$variant))), sd_c = sd(d$c))))
  wr(w, "o7_summary.csv"); wr(p, "o7_paired.csv"); wr(sdt, "o7_sd_diff.csv"); wr(sdp, "o7_sd_primary.csv")
}

if (item == "O8") {
  cl <- c4[c4$cell_id == "A23d5", ]; b <- c3[c3$cell_id == "A23", ]; R <- list(); Y <- list()
  k <- ch4[ch4$cell_id == "A23d5" & ch4$rule == "F1d5", ]
  kk <- list(learn = k$learn[1], v = k$variant[1], c = k$c[1], learn_name = k$learn_name[1], variant = k$variant_name[1], status = k$status[1])
  x <- col_row(cl$runkey, "F1d5", kk, goal_levels = SETA3_LEVELS10)
  if (is.null(x)) stop("O8: F1d5 reporting incomplete")
  R$F1d5 <- x$row; Y$F1d5 <- x$Y
  for (rn in strsplit(b$rules, ";")[[1]]) { k3 <- const4("A23", rn); x <- col_row(b$runkey, rn, k3)
    if (!is.null(x)) { R[[rn]] <- x$row; Y[[rn]] <- x$Y } }
  w <- cbind(data.frame(cell_id = "A23", N = b$N, ratio = b$ratio, lim = b$lim), do.call(rbind, R))
  Y <- alignY(Y)
  p <- paired4(Y, "F1d5")
  wr(w, "o8_summary.csv"); wr(cbind(data.frame(cell_id = "A23"), p), "o8_paired.csv"); wr(k, "o8_tuning.csv")
}
