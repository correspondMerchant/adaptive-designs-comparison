## summarize_v6.R -- reporting summaries in the V3 column format, designs named in rules=, always with F1, F2 and F1L.
## Out: summary_<tag>.csv, summary_long_<tag>.csv, paired_<tag>.csv (against F1, F2, F1L and vs= if given; K = designs other than F1 in the kind as in V3
## to V5, lo_K/hi_K with the normal quantile at 1 - 0.025/K and tau = 0, i.e. the first screen of step 2), Y_<tag>.rds (per-trial correct selection).
source("one_drug/v6_bqd_continual/lib_v6.R")
a <- commandArgs(TRUE); g1 <- function(k, d) { x <- grep(paste0("^", k, "="), a, value = TRUE); if (length(x)) sub(".*=", "", x[1]) else d }
FX <- c("F1", "F2", "F1L"); des <- strsplit(g1("rules", "bqd,continual"), ",")[[1]]; tag <- g1("tag", "v6"); vs <- setdiff(strsplit(g1("vs", ""), ",")[[1]], ""); cl <- cells3(); ch <- readRDS(file.path(OUT6, "tune/chosen_v6.rds"))
HS <- c("S1", "S2", "S3", "S4", "S5", "S8"); mc <- function(x) sd(x) / sqrt(length(x))
one <- function(i) { ce <- cl[i, ]; av <- c(strsplit(ce$rules, ";")[[1]], "F1L"); K <- length(av) - 2L; use <- c(FX, vs, des); use <- use[vapply(use, base6, "") %in% av]
  T <- list(); W <- list(); Lg <- list()
  for (rn in use) { k <- ch[ch$cell_id == ce$cell_id & ch$rule == rn, ]; if (nrow(k) != 1) stop("no choice ", ce$cell_id, rn)
    sc <- lapply(setNames(REP_GROUPS3, REP_GROUPS3), function(g) { f <- file6("rep", ce$runkey, rn, k$learn, g); if (is.na(f)) stop("no reporting trials ", ce$cell_id, " ", rn, " ", g); r <- readRDS(f); s <- score6(rn, r, k$variant, k$c); attr(s, "err") <- length(r$errors); attr(s, "lev") <- r$levels; s })
    rc <- sc$RC; si <- which.min(abs(attr(rc, "lev") - 0.6)); g <- rc$goal; er <- sum(vapply(sc, attr, 1L, "err"))
    sub <- c(list(RC_all = rc, RC_goal = rc[g, ], RC_null = rc[!g, ], RC_goal_below = rc[g & rc$goal_i < si, ], RC_goal_at = rc[g & rc$goal_i == si, ], RC_goal_above = rc[g & rc$goal_i > si, ]), sc[SETA2_SCENARIOS])
    m <- do.call(rbind, lapply(names(sub), function(q) { s <- sub[[q]]; s <- s[s$ok, ]; data.frame(truth = q, n = nrow(s), sel_correct = mean(s$correct_sel), sel_correct_mcse = mc(s$correct_sel), sel_low = mean(s$low), sel_high = mean(s$high),
      sel_none = mean(!s$sel), false_sel = mean(s$false_sel), false_sel_mcse = mc(s$false_sel), correct = mean(s$correct), p3 = mean(s$p3), share_unsafe = mean(s$share_unsafe), duration = mean(s$duration), n_meetings = mean(s$n_meetings), mean_resp = mean(s$mean_resp), net_fired = sum(s$net)) }))
    q <- function(t, col) m[[col]][m$truth == t]; ln <- names(S6[[rn]]$learn)[k$learn]; va <- S6[[rn]]$variants[k$variant]; h <- c(q("S0", "false_sel"), q("S6", "false_sel"), q("S7", "false_sel"))
    Lg[[rn]] <- cbind(data.frame(cell_id = ce$cell_id, rule = rn, column = "tuned", learn = k$learn, learn_name = ln, variant = va, c = k$c), m)
    W[[rn]] <- data.frame(cell_id = ce$cell_id, N = ce$N, ratio = ce$ratio, policy = ce$policy, lim = ce$lim, tox_ratio = ce$tox_ratio, n_levels = ce$nlev, centers = NA, icc = NA, stages = NA, what = ce$what, rule = rn, column = "tuned", complete = TRUE,
      status = k$status, learn = k$learn, learn_name = ln, variant = va, c = k$c, primary = q("RC_goal", "sel_correct"), primary_mcse = q("RC_goal", "sel_correct_mcse"), low_goal = q("RC_goal", "sel_low"), high_goal = q("RC_goal", "sel_high"),
      none_goal = q("RC_goal", "sel_none"), p3_goal = q("RC_goal", "p3"), p3_all = q("RC_all", "p3"), n_goal_curves = q("RC_goal", "n"), primary_below = q("RC_goal_below", "sel_correct"), primary_at = q("RC_goal_at", "sel_correct"), primary_above = q("RC_goal_above", "sel_correct"),
      scen_mean = mean(vapply(HS, q, 1, "sel_correct")), max_false_held = max(h), false_S0 = h[1], false_S6 = h[2], false_S7 = h[3], false_null_curves = q("RC_null", "false_sel"), unsafe_curves = q("RC_all", "share_unsafe"), unsafe_scen = mean(vapply(SETA2_SCENARIOS, q, 1, "share_unsafe")),
      meetings = q("RC_all", "n_meetings"), duration = q("RC_all", "duration"), duration_scen = mean(vapply(SETA2_SCENARIOS, q, 1, "duration")), errors = er, net_fired = sum(m$net_fired[m$truth %in% c("RC_all", SETA2_SCENARIOS)]), maxF_tuning = k$maxF, correct_TR = k$correct_TR)
    T[[rn]] <- list(seed = rc$seed, goal = g, y = rc$correct_sel, sc = lapply(sc[HS], function(s) list(seed = s$seed, y = s$correct_sel))) }
  w <- do.call(rbind, W); fd <- w$duration[w$rule == "F1"]; w$elig_false <- w$max_false_held <= w$lim + 0.03 + 1e-12; w$elig_unsafe <- w$unsafe_curves <= 0.20 + 1e-12
  w$elig_duration <- if (ce$policy == "pause") w$duration <= 1.5 * fd + 1e-9 else TRUE; w$eligible <- w$elig_false & w$elig_unsafe & w$elig_duration; P <- list()
  for (rn in setdiff(use, "F1")) for (b in setdiff(c(FX, vs), rn)) { A <- T[[rn]]; B <- T[[b]]; if (is.null(B)) next; if (!identical(A$seed, B$seed) || any(A$goal != B$goal)) stop("not the same trials"); d <- (A$y - B$y)[A$goal]
    ds <- rowMeans(sapply(HS, function(t) { if (!identical(A$sc[[t]]$seed, B$sc[[t]]$seed)) stop("not the same trials"); A$sc[[t]]$y - B$sc[[t]]$y })); z <- qnorm(1 - 0.025 / K); e <- mc(d)
    P[[length(P) + 1L]] <- data.frame(cell_id = ce$cell_id, rule = rn, versus = if (b == "F1") "fixed" else b, versus_rule = b, n_pairs = length(d), d_primary = mean(d), d_primary_mcse = e, lo95 = mean(d) - 1.96 * e, hi95 = mean(d) + 1.96 * e,
      d_scen = mean(ds), d_scen_mcse = mc(ds), K = K, z = z, lo_K = mean(d) - z * e, hi_K = mean(d) + z * e, versus_eligible = w$eligible[w$rule == b]) }
  list(w = w, l = do.call(rbind, Lg), p = do.call(rbind, P), Y = lapply(T, function(t) t[c("seed", "goal", "y")])) }
R <- parallel::mclapply(seq_len(nrow(cl)), function(i) tryCatch(one(i), error = function(e) paste("CELL FAILED", conditionMessage(e))), mc.cores = as.integer(g1("cores", 2)), mc.preschedule = FALSE)
bad <- vapply(R, is.character, TRUE); if (any(bad)) { print(unique(unlist(R[bad]))); quit(status = 1) }
b <- function(k) do.call(rbind, lapply(R, `[[`, k)); w <- b("w"); p <- b("p")
## first screen of step 2: tau = 0, normal quantile, against every eligible fixed design
s <- p[p$rule %in% des & p$versus_rule %in% FX & p$versus_eligible, ]; q <- aggregate(lo_K ~ cell_id + rule, s, min); w$screen_lo <- q$lo_K[match(paste(w$cell_id, w$rule), paste(q$cell_id, q$rule))]; w$needs_repeats <- w$eligible & !is.na(w$screen_lo) & w$screen_lo > 0
f <- function(n) file.path(OUT6, paste0(n, "_", tag, ".csv")); write.csv(w, f("summary"), row.names = FALSE); write.csv(b("l"), f("summary_long"), row.names = FALSE); write.csv(p, f("paired"), row.names = FALSE)
saveRDS(setNames(lapply(R, `[[`, "Y"), cl$cell_id), file.path(OUT6, paste0("Y_", tag, ".rds")))
cat("rows", nrow(w), "errors", sum(w$errors), "net_fired", sum(w$net_fired), "not eligible", sum(!w$eligible), "\n"); print(table(w$rule, w$eligible)); print(w[w$needs_repeats, c("cell_id", "rule", "learn_name", "primary", "screen_lo")], row.names = FALSE)
