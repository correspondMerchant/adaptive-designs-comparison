## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## ewoc2_2d_v3.R -- rule_A2_ewoc2 of designs/base/ewoc2_v2.R (V2.3 behavior, unchanged) with two inner loops in C.
## Sources designs/base/ewoc2_v2.R (which sources designs/base/ewoc2.R) into the same environment, then replaces
##   tox_ll -- by ewoc2_tox_ll_c (the same expression per observation and draw);
##   eff_posterior -- the same R code as designs/base/ewoc2.R except that the importance target ltarget is evaluated by
##                      ewoc2_ltarget_c (zb, mm_t, colSums(pnorm(...)), the prior terms, same order and long
##                      double sums as colSums / rowSums).
## The C code (ewoc2_fast_2d_v3.c) calls R's own math library (pnorm, qgamma, dnorm). check_ewoc2_fast_v3_2d.R
## verifies identical results against the R code on every call inside whole trials and identical engine rows.
## No learning or selection constant is touched. options(ewoc2_fast_v3 = FALSE) uses the R code.
`%||%` <- function(a, b) if (is.null(a)) b else a
source("designs/base/ewoc2_v2.R")
tox_ll_r <- tox_ll
eff_posterior_r <- eff_posterior
.ewoc2_v3_so <- "designs/v3/ewoc2_fast_2d_v3.so"
if (!is.loaded("ewoc2_ltarget_c")) dyn.load(.ewoc2_v3_so)
ewoc2_fast_on <- function() !identical(getOption("ewoc2_fast_v3", TRUE), FALSE)

## groups of identical terms: grp (1-based group of each row, in row order) and rep (first row of each group)
ewoc2_groups <- function(...) {
  k <- do.call(paste, c(lapply(list(...), function(v) sprintf("%.17g", v)), sep = "|"))
  u <- unique(k); list(grp = match(k, u), rep = match(u, k))
}
tox_ll <- function(d, x, y, z, ll = 0) {
  if (!ewoc2_fast_on()) return(tox_ll_r(d, x, y, z, ll))
  if (!length(x)) return(ll)
  gr <- ewoc2_groups(x, y, as.numeric(z == 1))
  .Call("ewoc2_tox_ll_c", as.double(d$a0), as.double(d$a1), as.double(d$a2), as.double(d$a3), as.double(x),
        as.double(y), as.double(z), as.double(ll), as.integer(gr$grp), as.integer(gr$rep))
}

eff_posterior <- function(obs, opts, start = NULL) {
  if (!ewoc2_fast_on()) return(eff_posterior_r(obs, opts, start))
  Xd <- eff_design(obs$dose, obs$dose2); e <- obs$y
  th0 <- if (is.null(start)) c(qnorm(if (length(e)) max(0.02, min(0.98, mean(e))) else 0.2), 0, 0, 0, 0, 0) else start
  Xdd <- Xd; storage.mode(Xdd) <- "double"; ed <- as.double(e)
  f <- function(th) -.Call("ewoc2_lpost_c", as.double(th), Xdd, ed)
  fit <- optim(th0, f, method = "BFGS", control = list(maxit = 300, reltol = 1e-10))
  H <- optimHess(fit$par, f)
  S <- tryCatch(solve(H), error = function(err) NULL)
  if (is.null(S) || any(!is.finite(S)) || any(eigen(S, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    ev <- eigen(H, symmetric = TRUE); ev$values <- pmax(ev$values, 1e-3)
    S <- ev$vectors %*% diag(1 / ev$values) %*% t(ev$vectors)
  }
  S <- (S + t(S)) / 2 * opts$eff_scale^2
  gr <- if (nrow(Xdd)) ewoc2_groups(Xdd[, 2], Xdd[, 3], ed) else list(grp = integer(0), rep = integer(0))
  ZB <- NULL
  ltarget <- function(u) { storage.mode(u) <- "double"
    o <- .Call("ewoc2_ltarget_c", u, Xdd, ed, as.integer(gr$grp), as.integer(gr$rep))
    ZB <<- rbind(ZB, o[[2]]); o[[1]] }
  K <- opts$K_eff; J <- opts$eff_iter
  U <- NULL; LT <- NULL; props <- list(); mu <- fit$par; LQ <- NULL
  for (j in 1:J) {
    props[[j]] <- list(mu = mu, S = S)
    uj <- rmvt_fixed(K, mu, S, 5, opts$eff_seed + j)
    if (j > 1) LQ <- cbind(LQ, dmvt_log(U, mu, S, 5))
    U <- rbind(U, uj); LT <- c(LT, ltarget(uj))
    LQ <- rbind(LQ, matrix(sapply(props, function(p) dmvt_log(uj, p$mu, p$S, 5)), nrow = K))
    lq <- LQ
    mx <- apply(lq, 1, max); lmix <- mx + log(rowMeans(exp(lq - mx)))
    lw <- LT - lmix; lw[!is.finite(lw)] <- -Inf
    w <- exp(lw - max(lw)); w <- w / sum(w)
    if (j < J) {
      mu <- colSums(U * w)
      Cm <- crossprod(sqrt(w) * (U - matrix(mu, nrow(U), 6, byrow = TRUE)))
      S <- (Cm + t(Cm)) / 2 * 1.2^2 + diag(1e-4, 6)
    }
  }
  r <- list(B = cbind(U[, 1], ZB[, 1], ZB[, 2], ZB[, 3], U[, 5:6]), w = w, ess = 1 / sum(w^2), mode = fit$par)
  keep <- which(r$w > 1e-10 * max(r$w)); r$B <- r$B[keep, , drop = FALSE]; r$w <- r$w[keep] / sum(r$w[keep])
  r$med <- apply(r$B, 2, function(v) wquantile(v, r$w, 0.5))
  r
}

## rule_A2_ewoc2_v3: rule_A2_ewoc2 with recommend also returning v3stat = matrix over the pairs of cfg$levels2
## with columns plugin (plug-in P(resp) at the coefficient medians), mean (posterior mean P(resp)), prob
## (P(piE >= p_goal | D)), pt (plug-in P(DLT)) and n_at (treated patients at the pair), all from the same final
## fits as V2.3 (one efficacy fit with K 5000 x 4); all NA when the rule recommends NA before any fit.
## Selection at (statistic v, pick, cut-off c): open and eligible pairs with pt <= theta_Z and stat_v >= cut, where
## cut = p_goal + c for plugin / mean (margin) and cut = c for prob (posterior probability); then the cheapest
## (ewoc2v2_order) or the one with most patients (ties cheapest). The returned dose is the V2.3 one.
rule_A2_ewoc2_v3 <- rule_A2_ewoc2
rule_A2_ewoc2_v3$recommend <- function(obs, state, cfg) {
  o <- state$opts; G <- state$G
  st <- matrix(NA_real_, nrow(G), 5, dimnames = list(NULL, c("plugin", "mean", "prob", "pt", "n_at")))
  ob <- ewoc2v2_obs(obs, cfg)
  if (state$stopped || sum(!ob$placebo) < 2) return(list(dose = NA, state = state, v3stat = st))
  tp <- tox_posterior(ob, o, state$tcache); med <- tox_medians(tp$post)
  oe <- o
  if (!isTRUE(cfg$ewoc2_accurate)) { oe$K_eff <- cfg$ewoc2_rec_K %||% 5000; oe$eff_iter <- 4 }
  ep <- eff_posterior(ob, oe, state$eff_start)
  pg <- cfg$p_goal %||% 0.5
  st[, "plugin"] <- peff_b(ep$med, G[, 1], G[, 2])
  st[, "mean"] <- drop(pnorm(mm_t(eff_design(G[, 1], G[, 2]), ep$B)) %*% ep$w)
  st[, "prob"] <- post_prob_eff(ep, G[, 1], G[, 2], pg)
  rs <- ewoc2v2_par(cfg, "rec_stat")
  pe <- switch(rs, plugin = st[, "plugin"], mean = st[, "mean"], prob = st[, "prob"], stop("unknown rec_stat ", rs))
  cut <- if (rs == "prob") 0.5 else pg
  pt <- pdlt_med(med, G[, 1], G[, 2]); st[, "pt"] <- pt
  D <- ewoc2v2_treated(obs)
  n_at <- vapply(seq_len(nrow(G)), function(j) sum(abs(D[, 1] - G[j, 1]) < 1e-9 & abs(D[, 2] - G[j, 2]) < 1e-9),
                 numeric(1))
  st[, "n_at"] <- n_at
  el <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nrow(G)); if (length(el) != nrow(G)) el <- rep(TRUE, nrow(G))
  ok <- which(pe >= cut - 1e-12 & pt <= o$theta_Z & n_at >= ewoc2v2_par(cfg, "rec_min_n") &
                ewoc2v2_open(cfg, G) & as.logical(el))
  state$rec_info <- list(pe = pe, pt = pt, n_at = n_at, ess_tox = tp$post$ess, ess_eff = ep$ess)
  if (!length(ok)) return(list(dose = NA, state = state, v3stat = st))
  j <- if (ewoc2v2_par(cfg, "rec_pick") == "most_n") {
    oc <- ewoc2v2_order(G, ok); oc[which.max(n_at[oc])]
  } else ewoc2v2_order(G, ok)[1]
  list(dose = as.numeric(G[j, ]), state = state, v3stat = st)
}
