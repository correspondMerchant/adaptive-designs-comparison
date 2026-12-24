## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## ewoc2_2d_v5.R -- the ewoc2 rule of V4 item T3 (designs/v4/ewoc2_2d_v4.R, key ewoc2v4) with one change of
## arithmetic order only, for speed: in the efficacy importance sampling (eff_posterior of designs/v3/
## ewoc2_2d_v3.R) the row maximum of the log proposal densities, apply(lq, 1, max), is computed as a running pmax
## over the columns. The maximum of a few doubles is exact in any order, so every weight, statistic and decision is
## bit-identical (checked by repro_2d_v5.R with identical against saved V4 trials). With the T3 computation
## (320,000 final draws) apply took about 0.9 s of the 5 s per trial at N 200.
## Sources the V4 rule file (not edited), which sources the V3 rule file (not edited).
source("designs/v4/ewoc2_2d_v4.R")
.rowmax_v5 <- function(m) {
  mx <- m[, 1]
  if (ncol(m) > 1) for (j in 2:ncol(m)) mx <- pmax(mx, m[, j])
  mx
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
    mx <- .rowmax_v5(lq); lmix <- mx + log(rowMeans(exp(lq - mx)))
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
## recommend: the V3 end-of-trial code (rule_A2_ewoc2_v3$recommend) with the linear predictor of the pairs,
## mm_t(eff_design(G), ep$B), computed once and used for both the posterior mean and P(resp >= p_goal) (V3 computed
## the same matrix twice, once inside post_prob_eff); then the V4 wrapper (F times the final computation).
.ewoc2_rec_v5 <- function(obs, state, cfg) {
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
  eta <- mm_t(eff_design(G[, 1], G[, 2]), ep$B)
  st[, "mean"] <- drop(pnorm(eta) %*% ep$w)
  st[, "prob"] <- drop((eta > qnorm(pg)) %*% ep$w)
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
rule_A2_ewoc2_v5 <- rule_A2_ewoc2_v4
rule_A2_ewoc2_v5$recommend <- function(obs, state, cfg) {
  F <- cfg$ewoc2_final_F
  if (is.null(F)) return(.ewoc2_rec_v5(obs, state, cfg))
  sB <- state
  sB$opts$M_tox <- 20000 * F; sB$opts$ess_min <- 500 * F; sB$opts$M_adapt <- 10000 * F
  sB$tcache <- NULL
  cfB <- cfg; cfB$ewoc2_rec_K <- 5000 * F
  r <- .ewoc2_rec_v5(obs, sB, cfB)
  r$state <- state
  r
}
