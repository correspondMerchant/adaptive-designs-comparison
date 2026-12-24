## cei_2d_v3.R -- rule_A2_cei of designs/base/cei_v2.R (V2.3 behavior, unchanged) with two inner loops in C, for speed.
## The file sources designs/base/cei_v2.R (which sources designs/base/cei.R) into the same environment and then replaces
##   cei_fit -- the loop over the S0 prior draws giving the importance log weights is done by cei_ll_c;
##   cei_step -- the same R code as designs/base/cei.R, except that prep gets mu, sd and the Cholesky factor of each
##                 resampled draw from cei_post_c (cei_post + cei_chol(C + diag(1e-8)) of designs/base/cei.R).
## The C code (cei_fast_2d_v3.c) uses the same kernel arithmetic, the same LAPACK / BLAS routines that R's chol,
## backsolve, %*% and crossprod call (dpotrf, dtrsm, dgemv, dsyrk), the same jitter fallback as cei_chol and
## long double sums as R's sum and mean. check_cei_fast_v3_2d.R verifies identical results against the R code
## on every call inside whole trials and identical engine rows; step 1 also reproduces the V2.3 cells.
## No learning or selection constant is touched. options(cei_fast_v3 = FALSE) uses the R code of designs/base/cei.R.
## V3 re-scoring: recommend also returns, in state$v3, the posterior mean response and P(safe) of every pair
## (the gate statistics of the final selection), so the selection can be re-applied for any margin / psafe.
`%||%` <- function(a, b) if (is.null(a)) b else a
source("designs/base/cei_v2.R")
cei_fit_r <- cei_fit
cei_step_r <- cei_step
.cei_v3_so <- "designs/v3/cei_fast_2d_v3.so"
if (!is.loaded("cei_ll_c")) dyn.load(.cei_v3_so)
cei_fast_on <- function() !identical(getOption("cei_fast_v3", TRUE), FALSE)

cei_fit <- function(idx, y, beta_P, draws, D, sd_floor = 0) {
  if (!cei_fast_on() || length(D) != 2) return(cei_fit_r(idx, y, beta_P, draws, D, sd_floor))
  cen <- mean(y); sc <- max(if (length(y) > 1) sd(y) else 0, sd_floor, 1e-8)
  yn <- (y - cen) / sc
  ui <- sort(unique(idx)); g <- match(idx, ui)
  nu_ <- tabulate(g, length(ui)); ybar <- as.vector(rowsum(yn, g, reorder = TRUE)) / nu_
  bu <- (beta_P[ui] - cen) / sc
  W <- sum((yn - ybar[g])^2); n <- length(y); m <- length(ui)
  r <- ybar - bu
  p <- length(D); S0 <- nrow(draws)
  Du <- lapply(D, function(M) M[ui, ui, drop = FALSE])
  dd <- draws; storage.mode(dd) <- "double"
  ll <- .Call("cei_ll_c", Du[[1]], Du[[2]], as.double(r), as.double(nu_), dd, as.double(n), as.double(W))
  w <- exp(ll - max(ll)); w <- w / sum(w)
  list(ui = ui, nu = nu_, r = r, cen = cen, sc = sc, draws = draws, w = w, ess = 1 / sum(w^2), p = p,
       D = D, beta_P = beta_P)
}

cei_step <- function(fitf, fitg, cand, gdag, S = 200) {
  if (!cei_fast_on() || fitf$p != 2 || fitg$p != 2) return(cei_step_r(fitf, fitg, cand, gdag, S))
  nc <- length(cand)
  idf <- cei_sysres(fitf$w, S); idg <- cei_sysres(fitg$w, S)
  gdn <- (gdag - fitg$cen) / fitg$sc
  prep <- function(fit, ids) {
    u <- unique(ids)
    pre <- (fit$beta_P[cand] - fit$cen) / fit$sc
    D1 <- fit$D[[1]]; D2 <- fit$D[[2]]; ui <- as.integer(fit$ui); cd <- as.integer(cand)
    r <- as.double(fit$r); nu <- as.double(fit$nu)
    L <- lapply(u, function(s) {
      th <- as.double(fit$draws[s, ])
      .Call("cei_post_c", D1, D2, ui, cd, r, nu, as.double(pre), th[1:4])
    })
    L[match(ids, u)]
  }
  QF <- prep(fitf, idf); QG <- prep(fitg, idg)
  Zf <- matrix(rnorm(nc * S), nc); Zg <- matrix(rnorm(nc * S), nc)
  cei <- numeric(nc); mu_f <- numeric(nc); mu_g <- numeric(nc); psafe <- numeric(nc); dopt <- integer(S)
  for (s in seq_len(S)) {
    qf <- QF[[s]]; qg <- QG[[s]]
    fdraw <- qf$mu + as.vector(crossprod(qf$R, Zf[, s]))
    gdraw <- qg$mu + as.vector(crossprod(qg$R, Zg[, s]))
    feas <- gdraw <= gdn
    if (any(feas)) {
      fstar <- min(fdraw[feas]); dopt[s] <- which(feas)[which.min(fdraw[feas])]
    } else { fstar <- max(fdraw); dopt[s] <- NA_integer_ }
    u <- (fstar - qf$mu) / qf$sd
    ps <- pnorm((gdn - qg$mu) / qg$sd)
    cei <- cei + ((fstar - qf$mu) * pnorm(u) + qf$sd * dnorm(u)) * ps
    mu_f <- mu_f + qf$mu; mu_g <- mu_g + qg$mu; psafe <- psafe + ps
  }
  popt <- tabulate(dopt[!is.na(dopt)], nc); popt <- if (sum(popt) > 0) popt / sum(popt) else popt
  H <- if (sum(popt) > 0) -sum(popt[popt > 0] * log(popt[popt > 0])) else NA_real_
  list(cei = cei / S, popt = popt, H = H, mode = if (sum(popt) > 0) which.max(popt) else NA_integer_,
       mu_f = fitf$cen + fitf$sc * mu_f / S, mu_g = fitg$cen + fitg$sc * mu_g / S, psafe = psafe / S,
       n_feasible = sum(!is.na(dopt)), ess_f = fitf$ess, ess_g = fitg$ess)
}

## rule_A2_cei_v3: rule_A2_cei with recommend also returning v3stat = matrix over the pairs of cfg$levels2 with
## columns resp (posterior mean response, -mu_f) and psafe (P(g <= limit)); all NA when the rule recommends NA before
## any fit (stopped, or fewer than 2 rule outcomes). Selection at (psafe level s, margin c): the cheapest
## (cei2_order) open and eligible pair with resp >= p_goal + c and psafe >= s. The returned dose is the V2.3 one.
rule_A2_cei_v3 <- rule_A2_cei
rule_A2_cei_v3$recommend <- function(obs, state, cfg) {
  G <- state$G; nc <- state$nc
  st <- matrix(NA_real_, nc, 2, dimnames = list(NULL, c("resp", "psafe")))
  o <- cei2_obs(obs, cfg)
  inf <- list(stopped = state$stopped, ess_g = if (is.null(state$ess)) NA_real_ else unname(state$ess[["g"]]))
  if (state$stopped || is.null(o) || sum(!o$placebo) < 2) return(list(dose = NA, state = state, info = inf, v3stat = st))
  sp <- cei2_fit_step(o, state, cfg, seq_len(nc), seed_add = 777L)
  el <- cfg$eligible2 %||% cfg$eligible %||% rep(TRUE, nc); if (length(el) != nc) el <- rep(TRUE, nc)
  st[, "resp"] <- -sp$mu_f; st[, "psafe"] <- sp$psafe
  good <- which(-sp$mu_f >= cfg$p_goal + cei2_par(cfg, "cei_margin", 0) &
                sp$psafe >= cei2_par(cfg, "cei_psafe", 0.8) & cei2_open(cfg, nc) & as.logical(el))
  state$rec_info <- list(resp = -sp$mu_f, psafe = sp$psafe, ess = c(f = sp$ess_f, g = sp$ess_g))
  if (!length(good)) return(list(dose = NA, state = state, info = inf, v3stat = st))
  j <- cei2_order(G, good)[1]
  list(dose = as.numeric(G[j, ]), state = state, info = inf, v3stat = st)
}
