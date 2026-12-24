# Independent recomputation, two drugs. New code; sources nothing from the simulation.
S <- "."; A <- file.path(S, "checks/independent/recompute")
lg <- function(p) log(p / (1 - p)); ex <- function(x) 1 / (1 + exp(-x)); se <- function(x) sd(x) / sqrt(length(x))
v5 <- c(.2, .4, .6, .8, 1); G5 <- cbind(rep(v5, 5), rep(v5, each = 5)); v3 <- c(.2, .6, 1); G3 <- cbind(rep(v3, 3), rep(v3, each = 3))
logi <- function(d1, p1) function(d) ex(lg(.3) + (lg(p1) - lg(.3)) * d / d1); tox1 <- function(cr) function(m) ex(lg(.05) + (lg(.3) - lg(.05)) * m / cr)
sx <- function(a, b) .25 * (a + b) + .5 * sqrt(a * b)
one2 <- function(f, cr) function(L) cbind(f(sx(L[, 1], L[, 2])), tox1(cr)((L[, 1] + L[, 2]) / 2))
tab2 <- function(R, a, b1, b2) function(L) cbind(R[cbind(match(round(L[, 1], 6), v5), match(round(L[, 2], 6), v5))], ex(a + b1 * L[, 1] + b2 * L[, 2]))
T7 <- matrix(c(.34, .39, .45, .55, .60), 5, 5)   # Table 2 (continued) of the paper
T8 <- rbind(c(.32, .34, .36, .38, .40), c(.34, .42, .55, .58, .60), c(.36, .45, .63, .67, .70), c(.38, .50, .66, .71, .75), c(.40, .55, .70, .75, .79))
T9 <- rbind(c(.36, .39, .42, .44, .46), c(.42, .44, .44, .43, .42), c(.46, .46, .44, .41, .38), c(.55, .50, .45, .40, .35), c(.60, .54, .46, .39, .33))
c0s <- function(L) { q <- function(a, b) ((.3 * a + .7 * b + a * b) / 2)^2; t <- function(a, b) ex(-3.4 + 1.3 * (a + b)); E <- .16 / max(q(G5[, 1], G5[, 2])[t(G5[, 1], G5[, 2]) <= .3]); cbind(.3 + E * q(L[, 1], L[, 2]), t(L[, 1], L[, 2])) }
SC <- list(S0_2d = one2(function(d) 0 * d + .3, .95), S1_2d = one2(logi(.6, .53), .95), S2_2d = one2(logi(1, .53), 1.05), S3_2d = one2(function(d) .3 + .35 * d / (.1 + d), .95),
  S4_2d = one2(function(d) .3 + .22 * 1.4135 * d / (.4135 + d), .95), S5_2d = one2(function(d) .3 + 1.04 * d * (1 - d), .95), S6_2d = one2(logi(1, .45), .95),
  T7 = tab2(T7, -3.2, 1, 2), T8 = tab2(T8, -3.4, 1.3, 1.3), T9 = tab2(T9, -3.4, 1.3, 1.3), T10 = tab2(.3 + (T8 - .3) * .16 / .49, -3.4, 1.3, 1.3), C0_2d = one2(logi(1, .42), .95), C0s_2d = c0s)
rsurf <- function(seed, L) {
  set.seed(seed); u <- runif(16); a <- c(0, 0); g <- 0; k <- findInterval(u[6], c(.4, .6, .8))
  if (k == 0) a <- .3 + .7 * u[7:8]; if (k == 1) a <- if (u[7] < .5) c(1, 0) else c(0, 1)
  if (k == 2) { a <- .1 + .4 * u[7:8]; g <- .5 + 1.5 * u[9] }; if (k == 3) { a <- .5 + .5 * u[7:8]; g <- -(.5 + u[9]) * min(a) }
  h <- if (u[4] < .5) 1 + 3 * u[5] else 1; e <- .1 + .9 * u[3]; s <- pmax(0, a[1] * L[, 1] + a[2] * L[, 2] + g * L[, 1] * L[, 2]) / max(a, sum(a) + g)
  w <- .25 + .75 * u[10:11]
  rbind(.15 + .2 * u[1] + .45 * u[2] * s^h / (e^h + s^h) * (1 + e^h), tox1(.6 + .9 * u[12])((w[1] * L[, 1] + w[2] * L[, 2]) / sum(w)))
}
.C <- new.env()
truth <- function(g, sd, L) { key <- paste(g, nrow(L), length(sd), sum(as.numeric(sd))); if (!is.null(.C[[key]])) return(.C[[key]]); n <- length(sd)
  if (!is.null(SC[[g]])) { q <- SC[[g]](L); P <- matrix(q[, 1], n, nrow(L), byrow = TRUE); T <- matrix(q[, 2], n, nrow(L), byrow = TRUE) }
  else { X <- lapply(sd, function(s) rsurf(if (g == "RC2") s + 9e6 else s - 7.5e6 + 5e6 + 8e6, L)); P <- do.call(rbind, lapply(X, function(x) x[1, ])); T <- do.call(rbind, lapply(X, function(x) x[2, ])) }
  U <- T > .3 + 1e-12; r <- list(U = U, cls = ifelse(U | P > .6 + 1e-9, 2L, ifelse(P < .5 - 1e-9, 0L, 1L)), goal = rowSums(P >= .5 - 1e-9 & !U) > 0); .C[[key]] <- r; r }
# ---- orders: "run" = the order the saved scoring used; "goal" = order that defines the goal pair, exact ties; "prog" = the same with unrounded sums
ORD <- function(L, w) { s <- L[, 1] + L[, 2]; r <- round(s, 6); d <- abs(L[, 1] - L[, 2]); switch(w, goal = order(r, round(d, 6), L[, 1]), prog = order(s, d, L[, 1]), big1 = order(s, -L[, 1])) }
base <- function(rn) sub("v?4$", "", rn)
VP <- list(factorial = c(0, .05, .1), factorial5 = c(0, .05, .1), cei = c(.7, .8, .9, .95))
stat <- function(rn, r, v) { b <- base(rn); X <- function(k) matrix(r$st[, , k], dim(r$st)[1]); ok <- matrix(r$lev[, 3, ], dim(r$st)[1]) == 1 & matrix(r$lev[, 4, ], dim(r$st)[1]) == 1
  s <- switch(b, factorial = , factorial5 = ifelse(X("p") >= .5 + VP$factorial[v] - 1e-12, X("q") + 1e-12, NA), stagewise = pnorm((X("eta") + 1e-12) / X("se")),
    cei = ifelse(X("psafe") >= VP$cei[v], X("resp") - .5, NA), ewoc2 = ifelse(X("pt") <= .3, switch((v - 1) %% 3 + 1, X("plugin") - .5, X("mean") - .5, X("prob")) + 1e-12, NA))
  s[!ok | is.na(ok)] <- NA; s }
pick <- function(rn, r, v, c, w) { z <- stat(rn, r, v) >= c; if (base(rn) == "stagewise") { X <- function(k) matrix(r$st[, , k], dim(r$st)[1]); z <- !is.na(stat(rn, r, v)) & X("eta") - qnorm(c) * X("se") >= -1e-12 }
  z[is.na(z)] <- FALSE; o <- ORD(r$levels, w)
  if (base(rn) == "ewoc2" && v > 3) { n <- matrix(r$st[, , "n_at"], nrow(z)); n[!z] <- -1; k <- max.col(n[, o], ties.method = "first") } else k <- max.col(z[, o] + 0, ties.method = "first")
  j <- o[k]; j[rowSums(z) == 0] <- NA; j }
defw <- function(rn) switch(base(rn), stagewise = "big1", factorial = , factorial5 = "prog", "goal")
abd <- function(l) { d <- dim(l[[1]]); a <- array(NA_real_, c(sum(sapply(l, function(x) dim(x)[1])), d[-1]), c(list(NULL), dimnames(l[[1]])[-1])); k <- 0; for (x in l) { a[k + seq_len(dim(x)[1]), , ] <- x; k <- k + dim(x)[1] }; a }
load <- function(dir, rn, l, g) { f <- Sys.glob(file.path(dir, sprintf("%s_L%d_%s_c*.rds", rn, l, g))); if (!length(f)) return(NULL); R <- lapply(sort(f), readRDS)
  list(st = abd(lapply(R, `[[`, "st")), lev = abd(lapply(R, `[[`, "lev")), scal = do.call(rbind, lapply(R, `[[`, "scal")), levels = as.matrix(R[[1]]$levels), group = g, err = sum(lengths(lapply(R, `[[`, "errors")))) }
.R <- new.env()
rep_ <- function(N, rn, l, g) { k <- paste(N, rn, l, g); if (!is.null(.R[[k]])) return(.R[[k]]); for (V in c("v5", "v4", "v3")) { r <- load(file.path(S, "two_drugs", V, "out/rep", paste0("N", N)), rn, l, g); if (!is.null(r)) { .R[[k]] <- r; return(r) } }; NULL }
EX <- c(cls = 0, goal5 = 0, net = 0, err = 0, n = 0, unsafe = 0)
score <- function(r, rn, v, c, w = defw(rn)) { sd <- r$scal[, "seed"]; t <- truth(r$group, sd, r$levels); g5 <- truth(r$group, sd, G5)$goal; j <- pick(rn, r, v, c, w); ix <- cbind(seq_along(j), j)
  EX <<- EX + c(sum(matrix(r$lev[, 1, ], length(j)) != t$cls), sum(g5 != !is.na(r$scal[, "goal5_i"])), sum(matrix(r$lev[, 3, ], length(j))[ix] != 1, na.rm = TRUE), r$err, length(j), sum(matrix(r$lev[, 6, ], length(j)) != t$U))
  data.frame(seed = sd, goal = g5, sel = !is.na(j), cor = t$cls[ix] %in% 1L, share = r$scal[, "share_unsafe"], dur = r$scal[, "duration"], meet = r$scal[, "n_meetings"]) }
NL <- c(factorial = 1, factorial5 = 1, stagewise = 8, stagewise4 = 8, ewoc2 = 2, ewoc2v4 = 2, cei = 6); NV <- c(factorial = 3, factorial5 = 3, stagewise = 1, stagewise4 = 1, ewoc2 = 6, ewoc2v4 = 6, cei = 4)
rng <- function(rn, v) switch(base(rn), factorial = , factorial5 = c(.5, .9999), stagewise = c(.2, .9999), cei = c(-.1, .3), ewoc2 = if (v %% 3 == 0) c(.2, .9999) else c(-.1, .3))
tune <- function(dir, rn, lims, w = defw(rn)) { out <- NULL
  for (l in seq_len(NL[[rn]])) { R <- lapply(c("C0_2d", "C0s_2d", "TR2"), function(g) load(dir, rn, l, g)); un <- mean(R[[3]]$scal[, "share_unsafe"])
    for (v in seq_len(NV[[rn]])) { th <- lapply(R[1:2], function(r) { x <- stat(rn, r, v); x[is.na(x)] <- -Inf; apply(x, 1, max) }); rg <- rng(rn, v); F <- function(c) max(sapply(th, function(x) mean(x >= c)))
      for (lm in lims) { c0 <- if (F(rg[1]) <= lm + 1e-12) rg[1] else if (F(rg[2]) > lm + 1e-12) rg[2] else max(sapply(th, function(x) sort(x, decreasing = TRUE)[floor(lm * length(x) + 1e-9) + 1])) + 2e-16
        s <- score(R[[3]], rn, v, c0, w); out <- rbind(out, data.frame(rule = rn, learn = l, variant = v, lim = lm, c = c0, maxF = F(c0), cor = mean(s$cor), unsafe = un)) } } }
  out }
choose <- function(t) { p <- t[t$maxF <= t$lim + .005 + 1e-12 & t$unsafe <= .2, ]; stopifnot(nrow(p) > 0); p[order(-round(p$cor, 9), round(p$maxF, 9), p$learn, p$variant), ][1, ] }
SD <- c(factorial = "v3", factorial5 = "v3", stagewise = "v3", ewoc2 = "v3", cei = "v3", stagewise4 = "v4", ewoc2v4 = "v4")
if (sys.nframe() == 0) {
LM <- c(.1, .05, .2); NG <- setdiff(names(SC), c("C0_2d", "C0s_2d"))
C3 <- read.csv(file.path(S, "two_drugs/v3/out/tuning_choice_2d_v3.csv")); C3 <- C3[C3$kind == "tuned", ]
cc <- c("N", "lim", "rule", "learn", "variant", "c"); CHO <- rbind(C3[cc], read.csv(file.path(S, "two_drugs/v4/out/tuning_choice_t1.csv"))[cc], read.csv(file.path(S, "two_drugs/v4/out/tuning_choice_t3_rep.csv"))[cc])
one <- function(i) { N <- c(100, 200)[(i > 7) + 1]; rn <- names(SD)[(i - 1) %% 7 + 1]; if (rn == "ewoc2v4" && N == 100) return(NULL)
  res <- NULL; Y <- list(); tt <- tune(file.path(S, "two_drugs", SD[[rn]], "out/tune", paste0("N", N)), rn, LM); tg <- if (rn == "stagewise4") tune(file.path(S, "two_drugs/v4/out/tune", paste0("N", N)), rn, LM, "goal")
  for (lm in LM) { k <- CHO[CHO$N == N & CHO$rule == rn & abs(CHO$lim - lm) < 1e-9, ]; stopifnot(nrow(k) == 1); my <- choose(tt[tt$lim == lm, ])
    set <- list(run = list(k, defw(rn))); if (base(rn) %in% c("factorial", "factorial5")) set$exact <- list(k, "goal")
    if (rn == "stagewise4") { set$goal_samec <- list(k, "goal"); set$goal_retuned <- list(choose(tg[tg$lim == lm, ]), "goal") }
    for (q in names(set)) { z <- set[[q]][[1]]; w <- set[[q]][[2]]; s <- lapply(setNames(nm = c("RC2", NG)), function(g) { r <- rep_(N, rn, z$learn, g); if (is.null(r)) NULL else score(r, rn, z$variant, z$c, w) })
      if (is.null(s$RC2)) { cat("no reporting trials", N, rn, lm, q, z$learn, "\n"); next }
      g <- s$RC2[s$RC2$goal, ]; Y[[paste(rn, lm, q)]] <- g$cor; f <- function(z) mean(s[[z]]$sel); f8 <- NA
      if (N == 200 && lm == .1 && rn %in% c("factorial5", "ewoc2v4")) f8 <- max(sapply(c("S6_2d", "T10"), function(g) { x <- score(load(file.path(S, "two_drugs/v5/out/elig/N200"), rn, z$learn, g), rn, z$variant, z$c, w); mean(c(s[[g]]$sel, x$sel)) }))
      res <- rbind(res, data.frame(N = N, lim = lm, rule = rn, ver = q, n = nrow(g), prim = mean(g$cor), pse = se(g$cor), F6 = f("S6_2d"), F10 = f("T10"), F8000 = f8, unsafe = mean(s$RC2$share), dur = mean(s$RC2$dur), meet = mean(s$RC2$meet),
        unMax = max(sapply(s[NG], function(x) mean(x$share))), S1 = mean(s$S1_2d$cor), learn = z$learn, variant = z$variant, c = z$c, my_learn = my$learn, my_variant = my$variant, my_c = my$c, my_cor = my$cor)) } }
  list(res = res, Y = Y, EX = EX) }
R <- parallel::mclapply(1:14, one, mc.cores = 3, mc.preschedule = FALSE); bad <- sapply(R, inherits, "try-error"); if (any(bad)) print(R[bad])
print(Reduce(`+`, lapply(R[!sapply(R, is.null)], `[[`, "EX")))
write.csv(do.call(rbind, lapply(R, `[[`, "res")), file.path(A, "two_mine.csv"), row.names = FALSE)
out <- NULL; for (N in c(100, 200)) { Y <- do.call(c, lapply(R[if (N == 100) 1:7 else 8:14], `[[`, "Y")); for (b in names(Y)) for (a in names(Y)) { x <- strsplit(a, " ")[[1]]; y <- strsplit(b, " ")[[1]]; if (a == b || x[2] != y[2]) next
  d <- Y[[a]] - Y[[b]]; out <- rbind(out, data.frame(N = N, lim = x[2], rule = x[1], ver = x[3], ref = y[1], refver = y[3], n = length(d), d = mean(d), m = se(d))) } }
write.csv(out, file.path(A, "two_paired.csv"), row.names = FALSE)
# repeated tunings with 200 patients
rr <- NULL
for (r in 0:2) { ch <- lapply(c("factorial", "factorial5", "ewoc2v4"), function(rn) { d <- if (r == 0) file.path(S, "two_drugs", SD[[rn]], "out/tune/N200") else file.path(S, "two_drugs", if (rn == "factorial5") "v5" else "v4", "out", paste0("tune_r", r), "N200"); tune(d, rn, LM) })
  for (lm in LM) { k <- lapply(ch, function(t) choose(t[t$lim == lm, ])); Y <- lapply(k, function(z) { s <- score(rep_(200, z$rule, z$learn, "RC2"), z$rule, z$variant, z$c); s$cor[s$goal] })
    rr <- rbind(rr, data.frame(rep = r, lim = lm, d53 = mean(Y[[2]] - Y[[1]]), e3 = mean(Y[[3]] - Y[[1]]), e5 = mean(Y[[3]] - Y[[2]]), learn = k[[3]]$learn, variant = k[[3]]$variant, c = k[[3]]$c)) } }
write.csv(rr, file.path(A, "two_reps.csv"), row.names = FALSE)
}
