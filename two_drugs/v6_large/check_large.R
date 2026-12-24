## check_large.R -- second route: the independent recomputation's functions (checks/independent/recompute/two.R: truths rebuilt from the seeds, own cutoff
## search, own choice of setting, own scoring; no simulation code) on the saved trials; compared with cell_large.csv and
## d2_large.csv. The t quantile is found by numerical integration of the density and bisection. tau is computed from the six
## tunings of the reported version, each chosen and scored by the same functions.
source("checks/independent/recompute/two.R")
L <- "two_drugs/v6_large"; LM <- 0.05; sd_ <- function(v, ph) file.path(S, "two_drugs", v, "out", ph, "N100")
k <- choose(tune(sd_("v4", "tune"), "ewoc2v4", LM, "goal")); C <- read.csv(file.path(L, "out/cell_large.csv")); D <- read.csv(file.path(L, "out/d2_large.csv"))
nw <- function(g) score(load(file.path(L, "out/rep/N100"), "ewoc2v4", k$learn, g), "ewoc2v4", k$variant, k$c, "goal")
s <- nw("RC2"); f <- sapply(c("S0_2d", "S6_2d", "T10"), function(g) mean(nw(g)$sel)); stopifnot(nrow(s) == 5000, !anyDuplicated(s$seed))
fnd <- function(rn, ph, l, g) { for (v in c("v6", "v5", "v4", "v3")) { r <- load(sd_(v, ph), rn, l, g); if (!is.null(r)) return(r) }; stop("no files") }
dirt <- function(rn, r) { ph <- if (r == 0) "tune" else paste0("tune_r", r); for (v in c("v6", "v5", "v4", "v3")) if (length(Sys.glob(file.path(sd_(v, ph), paste0(rn, "_L1_C0_2d_c*.rds"))))) return(sd_(v, ph)) }
Y <- lapply(0:5, function(r) lapply(setNames(nm = c("ewoc2", "factorial", "factorial5")), function(rn) { q <- choose(tune(dirt(rn, r), rn, LM, "goal")); z <- score(fnd(rn, "rep", q$learn, "RC2"), rn, q$variant, q$c, "goal"); stopifnot(identical(z$seed, s$seed)); z$cor[z$goal] }))
y <- s$cor[s$goal]; n <- length(y)
pT <- function(t, df) { g <- integrate(function(u) exp(lgamma((df + 1) / 2) - lgamma(df / 2) - .5 * log(df * pi) - (df + 1) / 2 * log1p(u^2 / df)), 0, t, rel.tol = 1e-11)$value; .5 + g }
qT <- function(p, df) { a <- 0; b <- 50; for (i in 1:70) { m <- (a + b) / 2; if (pT(m, df) < p) a <- m else b <- m }; b }
out <- do.call(rbind, lapply(c("factorial", "factorial5", "ewoc2"), function(vs) { b <- Y[[1]][[vs]]; n10 <- sum(y & !b); n01 <- sum(!y & b); d <- (n10 - n01) / n; m <- sqrt(((n10 + n01) / n - d^2) / (n - 1))
  t2 <- if (vs == "ewoc2") NA else var(sapply(Y, function(q) mean(q$ewoc2) - mean(q[[vs]]))); s2 <- m^2 + t2; df <- s2^2 * 5 / t2^2; cr <- if (is.na(t2)) NA else qT(1 - .025 / 4, df)
  e <- D[D$version == "larger" & D$vs == if (vs == "ewoc2") "reported version (ewoc2)" else vs, ]
  data.frame(vs = vs, d = d, d_main = e$d, m = m, m_main = e$mcse, tau = sqrt(t2), tau_main = e$tau, df = df, df_main = e$df, lo = d - cr * sqrt(s2), lo_main = e$lo, hi = d + cr * sqrt(s2), hi_main = e$hi, lo0 = d - 2.4977054744 * m, lo0_main = e$lo_tau0) }))
options(width = 230); print(out, row.names = FALSE, digits = 5); write.csv(out, file.path(L, "out/check_large.csv"), row.names = FALSE)
cat(sprintf("setting L%d variant %d, c %.10f (main %.10f); correct %d of %d (main %.0f); false S0 S6 T10 %.4f %.4f %.4f (main %.4f %.4f %.4f); unsafe %.4f (main %.4f)\n", k$learn, k$variant, k$c, C$c, sum(y), n, C$primary * C$n_primary, f[1], f[2], f[3], C$false_S0, C$false_S6, C$false_T10, mean(s$share), C$unsafe_curves))
print(EX)
g <- function(a, b) max(abs(out[[a]] - out[[b]]), na.rm = TRUE)
cat(sprintf("CHECK_LARGE same setting=%s max|diff| c %.1e d %.1e mcse %.1e tau %.1e lower end %.1e upper end %.1e tau0 %.1e\n", k$learn == 1 && k$variant == 3, abs(k$c - C$c), g("d", "d_main"), g("m", "m_main"), g("tau", "tau_main"), g("lo", "lo_main"), g("hi", "hi_main"), g("lo0", "lo0_main")))
