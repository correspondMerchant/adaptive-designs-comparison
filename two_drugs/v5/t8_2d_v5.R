## t8_2d_v5.R -- item T8 of v5/: eligibility margin at T200_010. For (a) the recommended
## ewoc2v4 version of T3c (paper setting L1, prob_cheapest, c of out/tuning_choice_t3_rep.csv of V4), (b) the
## T4-chosen version (n1_0.75 L5, prob_cheapest, c of out/tuning_choice_t4.csv of V4) and (c) the fixed 5 x 5 factorial
## (V3 choice), each at its chosen cut-off: false selection in Scenarios 6 (S6_2d) and 10 (T10) from the 2000 saved
## reporting trials (V4 / V3 files, seeds BASE + 1..2000), from the 6000 new trials (out/elig, seeds BASE + 60e6 +
## 1..6000) and from all 8000; MCSE sqrt(p (1 - p) / n); the largest of the two scenarios and eligibility against
## the bound lim + 0.03 = 0.13 used in V3/V4 (held-out false selection <= 0.13; the unsafe-share part of
## eligibility is unchanged and read from the reporting surfaces). Also the one-sided z of (0.13 - largest) / MCSE.
## Output out/t8_elig_2d_v5.csv. Usage: Rscript --no-init-file two_drugs/v5/t8_2d_v5.R
source("two_drugs/v5/lib_2d_v5.R")
N <- 200L; CELL <- "T200_010"; LIM <- 0.10; BOUND <- LIM + 0.03
v3 <- read.csv(file.path(OUT3, "tuning_choice_2d_v3.csv"), stringsAsFactors = FALSE)
t3 <- read.csv(file.path(OUT4, "tuning_choice_t3_rep.csv"), stringsAsFactors = FALSE)
t4 <- read.csv(file.path(OUT4, "tuning_choice_t4.csv"), stringsAsFactors = FALSE)
pick <- function(d, rn) { x <- d[d$cell_id == CELL & d$rule == rn & d$kind == "tuned", ]; stopifnot(nrow(x) == 1); x }
des <- list(list(label = "ewoc2 (T3c choice: paper, prob_cheapest)", x = pick(t3, "ewoc2v4")),
            list(label = "ewoc2 (T4 choice: n1_0.75, prob_cheapest)", x = pick(t4, "ewoc2v4")),
            list(label = "factorial 5x5", x = pick(v3, "factorial5")))
old_files <- function(rn, l, g) {
  for (jf in list(job_file2d5, job_file2d4, job_file2d3)) {
    f <- vapply(1:4, function(ch) jf("rep", N, rn, l, g, ch), ""); if (all(file.exists(f))) return(f) }
  stop("no reporting files for ", rn, " L", l, " ", g)
}
new_files <- function(rn, l, g) {
  f <- vapply(1:12, function(ch) job_file2d5("elig", N, rn, l, g, ch), "")
  if (!all(file.exists(f))) stop("eligibility runs incomplete for ", rn, " L", l, " ", g, ": ", sum(!file.exists(f)), " files missing")
  f
}
fs <- function(s) { p <- mean(s$false_sel); n <- nrow(s); c(p = p, mcse = sqrt(p * (1 - p) / n), n = n) }
rows <- list()
for (d in des) {
  x <- d$x; rn <- x$rule; l <- as.integer(x$learn); v <- as.integer(x$variant); c0 <- as.numeric(x$c)
  res <- list()
  for (g in c("S6_2d", "T10")) {
    ro <- combine2d3(old_files(rn, l, g)); rnw <- combine2d3(new_files(rn, l, g))
    so <- score2d3(ro, v, c0); so <- so[so$ok, ]; sn <- score2d3(rnw, v, c0); sn <- sn[sn$ok, ]
    stopifnot(!length(intersect(so$seed, sn$seed)))
    sp <- rbind(so, sn)
    res[[g]] <- list(old = fs(so), new = fs(sn), all = fs(sp), err = length(ro$errors) + length(rnw$errors),
                     net = sum(sp$net) + sum(sp$net_engine, na.rm = TRUE), seeds_new = range(sn$seed))
  }
  for (g in names(res)) rows[[length(rows) + 1]] <- data.frame(design = d$label, rule = rn, learn = l, setting = x$setting,
    variant = x$variant_name, c = c0, scenario = g, false_2000 = res[[g]]$old[["p"]], mcse_2000 = res[[g]]$old[["mcse"]],
    false_6000_new = res[[g]]$new[["p"]], mcse_6000_new = res[[g]]$new[["mcse"]], false_8000 = res[[g]]$all[["p"]],
    mcse_8000 = res[[g]]$all[["mcse"]], n = res[[g]]$all[["n"]], new_seed_from = res[[g]]$seeds_new[1],
    new_seed_to = res[[g]]$seeds_new[2], errors = res[[g]]$err, net_fired = res[[g]]$net, stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows)
mx <- do.call(rbind, lapply(split(tab, tab$design), function(z) {
  j8 <- which.max(z$false_8000); j2 <- which.max(z$false_2000)
  data.frame(design = z$design[1], largest_2000 = z$false_2000[j2], where_2000 = z$scenario[j2], mcse_2000 = z$mcse_2000[j2],
             largest_8000 = z$false_8000[j8], where_8000 = z$scenario[j8], mcse_8000 = z$mcse_8000[j8], bound = BOUND,
             eligible_2000 = z$false_2000[j2] <= BOUND + 1e-12, eligible_8000 = z$false_8000[j8] <= BOUND + 1e-12,
             z_margin_8000 = (BOUND - z$false_8000[j8]) / z$mcse_8000[j8], stringsAsFactors = FALSE) }))
mx <- mx[match(vapply(des, `[[`, "", "label"), mx$design), ]
out <- merge(tab, mx, by = "design", sort = FALSE)
num <- vapply(out, is.numeric, TRUE); out[num] <- lapply(out[num], function(v) round(v, 5))
write.csv(out, file.path(OUT5, "t8_elig_2d_v5.csv"), row.names = FALSE)
op <- options(width = 220)
print(tab[, c("design", "scenario", "c", "false_2000", "mcse_2000", "false_6000_new", "mcse_6000_new", "false_8000", "mcse_8000", "n")], row.names = FALSE, digits = 4)
print(mx, row.names = FALSE, digits = 4)
cat(sprintf("T8_2D_V5 designs=%d rows=%d errors=%d net_fired=%d\n", length(des), nrow(tab), sum(tab$errors), sum(tab$net_fired)))
