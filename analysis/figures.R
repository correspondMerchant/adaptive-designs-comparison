## figures.R -- Figures 1, 2 and 3 of the paper, from the files in results/ (needs ggplot2, a few seconds).
## Usage, from the repository root: Rscript analysis/figures.R
## Writes output/figure1.pdf, figure2.pdf and figure3.pdf and the plotted values as .csv files. Vertical bars are paired 95% Monte Carlo
## intervals of one tuning. They leave out the variation between tunings, so they do not show whether a design is better.
suppressMessages(library(ggplot2))
dir.create("output", showWarnings = FALSE)
save_figure <- function(g, name, width, height) ggsave(file.path("output", paste0(name, ".pdf")), g, width = width, height = height,
                                                       device = if (capabilities("cairo")) cairo_pdf else "pdf")
## negative axis values with a minus sign instead of a hyphen
minus_lab <- function(x) sub("^-", "\u2212", format(x, trim = TRUE, drop0trailing = FALSE))
num_lab <- function(x) minus_lab(formatC(x, format = "f", digits = max(0, -floor(log10(min(diff(sort(unique(x[is.finite(x)]))), na.rm = TRUE) + 1e-12)))))
oi <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#000000", "#999999")
th <- theme_bw(base_size = 11) + theme(legend.position = "bottom", legend.key.width = unit(1.6, "lines"),
        panel.grid.minor = element_blank(), strip.background = element_rect(fill = "gray92"),
        legend.title = element_blank(), legend.text = element_text(size = 9))

## ---------------------------------------------------------------- Figure 1: one drug
P <- read.csv(file.path("results/one_drug", "paired_v6_final.csv"))
S <- read.csv(file.path("results/one_drug", "summary_v6_final.csv"))
S <- S[S$column == "tuned", ]
cells <- unique(S[, c("cell_id", "N", "ratio")])
one_names <- c(F2 = "Fixed, one interim analysis", stagewise = "LAGO, stages of patients", threestage = "Three-stage",
               continual = "Continual", cobe = "Correlated Beta", bsa = "Stochastic approximation",
               bqd = "Quasi-likelihood", rarlisted = "Listed doses")
cc <- cells[cells$cell_id %in% sprintf("A%02d", 1:12), ]
d <- merge(P[P$versus == "fixed" & P$rule %in% names(one_names), ], cc[, c("cell_id", "N", "ratio")], by = "cell_id")
## check against summary: paired difference = rule primary - F1 primary
for (i in seq_len(nrow(d))) {
  a <- S$primary[S$cell_id == d$cell_id[i] & S$rule == d$rule[i]]; b <- S$primary[S$cell_id == d$cell_id[i] & S$rule == "F1"]
  stopifnot(abs((a - b) - d$d_primary[i]) < 1e-9)
}
d$design <- factor(one_names[d$rule], levels = one_names)
d$delay <- factor(d$ratio, levels = c(0, 0.25, 0.5),
                  labels = c("(a) Outcome known at once", "(b) Delay: 1/4 of enrollment", "(c) Delay: 1/2 of enrollment"))
d$Nf <- factor(d$N, levels = c(60, 100, 200, 300))
pd <- position_dodge(width = 0.85)
g1 <- ggplot(d, aes(Nf, d_primary, colour = design, shape = design, group = design)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, position = pd, linewidth = 0.4) +
  geom_point(position = pd, size = 1.9) +
  facet_wrap(~delay, nrow = 1) + scale_colour_manual(values = c("gray45", "#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "black", "#56B4E9")) +
  scale_shape_manual(values = c(15, 16, 17, 18, 0, 1, 2, 6)) +
  labs(x = "Number of patients", y = "Difference in correct selection\nfrom the fixed design") + th +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE))
g1 <- g1 + scale_y_continuous(labels = num_lab)
save_figure(g1 + theme(text = element_text(size = 12), legend.text = element_text(size = 10)) + guides(colour = guide_legend(nrow = 3, byrow = TRUE), shape = guide_legend(nrow = 3, byrow = TRUE)), "figure1", width = 7, height = 5.2)
stopifnot(nrow(d) == 90, !anyNA(d$design), !anyNA(d$Nf), !anyNA(d$delay))
write.csv(data.frame(kind = d$cell_id, N = d$N, delay = d$ratio, design = d$design, difference = d$d_primary, lo95 = d$lo95, hi95 = d$hi95),
          "output/figure1_values.csv", row.names = FALSE)

## ---------------------------------------------------------------- Figure 2: two drugs
pd <- position_dodge(width = 0.75)
P2 <- read.csv(file.path("results/two_drugs", "paired_2d_v6.csv"))
two_names <- c(factorial5 = "Fixed 5 by 5 factorial", stagewise = "LAGO, stages of patients",
               ewoc2 = "Jim\u00e9nez and Tighiouart", cei = "Willard et al.")
d2 <- P2[P2$kind == "tuned" & P2$vs == "fixed" & P2$measure == "primary" & P2$cell_id %in% c("T100_010", "T200_010") & P2$rule %in% names(two_names), ]
stopifnot(nrow(d2) == 8, all(d2$ref_rule == "factorial"), all(d2$n == 2046))
## check against the file of the verdicts: same difference and same paired standard error
D <- read.csv(file.path("results/two_drugs", "d2_2d_v6.csv")); D <- D[D$vs == "factorial", ]
for (i in seq_len(nrow(d2))) { r <- D[D$cell_id == d2$cell_id[i] & D$rule == d2$rule[i], ]; stopifnot(nrow(r) == 1, abs(r$d - d2$d[i]) < 1e-9, abs(r$mcse - d2$mcse[i]) < 1e-9) }
d2$lo95 <- d2$d - 1.96 * d2$mcse; d2$hi95 <- d2$d + 1.96 * d2$mcse
d2$design <- factor(two_names[d2$rule], levels = two_names)
d2$Nf <- factor(ifelse(d2$cell_id == "T100_010", 100, 200))
g2 <- ggplot(d2, aes(Nf, d, colour = design, shape = design, group = design)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, position = pd, linewidth = 0.4) +
  geom_point(position = pd, size = 2.4) +
  scale_colour_manual(values = oi[c(8, 2, 4, 6)]) + scale_shape_manual(values = c(0, 16, 17, 18)) +
  labs(x = "Number of patients", y = "Difference in correct selection\nfrom the fixed 3 by 3 factorial") + th +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_y_continuous(labels = num_lab)
save_figure(g2, "figure2", width = 4.5, height = 3.8)
write.csv(d2[order(d2$cell_id, d2$design), c("cell_id", "rule", "d", "mcse", "lo95", "hi95")], "output/figure2_values.csv", row.names = FALSE)

## ---------------------------------------------------------------- Figure 3: centers
pd <- position_dodge(width = 0.5)
P3 <- read.csv(file.path("results/centers", "paired_centers_v6.csv"), colClasses = c(lim = "character"))
cen_names <- c(B2m = "Factorial screening, then roll-out", `B3-2` = "LAGO, two stages", B3 = "LAGO, three stages")
six <- c("B_main_icc0.020", "B_main_icc0.100", "B_main_icc0.362", "B_large_icc0.020", "B_large_icc0.100", "B_large_icc0.362")
d3 <- P3[P3$cell_id %in% six & P3$scen == "RAND" & P3$lim == "0.10" & P3$ref == "B2" &
         P3$rule %in% names(cen_names) & P3$measure %in% c("sel_correct", "sel_short"), ]
d3$lo95 <- d3$diff - 1.96 * d3$mcse_paired; d3$hi95 <- d3$diff + 1.96 * d3$mcse_paired
d3$trial <- factor(ifelse(grepl("main", d3$cell_id), "24 + 8 centers", "48 + 16 centers"),
                   levels = c("24 + 8 centers", "48 + 16 centers"))
d3$icc <- factor(sub(".*icc", "", d3$cell_id), levels = c("0.020", "0.100", "0.362"), labels = c("0.02", "0.10", "0.36"))
d3$what <- factor(ifelse(d3$measure == "sel_correct", "Correct selection", "Shortfall"), levels = c("Correct selection", "Shortfall"))
stopifnot(nrow(d3) == 2 * 6 * 3)
R <- read.csv(file.path("results/centers", "verdicts_centers_v6.csv"), colClasses = c(lim = "character")); R <- R[R$lim == "0.10", ]
for (i in which(d3$measure == "sel_correct")) {
  r <- R[R$cell_id == d3$cell_id[i] & R$rule == d3$rule[i], ]; stopifnot(nrow(r) == 1, abs(r$d_B2 - d3$diff[i]) < 1e-9)
}
d3$design <- factor(cen_names[d3$rule], levels = cen_names)
d3$panel <- factor(paste0("(", letters[as.integer(interaction(d3$trial, d3$what, lex.order = FALSE))], ") ", d3$what, ", ", d3$trial))
g3 <- ggplot(d3, aes(icc, diff, colour = design, shape = design, group = design)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "gray40") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, position = pd, linewidth = 0.4) +
  geom_point(position = pd, size = 2.3) +
  facet_wrap(~panel, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = oi[c(8, 1, 2)]) + scale_shape_manual(values = c(0, 15, 16)) +
  labs(x = "Intracluster correlation", y = "Difference from the fixed factorial design\n(top: correct selection, bottom: shortfall)") + th +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE), shape = guide_legend(nrow = 1, byrow = TRUE)) +
  scale_y_continuous(labels = num_lab)
save_figure(g3, "figure3", width = 6.5, height = 5.2)
write.csv(d3[order(d3$measure, d3$cell_id, d3$rule), c("measure", "cell_id", "rule", "diff", "lo95", "hi95")], "output/figure3_values.csv", row.names = FALSE)
cat("Points drawn: Figure 1", nrow(d), " Figure 2", nrow(d2), " Figure 3", nrow(d3), "\n")
