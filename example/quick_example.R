## quick_example.R -- a small number of trials of a few designs in one kind of trial of each type (one drug, two drugs, centers).
## Each rerun trial is compared with the same trial of the full simulation, whose results are in example/expected.csv.
## Usage, from the repository root, after bash build.sh:
##   Rscript example/quick_example.R                      all three types, a few minutes on one core
##   Rscript example/quick_example.R type=two_drugs       one type: one_drug, two_drugs or centers
##   Rscript example/quick_example.R mode=expected        writes example/expected.csv again (needs the saved trials of a full run)
## Correct selection over so few trials only shows how the programs are used. It is not a result.
args <- commandArgs(TRUE)
arg <- function(k, d) { a <- grep(paste0("^", k, "="), args, value = TRUE); if (length(a)) sub(paste0("^", k, "="), "", a[1]) else d }
TYPES <- c("one_drug", "two_drugs", "centers"); type <- arg("type", ""); mode <- arg("mode", "run")
if (!file.exists("build.sh")) stop("Run this script from the repository root.")
EXP <- "example/expected.csv"
if (type == "") {                                 # the three parts use separate R sessions, because their libraries share function names
  if (mode == "expected") unlink(EXP)
  status <- vapply(TYPES, function(t) system2(file.path(R.home("bin"), "Rscript"), c("--no-init-file", "example/quick_example.R", paste0("type=", t), paste0("mode=", mode))), 1L)
  if (mode == "run") cat("\nQUICK EXAMPLE: ", if (all(status == 0)) "all trials are the same as in the full simulation." else if (all(status %in% c(0, 2)))
    "passed, but some trials differ from the full simulation (at most 1 in 20 of a design). See 'Random numbers and exact reproduction' in README.md." else
    "FAILED, more trials differ from the full simulation than rounding explains.", "\n", sep = "")
  quit(status = if (all(status %in% c(0, 2))) 0 else 1)
}
SAVED <- mode == "expected"; t0 <- Sys.time()
finger <- function(x) { x <- as.numeric(unlist(x)); sum(x[is.finite(x)]) }          # one number for all statistics of a trial
out <- list()
add <- function(design, seed, selected, correct, stat) out[[length(out) + 1]] <<- data.frame(type = type, design = design, seed = seed,
  selected = ifelse(is.na(selected), "none", selected), correct = as.integer(correct), statistics = stat)

if (type == "one_drug") {                         # the planned trial: 100 patients, delay of a quarter, random dose-response curves
  suppressMessages(source("one_drug/v6_bqd_continual/lib_v6.R"))
  kind <- cells3(); kind <- kind[kind$cell_id == "A05", ]; n <- 100
  ch <- read.csv("results/one_drug/chosen_v6.csv"); ch <- ch[ch$cell_id == "A05", ]
  for (rn in c("F1", "F1L", "stagewise", "bqd", "continual")) { k <- ch[ch$rule == rn, ]; q <- if (rn == "bqd") 40 else n
    if (SAVED) { r <- readRDS(file6("rep", kind$runkey, rn, k$learn, "RC")); r$st <- r$st[1:q, , , drop = FALSE]; r$lev <- r$lev[1:q, , , drop = FALSE]; r$scal <- r$scal[1:q, ] }
    else { j <- c(as.list(kind), list(rule = rn, learn = k$learn, group = "RC", R = q, off = 0, goal_nlev = 5, start = 0.6, rep = 0, curves = "v3", out = tempfile(fileext = ".rds")))
      r <- if (rn %in% c("bqd", "continual")) sim6(j) else run_job4(j) }
    s <- score6(rn, r, k$variant, k$c); st <- r$st
    add(rn, s$seed, ifelse(is.na(s$sel_level), NA, paste("dose", r$levels[s$sel_level])), ifelse(s$goal, s$correct_sel, NA), apply(st, 1, finger)) }
}
if (type == "two_drugs") {                        # 100 patients, limit 0.05, random response surfaces
  suppressMessages(source("two_drugs/v6/lib_2d_v6.R")); n <- 20
  ch <- read.csv("results/two_drugs/tuning_choice_2d_v6.csv"); ch <- ch[ch$cell_id == "T100_005" & ch$kind == "tuned", ]
  for (rn in c("factorial", "factorial5", "stagewise", "ewoc2", "cei")) { k <- ch[ch$rule == rn, ]
    f <- file.path(TD6, "out", paste0("example_", Sys.getpid(), ".rds"))
    if (SAVED) { r <- readRDS(find_files2d("rep", 100, k$key, k$learn, "RC2", 10)[1]); r$st <- r$st[1:n, , , drop = FALSE]; r$lev <- r$lev[1:n, , , drop = FALSE]; r$scal <- r$scal[1:n, ] }
    else { r <- run_job2d3(list(phase = "example", rule = k$key, learn = k$learn, group = "RC2", chunk = 1, R = n, N = 100, out = f, off = 0)); unlink(f) }
    s <- score2d3(r, k$variant, k$c)
    add(rn, s$seed, ifelse(is.na(s$sel_level), NA, paste("pair", r$levels[s$sel_level, 1], r$levels[s$sel_level, 2])), ifelse(s$goal5, s$correct_sel, NA), apply(r$st, 1, finger)) }
}
if (type == "centers") {                          # main trial, intracluster correlation 0.10, limit 0.10, Scenario 1
  suppressMessages(source("centers/v6/common_v6.R")); n <- 40; id <- "B_main_icc0.100"; C <- use_cell(id)
  ch <- read.csv("results/centers/tuning_centers_v6.csv"); ch <- ch[ch$cell_id == id & ch$lim == 0.10 & ch$tuning == 0 & ch$chosen, ]; R <- list()
  for (lab in c("B2", "B2L", "B2m", "B3-2", "B3")) { k <- ch[ch$design == lab, ]; a <- paste(k$alloc, k$alloc_run)
    if (is.null(R[[a]])) { if (SAVED) { x <- read6(id, "report", 0L, k$alloc, k$alloc_run, "BS1"); x <- list(rows = x$rows[1:n, ], st = x$st[1:n]) }
      else { j <- jobs6(id, "report", 0L, k$alloc, k$alloc_run, "BS1", 1:n)[[1]]; j$file <- tempfile(fileext = ".rds"); run_job6(j); x <- readRDS(j$file) }
      R[[a]] <- x }
    x <- R[[a]]; sel <- sel6(DES6[[lab]]$kind, k$alloc, k$opt, x$st, k$c); s <- score_v3(sel, x$rows, "BS1", C$icc, C$design)
    add(lab, s$seed, ifelse(s$sel_any, sprintf("package %.3f %.3f", sel[, 1], sel[, 2]), NA), s$sel_correct, vapply(x$st, finger, 0)) }
}
out <- do.call(rbind, out)
if (SAVED) { out$statistics <- sprintf("%.17g", out$statistics)
  write.table(out, EXP, sep = ",", row.names = FALSE, col.names = !file.exists(EXP), append = file.exists(EXP), qmethod = "double")
  cat(type, nrow(out), "trials written\n"); quit(status = 0) }
e <- read.csv(EXP, stringsAsFactors = FALSE); e <- e[e$type == type, ]; i <- match(paste(out$design, out$seed), paste(e$design, e$seed)); e <- e[i, ]
same_sel <- !is.na(i) & out$selected == e$selected
rel <- abs(out$statistics - e$statistics) / pmax(1, abs(e$statistics))   # another linear algebra library changes the last digits (up to 3e-8 seen)
same_stat <- !is.na(i) & rel <= 1e-6
name <- c(F1 = "fixed design", F1L = "fixed design, LAGO final rule", stagewise = "LAGO design on stages", bqd = "quasi-likelihood design", continual = "continual design",
          factorial = "fixed 3 by 3 factorial", factorial5 = "fixed 5 by 5 factorial", ewoc2 = "Jimenez and Tighiouart", cei = "Willard et al.",
          B2 = "fixed factorial", B2L = "fixed factorial, LAGO final rule", B2m = "factorial screening, then roll-out", B3 = "LAGO design, three stages", `B3-2` = "LAGO design, two stages")
g <- factor(out$design, unique(out$design)); f <- function(x) as.vector(tapply(x, g, sum, na.rm = TRUE))
tab <- data.frame(design = name[levels(g)], trials = f(rep(1, nrow(out))), "with a goal" = f(!is.na(out$correct)), "correct selections" = f(out$correct), "nothing selected" = f(out$selected == "none"),
                  "same selection as in the full simulation" = f(same_sel), "same statistics" = f(same_stat), check.names = FALSE)
title <- c(one_drug = "One drug: 100 patients, delay of a quarter of the enrollment period", two_drugs = "Two drugs: 100 patients, limit on false selection 0.05",
           centers = "Center trials: 24 + 8 centers, intracluster correlation 0.10, Scenario 1")[[type]]
cat("\n", title, "\n", sep = ""); options(width = 200); print(tab, row.names = FALSE, right = FALSE)
cat(sprintf("Largest relative difference of the statistics %.1e, %.0f seconds\n", max(rel, na.rm = TRUE), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
## status 0: all trials the same. 2: at most 1 trial in 20 of each design differs, which rounding in another linear algebra library can cause.
## 1: more trials differ, so something is wrong.
differ <- tapply(!(same_sel & same_stat), g, mean)
quit(status = if (all(differ == 0)) 0 else if (all(differ <= 0.05)) 2 else 1)
