## table2_scenarios.R -- the true probabilities and the goals of the scenarios of Table 2 of the paper, from the truth functions
## of the simulation programs (needs jsonlite and LAGOtrials, a few seconds).
## Usage, from the repository root: Rscript analysis/table2_scenarios.R
## Writes output/table2_one_drug.csv, table2_two_drugs.csv, table2_centers.csv and prints them with the counts of the random curves.
dir.create("output", showWarnings = FALSE); options(width = 200)
show_table <- function(x, title, file) { cat("\n", title, "\n\n", sep = ""); print(x, row.names = FALSE, right = FALSE)
  write.csv(x, file.path("output", file), row.names = FALSE) }
f3 <- function(x) formatC(x, format = "f", digits = 3)
LV <- c(0.2, 0.4, 0.6, 0.8, 1.0)

source("one_drug/v3/truth_v3.R")
T1 <- do.call(rbind, lapply(0:8, function(k) { t <- get_truth_v2(paste0("S", k)); g <- truth_info(t, LV)$goal_i
  data.frame(scenario = k, placebo = f3(t$p_pl), t(setNames(f3(t$p_resp(LV)), paste0("dose_", LV))), goal = if (is.na(g)) "none" else paste("dose", LV[g]), check.names = FALSE) }))
show_table(T1, "One drug: true response probability at each dose", "table2_one_drug.csv")
n <- vapply(1:5000, function(k) { q <- truth_info(random_truth(BASE_RC3 + k + 9e6), LV); c(!is.na(q$goal_i), !is.na(q$goal_i) && q$n_in_window == 0) }, c(TRUE, TRUE))
cat(sprintf("Random curves: %d of 5000 have a goal dose, and %d of these have no correct dose\n", sum(n[1, ]), sum(n[2, ])))

source("two_drugs/v6/lib_2d_v6.R"); G <- as.matrix(expand.grid(drug1 = LV, drug2 = LV))
goal_pair <- function(t) { q <- truth_info(t, G); ok <- which(q$p >= 0.5 - 1e-9 & !q$unsafe)     # cheapest pair, then the order of selection of the paper
  if (length(ok)) ok[order(match(ok, pair_order6(G)))][1] else NA }
T2 <- do.call(rbind, lapply(c(paste0("S", 0:6, "_2d"), paste0("T", 7:10)), function(s) { t <- get_truth_2d_v3(s); g <- goal_pair(t)
  data.frame(scenario = as.integer(gsub("_2d|[ST]", "", s)), G, response = f3(t$p_resp(G[, 1], G[, 2])), toxicity = f3(t$p_tox(G[, 1], G[, 2])),
             goal = if (is.na(g)) "none" else sprintf("(%s, %s)", G[g, 1], G[g, 2])) }))
write.csv(T2, "output/table2_two_drugs.csv", row.names = FALSE)
cat("\nTwo drugs: goal pair of each scenario (all 25 true probabilities are in output/table2_two_drugs.csv)\n\n"); print(unique(T2[, c("scenario", "goal")]), row.names = FALSE, right = FALSE)
n <- sum(vapply(1:5000, function(k) !is.na(truth_info(random_truth2(BASE_RC3_2D + k + 9e6), G)$goal_i), TRUE))
cat(sprintf("Random surfaces: %d of 5000 have a goal pair\n", n))

cen <- new.env(); sys.source("engine/centers/truth_v2.R", cen); S <- cen$scenarios_B_v2(0.10, include_calibration = FALSE)
T3 <- do.call(rbind, lapply(names(S), function(s) { t <- S[[s]]; x <- t$opt; ok <- t$reachable
  data.frame(scenario = sub("BS", "", s), launch_days = if (ok) formatC(x[1], format = "f", digits = 2) else "none", visits = if (ok) formatC(x[2], format = "f", digits = 1) else "none") }))
show_table(T3, "Center trials: cheapest package that reaches the goal (intracluster correlation 0.10)", "table2_centers.csv")
