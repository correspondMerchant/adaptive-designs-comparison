# B2L_v4.R -- Set B (centers) V4 design B2L: fixed factorial allocation
# with the LAGO final rule.
# Allocation: exactly the fixed factorial B2 (rule_B_factorial, engine/centers/rules_fixed_v2.R): 3x3 factorial
#   spread, launch days {1, 3, 5} x visits {1, 20.5, 40}, random-order blocks of 9 continuing over the stages, the
#   same concurrent control centers and the same number of stages. init and next_packages are B2's own
#   functions, so with the same seed a B2L trial has exactly the data of the B2 trial.
# Final selection: exactly the LAGO design's recommend (rule_B_lago, designs/base/lago_v2.R): the same pooled
#   logistic model of the LAGO design (y ~ x1 + x2 + z on all observed centers, delivered levels, controls at 0, no
#   period term), the cheapest package on the greedy path whose one-sided Wald lower bound eta - qnorm(rec_conf) se
#   reaches logit(p_goal); variance model-based or CR2 by center (analysis variants, no rerun needed); rec_conf is the
#   final selection cut-off c, tuned as V3. The re-scoring statistics are those of the LAGO design (v3_stats_lago_for).
if (!exists("rule_B_factorial")) source("engine/centers/lib_v2_1.R")
if (!exists("v3_stats_lago_for")) source("designs/v4/setB_stats_v4.R")
rule_B_factorial_lago_v4 <- rule_B_factorial
rule_B_factorial_lago_v4$name <- "B2L_factorial_lago"
rule_B_factorial_lago_v4$defaults <- rule_B_lago$defaults
rule_B_factorial_lago_v4$recommend <- function(obs, state, cfg) {
  r <- rule_B_lago$recommend(obs, state, cfg)       # the LAGO final rule; it does not touch the B2 state
  list(x = r$x, state = state, info = r$info)
}
rule_B_factorial_lago_v4$v3_stats <- v3_stats_lago_for(rule_B_lago)
