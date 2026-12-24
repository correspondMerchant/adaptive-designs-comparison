## F1L_v4.R -- fixed allocation with the LAGO final rule ("F1L").
## Allocation: exactly the fixed design F1 of designs/v3/F1F2_v3.R (one decision call, n_stages = 1; blocks
##   of the levels, the first block in increasing order, later blocks in random order; placebo every 5th patient by
##   the trial engine; the trial engine's shared safety rule; own_safety = FALSE). F1's next_dose is used unchanged, so with
##   the same trial seed F1 and F1L give every patient the same level and the same outcome.
## Final selection: exactly the recommend of the LAGO design on stages of patients (rule_A_stagewise of
##   designs/v3/stagewise1d_v3.R, unchanged): the two-parameter logistic model logit p = b0 + b1 d fitted to
##   all observed patients (placebo patients at d = 0, use_placebo = TRUE as in that design's default; Haldane
##   fallback as there), and the selected level is the lowest open ELIGIBLE level (>= 3 observed rule patients) whose
##   one-sided Wald lower bound eta_hat - qnorm(rec_conf) se reaches logit 0.50. It returns v3stat = rbind(eta_hat,
##   se) at the candidate levels, so the final selection is re-scored at any rec_conf as for stagewise.
## The cut-off rec_conf is tuned by the V3 rule (lib_v4.R treats F1L as stagewise for re-scoring).
## Neither V3 file is changed; both are sourced from designs/v3/ (read only).
.f1l_dir <- "designs/v3"
source(file.path(.f1l_dir, "F1F2_v3.R"))
source(file.path(.f1l_dir, "stagewise1d_v3.R"))

F1L_DEFAULTS <- list(n_stages = 1, spread = 0, rec_conf = 0.5, use_placebo = TRUE)
.f1l_lago <- make_rule_A_stagewise_v2(F1L_DEFAULTS)

rule_A_F1L <- list(
  name = "F1L", when = "stage", n_stages = 1, own_safety = FALSE,
  tune_grid = list(F1L_DEFAULTS), defaults = F1L_DEFAULTS,
  init = rule_A_F1$init,
  next_dose = rule_A_F1$next_dose,
  recommend = .f1l_lago$recommend
)
