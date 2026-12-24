## lib_bsaL.R -- stochastic approximation with the LAGO final rule (sensitivity only): learning, stopping and safety of
## the bsa rule unchanged (both learning settings); the final selection is the recommend of the LAGO design (two-parameter
## logistic model on all observed patients, lowest open eligible dose whose Wald lower bound reaches logit 0.50). A trial
## stopped by the bsa rule selects nothing, as in the bsa rule and in the independent recomputation (checks/independent/one_others/run_decomp.R).
SPEC3$bsaL <- list(learn = SPEC3$bsa$learn, variants = "wald", c_name = "rec_conf", c_range = c(0.2, 0.9999))
.load0 <- load_rule3
load_rule3 <- function(rn) {
  if (rn != "bsaL") return(.load0(rn))
  b <- .load0("bsa"); q <- .load0("stagewise"); le <- q$make(modifyList(q$defaults, list(n_stages = 2, spread = 0, use_placebo = TRUE)))
  b$recommend <- function(obs, state, cfg) {
    if (isTRUE(state$stopped)) return(list(dose = NA_real_, state = state, v3stat = matrix(NA_real_, 2L, length(cfg$levels))))
    cf <- cfg; cf$tune <- NULL; le$recommend(obs, state, cf) }
  b
}
.sel0 <- select3; .thr0 <- thr3
select3 <- function(rn, st, v, c) .sel0(if (rn == "bsaL") "stagewise" else rn, st, v, c)
thr3 <- function(rn, st, v) .thr0(if (rn == "bsaL") "stagewise" else rn, st, v)
