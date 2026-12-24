## Origin: follows the published method of Jimenez JL, Tighiouart M (2022), J R Stat Soc C, doi 10.1111/rssc.12598, and the authors' code at
## https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics (no license stated there).
## Written anew for this study. See THIRD_PARTY_NOTICES.md.
## ewoc2_2d_v4.R -- V4 item T3: ewoc2 (Jimenez and Tighiouart) with a more accurate end-of-trial posterior.
## Sources designs/v3/ewoc2_2d_v3.R (not edited; it sources designs/base/ewoc2_v2.R and designs/base/ewoc2.R). The learning
## (next_dose) is the V3 code with the V3 computation. Only recommend changes when cfg$ewoc2_final_F = F is set:
## the final statistics are computed afresh with F times the V3 final computation:
##   efficacy posterior: 4 rounds of K = 5000 F importance draws (V3: 5000);
##   toxicity posterior: 20000 F fixed prior draws (V3 learning draws: 20000), adaptive fallback 10000 F draws when
##   the effective sample size is below 500 F (V3: 10000 / 500); the V3 draw seeds.
## F = 1 gives the V3 statistics exactly (checked in check_ewoc2_v4.R). T3 uses F = 16 (K = 80000).
source("designs/v3/ewoc2_2d_v3.R")
rule_A2_ewoc2_v4 <- rule_A2_ewoc2_v3
.ewoc2_rec_v3 <- rule_A2_ewoc2_v3$recommend
rule_A2_ewoc2_v4$recommend <- function(obs, state, cfg) {
  F <- cfg$ewoc2_final_F
  if (is.null(F)) return(.ewoc2_rec_v3(obs, state, cfg))
  sB <- state
  sB$opts$M_tox <- 20000 * F; sB$opts$ess_min <- 500 * F; sB$opts$M_adapt <- 10000 * F
  sB$tcache <- NULL
  cfB <- cfg; cfB$ewoc2_rec_K <- 5000 * F
  r <- .ewoc2_rec_v3(obs, sB, cfB)
  r$state <- state
  r
}
