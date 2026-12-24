## lib_large.R -- the V6 two-drug library (read only), with its output folder set to two_drugs/v6_large and smaller job files.
## Nothing else is changed: engine, truths, seeds, rules, settings, order of pairs and scoring are those of V6.
source("two_drugs/v6/lib_2d_v6.R")
TV6 <- TD6                                    # folder of the V6 two-drug run (read only)
TD6 <- "two_drugs/v6_large"
OUT6 <- file.path(TD6, "out")
CHUNK2D3 <- 100L                              # trials per job file (V3 to V6: 500); trial i keeps its seed
