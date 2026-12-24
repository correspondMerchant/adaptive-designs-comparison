## Shared helpers of the two-drug table under (items 2, 4, 5). Sources lib_2d_v2_1.R and changes only:
##   - the rule files: adds engine/drugs/rules_factorial2d_v2_2.R (rule_A2_factorial_v22, the factorial with its tune grid);
##   - the rule map: factorial (3x3) and factorial5 (5x5) now use rule_A2_factorial_v22; cei and stagewise use their
##     extended tune grids in designs/base/cei_v2.R and designs/base/lago_v2.R (settings numbered as in those files);
##   - the output directory: out2d_v2_1/v2_2/ (calibration files and the rerun cells). ewoc2 keeps its V2.1 cells
##     (out2d_v2_1/cells/) and config.
## Engine, truths, scoring (score_2d) and seeds are those of V2.1.
source("engine/drugs/lib_2d_v2_1.R")
OUT2D_V21 <- OUT2D
OUT2D <- file.path(OUT2D_V21, "v2_2")
dir.create(file.path(OUT2D, "cells"), showWarnings = FALSE, recursive = TRUE)
RULE2D_FILES <- c(RULE2D_FILES, file.path(SETA_V2, "rules_factorial2d_v2_2.R"))
RULE2D_MAP$factorial <- list(obj = "rule_A2_factorial_v22", grid = 3)
RULE2D_MAP$factorial5 <- list(obj = "rule_A2_factorial_v22", grid = 5)
RULES_V22 <- c("factorial", "factorial5", "cei", "stagewise")   # recalibrated and rerun in V2.2
## config of a rule for the V2.2 table: <rule>_2d.json (V2.2 calibration; ewoc2 keeps its V2.1 file)
cell_file_2d <- function(key, sc) {
  if (key %in% RULES_V22) file.path(OUT2D, "cells", sprintf("%s_%s.rds", key, sc))
  else file.path(OUT2D_V21, "cells", sprintf("%s_%s.rds", key, sc))
}
