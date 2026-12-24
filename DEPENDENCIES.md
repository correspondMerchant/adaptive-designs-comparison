# Dependencies

The saved results were computed with these versions. The packages are called from the code. They are not part of this repository, and each has its own license.

## Needed for the quick start

| Software | Version | License | Used for |
|---|---|---|---|
| R | 4.5.3 | GPL-2 or GPL-3 | all simulations and analyses |
| C compiler (gcc) | 11.5.0 | GPL-3 | `build.sh`, which compiles four small C files |
| DoseFinding | 1.4-2 | GPL-3 | fixed designs of one drug (MCP-Mod) |
| Iso | 0.0-21 | GPL-2 or later | quasi-likelihood design (isotonic regression) |
| jsonlite | 2.0.0 | MIT | reading the fitted constants of the center trials |
| LAGOtrials | 1.2.0 | GPL-3 | birth volumes of the BetterBirth facilities (data set `BB_data`) |
| sandwich | 3.1-3 | GPL-2 or GPL-3 | center trials |
| clubSandwich | 0.7.0 | GPL-3 | center trials (robust variance) |
| ggplot2 | 4.0.4 | MIT | the three figures only |

DoseFinding installs mvtnorm (1.5-0, GPL-2) as its own dependency.

## Needed only for some steps

| Software | Version | License | Used for |
|---|---|---|---|
| Python 3 | 3.14 (standard library only) | PSF | job lists of the two-drug runs, `analysis/collect_results.py`, `checks/extract_reference_data.py` |
| digest | 0.6.39 | GPL-2 or later | optional file fingerprints |
| glmmTMB | 1.1.15.2 | AGPL-3 | `engine/centers/fit_truth.R` only, whose output is already in `engine/centers/truth_setB.json` |
| lme4 | 2.1-0 | GPL-2 or later | `engine/centers/fit_truth.R` only |

## Installation

```r
install.packages(c("DoseFinding", "Iso", "jsonlite", "LAGOtrials", "sandwich", "clubSandwich", "ggplot2"))
```

This installs the current versions. To install the versions of the tables, use `remotes::install_version()`, for example `remotes::install_version("DoseFinding", "1.4-2")`.
