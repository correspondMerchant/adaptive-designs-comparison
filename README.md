# Adaptive designs comparison

[![quick-example](https://github.com/correspondMerchant/adaptive-designs-comparison/actions/workflows/quick-example.yaml/badge.svg)](https://github.com/correspondMerchant/adaptive-designs-comparison/actions/workflows/quick-example.yaml)

This repository holds the simulation code and the final results for the paper "Recent adaptive designs that change the dose or the intervention during the trial: what they do and how they compare" by Ante Bing (manuscript in preparation).

The study compares recent adaptive designs with fixed designs in common simulated trials. There are 35 kinds of trial: 23 of one drug, six of two drugs and six of health centers. Every design was tuned anew in every kind of trial, and all designs ran with the same random numbers.

## Main result

An adaptive design was called better when it met common limits on false selection, safety and duration, and selected a correct dose, pair or package more often than every eligible fixed design, beyond simulation and tuning uncertainty.

- An adaptive design was better in 7 of the 35 kinds of trial: 2 of 23 with one drug, 3 of 6 with two drugs and 2 of 6 with centers.
- A fixed design is recommended in the other 28 kinds.
- With one drug, the two results did not hold at two other starting doses.

Two points matter for reading these results.

- Some decision rules were added after results had been seen. These are the second step of the recommendation, the interval that includes the variance between repeated tunings, the comparison with every eligible fixed design, the fixed design with the LAGO final rule, and the option of a stage term in the center trials.
- Ante Bing is an author of the LAGO design, so the comparison is not neutral for that design.

## Quick start

You need R (4.5.3 was used), a C compiler and seven R packages. `DEPENDENCIES.md` gives the exact versions.

```bash
git clone https://github.com/correspondMerchant/adaptive-designs-comparison.git
cd adaptive-designs-comparison
Rscript -e 'install.packages(c("DoseFinding", "Iso", "jsonlite", "LAGOtrials", "sandwich", "clubSandwich", "ggplot2"), repos = "https://cloud.r-project.org")'
bash build.sh
Rscript example/quick_example.R
```

Run every command from the repository root, because all paths in the code start there.

The quick example simulates 740 trials: five designs in one kind of trial of each type. It compares every trial with the same trial of the full simulation, which is saved in `example/expected.csv`. It took 36 seconds on one core of the machine used for the study. The example shows how the programs are used. It has too few trials to compare designs.

## Rebuild the tables and figures of the main text

These scripts read the saved files in `results/`, need no simulation and take seconds. They write to `output/`.

```bash
Rscript analysis/main_tables.R        # Tables 3, 4 and 5
Rscript analysis/figures.R            # Figures 1, 2 and 3
Rscript analysis/table2_scenarios.R   # goals and true probabilities of Table 2
```

| Item | Script | Result files |
|---|---|---|
| Table 1 (features of the designs) | none, it holds no simulation result | none |
| Table 2 (scenarios) | `analysis/table2_scenarios.R` | none, computed from the truth functions |
| Table 3 (one drug) | `analysis/main_tables.R` | `one_drug/summary_v6_final.csv`, `paired_v6_final.csv`, `verdict_design_final.csv` |
| Table 4 (two drugs) | `analysis/main_tables.R` | `two_drugs/cell_2d_v6.csv`, `d2_2d_v6.csv`, `rec_2d_v6.csv` |
| Table 4 (centers) | `analysis/main_tables.R` | `centers/verdicts_centers_v6.csv` |
| Table 5 (recommendation) | `analysis/main_tables.R` | the files of Tables 3 and 4 and `one_drug/verdict_kind_final.csv` |
| Figure 1 (one drug) | `analysis/figures.R` | `one_drug/paired_v6_final.csv`, `summary_v6_final.csv` |
| Figure 2 (two drugs) | `analysis/figures.R` | `two_drugs/paired_2d_v6.csv`, `d2_2d_v6.csv` |
| Figure 3 (centers) | `analysis/figures.R` | `centers/paired_centers_v6.csv`, `verdicts_centers_v6.csv` |

All result files are in `results/`.

A full run also writes a column `better_than_fixed` to some of its own files. It is an earlier and simpler comparison that the paper does not use, so it is not in `results/`.

## Supplement

The table names the script that computes each result and the file in `results/` that holds it.

| Supplement item | Script | Result file |
|---|---|---|
| Table S3 (checks against the designs' own papers) | see "Checks" below | printed by the scripts |
| Table S4 (chosen settings and cutoffs) | `one_drug/v6_main/s1_retune.R`, `one_drug/v6_bqd_continual/tune_v6.R`, `two_drugs/v6/choice0_v6.R`, `centers/v6/analyse_v6.R` | `one_drug/chosen_v6a.csv`, `one_drug/chosen_v6.csv`, `two_drugs/tuning_choice_2d_v6.csv`, `centers/tuning_centers_v6.csv` |
| Tables S5, S6, S7 (full results) | `one_drug/v6_main/s11_compat.R`, `analysis/supplement/mis.R`, `two_drugs/v6/summarize_2d_v6.R`, `two_drugs/v6/mis3_2d_v6.R`, `centers/v6/analyse_v6.R` | `one_drug/summary_v6_final.csv`, `one_drug/mis.csv`, `two_drugs/cell_2d_v6.csv`, `two_drugs/summary_mis3_2d_v6.csv`, `centers/verdicts_centers_v6.csv` |
| Tables S8, S40 (recommendation) | `one_drug/v6_main/s5_verdict.R`, `two_drugs/v6/d2_2d_v6.R`, `centers/v6/analyse_v6.R` | `one_drug/verdict_design_final.csv`, `one_drug/verdict_kind_final.csv`, `two_drugs/rec_2d_v6.csv`, `centers/verdicts_centers_v6.csv` |
| Tables S9, S11, S15, S16, S24, S32 | `analysis/supplement/rescore.R` | `one_drug/cat.csv`, `pair.csv`, `nulls.csv`, `win.csv`, `tendose.csv`, `scen.csv` |
| Tables S10, S12 | `one_drug/v6_main/s11_compat.R` | `one_drug/summary_v6_final.csv`, `paired_v6_final.csv` |
| Table S13 (LAGO design with one stage) | `one_drug/v6_main/s7_onestage.R` | `one_drug/onestage_v6.csv` |
| Table S14 (stochastic approximation, LAGO final rule) | `one_drug/v6_bqd_continual/summarize_v6.R` | `one_drug/summary_sens.csv`, `paired_sens.csv` |
| Tables S17, S18 (other starting doses) | `one_drug/v4/summarize_v4.R`, `one_drug/v6_main/s6_start.R` | `one_drug/o6_paired.csv`, `one_drug/start_v6*.csv` |
| Table S19 (second set of random curves) | `analysis/supplement/alt.R` | `one_drug/alt.csv` |
| Tables S20, S21, S22, S23 (repeated tunings) | `analysis/supplement/rescore.R`, `one_drug/v6_main/s11_compat.R` | `one_drug/reps.csv`, `one_drug/widened_v6_final.csv` |
| Tables S25, S26, S27 (centers, final rule and matched effects) | `centers/v6/analyse_v6.R` | `centers/paired_centers_v6.csv`, `verdicts_centers_v6.csv` |
| Table S28 (centers, repeated tunings) | `centers/v6/analyse_v6.R` | `centers/reps_centers_v6.csv` |
| Tables S29, S30, S31 | `centers/v6/analyse_v6.R` | `centers/c1_rec_v6.csv`, `c1_test_BS0_v6.csv`, `c1_paired_v6.csv` |
| Table S33 | `two_drugs/v6/summarize_2d_v6.R` | `two_drugs/summary_2d_v6.csv` |
| Table S34 | `centers/v6/analyse_v6.R` | `centers/summary_centers_v6.csv`, `scenario5_centers_v6.csv` |
| Tables S35, S36 | `two_drugs/v5/summarize_2d_v5.R`, `two_drugs/v5/t8_2d_v5.R` | `two_drugs/*_t7new.csv`, `t8_elig_2d_v5.csv` |
| Tables S37, S38 | `two_drugs/v6/d2_2d_v6.R` | `two_drugs/tunings_2d_v6.csv`, `d2_2d_v6.csv` |
| Table S39 (without the minimum of three patients) | `two_drugs/v6/nomin_2d_v6.R` | `two_drugs/*_nomin.csv` |
| Larger final computation with 100 patients (Section S9.17) | `two_drugs/v6_large/analyse_large.R` | `two_drugs/*_large.csv` |

## Folders

| Folder | Content |
|---|---|
| `designs/` | the decision rules of the designs, for all types of trial |
| `engine/drugs/`, `engine/centers/` | the programs that simulate a single trial, and the true curves, surfaces and center models |
| `one_drug/`, `two_drugs/`, `centers/` | job lists, runs, tuning and summaries of the three types of trial |
| `misplanned/` | runs with the constants of the planned trial used in other kinds of trial |
| `checks/` | independent recomputations, and the reference data for the checks against the papers |
| `full_run/` | one script for each type of trial that runs everything in the right order |
| `analysis/` | tables and figures of the main text, and `supplement/` for further analyses |
| `example/` | the quick example and its expected output |
| `results/` | the final result files |

The study was run in steps, and later steps read the trials and use the functions of earlier ones. The folder names therefore keep a version number, and the rules in `designs/` do too. The final results are those of version 6.

| Name | Content |
|---|---|
| `base` (in `designs/`) | first version of each rule, on which the later versions build |
| `v3` | the first complete run: tuning and reporting trials of the published designs |
| `v4` | the fixed designs with the LAGO final rule, other starting doses, a second set of random curves, repeated tunings |
| `v5` | more repeated tunings, all seven learning settings of the design of Jimenez and Tighiouart |
| `v6`, `v6_main`, `v6_bqd_continual` | the final runs and the final results |
| `v6_large` | sensitivity run with a larger final computation |

The code uses short names.

| Name | Meaning |
|---|---|
| `F1`, `F2`, `F1L` | one drug: fixed design, fixed design with one interim analysis, fixed design with the LAGO final rule |
| `stagewise` | the LAGO design on stages of patients (one or two drugs) |
| `threestage`, `continual`, `cobe`, `bsa`, `bqd`, `rarlisted` | three-stage, continual, correlated Beta, stochastic approximation and quasi-likelihood designs, and randomization among listed doses |
| `factorial`, `factorial5` | two drugs: fixed 3 by 3 and 5 by 5 factorials |
| `ewoc2`, `ewoc2v4` | design of Jimenez and Tighiouart, and the same design with the larger final computation |
| `cei` | design of Willard et al. |
| `B2`, `B2L`, `B2m` | centers: fixed factorial, the same with the LAGO final rule, factorial screening and then roll-out |
| `B3`, `B3-2` | LAGO design for centers with three and two stages |
| `B1`, `B5`, `B5s` | fixed package, randomization among listed packages, the same with a second list |
| `A01` to `A23` | the 23 kinds of trial of one drug |
| `T100_005`, `T200_010`, ... | the kinds of trial of two drugs: number of patients and limit on false selection |
| `B_main_icc0.100`, ... | the kinds of center trial: size and intracluster correlation (`m` at the end: matched effects) |

## Rerun the full simulations

```bash
bash build.sh
bash full_run/one_drug.sh 8      # the number is the number of cores
bash full_run/two_drugs.sh 8
bash full_run/centers.sh 8
python3 analysis/collect_results.py . results
```

Every step skips trials that are already saved, so the same command continues a run that was stopped. The saved trials need about 18 GB of disk space. The computing time below was recorded in the original runs.

| Part | Core-hours |
|---|---|
| One drug: `v3` 102.1, `misplanned` 16.4, `v4` 20.7, `v5` 1.9, `v6_bqd_continual` 11.7, `v6_main` 17.8 | 170.6 |
| Two drugs: `v3` about 85 (estimate), `v4` 100.5, `v5` 77.8, `v6` 62.5, `v6_large` 20.9 | about 347 |
| Centers: `v3` at most 19.5, `v4` 9.2, `v6` 17.9 | at most 46.6 |

The whole study therefore takes about 560 core-hours. These numbers leave out the summary scripts and some small additional runs.

The scripts in `full_run/` were tested with the saved trials of the study: from these trials alone they rebuild every file in `results/` with identical values. The simulation of all trials was not repeated with this repository. Samples of trials were, as the next section describes.

## Random numbers and exact reproduction

Each trial has its own seed, so a trial gives the same result alone or in a long run and with any number of cores. All seeds are fixed offsets from the base 20261206.

| Use | One drug and two drugs | Centers |
|---|---|---|
| numbered scenarios, trial r | base + r | base + r |
| tuning scenarios without a goal | base + 3,000,000 + r | base + 900,000 + r |
| trials on tuning curves | base + 7,500,000 + k | base + 8,000,000 + k |
| trials on reporting curves | base + 5,000,000 + k | base + 9,000,000 + k |

Repeated tunings add a further offset, which is set in `one_drug/v6_main/lib_v6a.R`, `two_drugs/v6/mk_lists_v6.py` and `centers/v4/common_v4.R` (function `set_rep_v4`).

The code of this repository was compared with the saved trials of the study by running trials again on the same machine (x86-64, Linux, R 4.5.3).

| Type | Trials run again | Trials that differ | Script |
|---|---|---|---|
| One drug | 840 (14 cases) | 0 | `one_drug/v6_main/s0_repro.R` |
| Two drugs | 460 (23 cases) | 0 | `two_drugs/v6/repro_2d_v6.R` |
| Two drugs, larger final computation | 220 (11 cases) | 0 | `two_drugs/v6_large/repro_large.R` |
| Centers | 2,080 | 0 | `centers/v6/run_v6.R repro 1` |

These scripts need the saved trials of a full run. For two drugs, the statistics, the doses and the seeds of each trial are compared. The stored label of the goal pair differs from that of the earlier trials in some scenarios, because the order of pairs with equal total dose was changed before the final runs.

On another computer, single trials can differ, because the linear algebra library that R uses rounds differently. The 740 trials of the quick example were also run with the reference BLAS in place of OpenBLAS, which the study used. 739 trials gave the same selection, and their statistics agreed to a relative difference below 1e-6. One of the 20 trials of the design of Willard et al. gave patients other doses and ended with another selection, because a rounding difference changed one of its adaptive decisions. A full run with another library can therefore differ slightly from the saved results. The quick example reports every trial that differs, and it fails when more than 1 in 20 trials of a design differ.

## Checks

`checks/independent/` and the scripts named `second_route` and `s8_second.R` compute final results again by other code.

The scripts below run published designs in the setting of their own papers (Table S3).

| Design | Script |
|---|---|
| LAGO | `designs/base/accept_lago.R` |
| Three-stage and continual | `designs/base/accept_continual.R` (first run `checks/extract_reference_data.py`) |
| Correlated Beta | `designs/base/accept_cobe.R` (first run `checks/extract_reference_data.py`) |
| Stochastic approximation | `designs/base/accept_bsa.R` |
| Randomization among listed doses | `designs/base/accept_rarlisted.R` |
| Jimenez and Tighiouart | `two_drugs/v4/check_ewoc2_paper_v4.R 1000 3 1 0` |
| Willard et al. | `designs/base/accept_cei.R`, and with 2000 prior draws `designs/base/accept_cei.R 300 2000` |
| Fixed design against DoseFinding | `checks/fixed_design_dosefinding.R` |

## What is not here

- **Saved trials.** They take 18 GB. `full_run/` makes them again.
- **The check of the quasi-likelihood design** (two rows of Table S3). It runs the authors' own code, which states no license. The code is at https://github.com/FTBIOS666/Bayesian-quasi-likelihood-dose-ranging-design.
- **The check of the batch Bayesian optimization design** (four rows of Table S3). This design was not compared in the study, and its check runs the authors' own code, which is at https://github.com/ankaplan02/BBOptNeuro.
- **A few single numbers in the text of the supplement.** They come from small side calculations: the LAGO design with two stages in two kinds of trial with paused enrollment, the counts of trials that the design of Willard et al. stopped for toxicity, the alternation of the two drugs in the first stage of the design of Jimenez and Tighiouart, the share of trials in which the goal dose was closed, and additional settings of the checks of the LAGO and stochastic approximation designs in Section S5.

None of these is needed for the tables and figures of the main text.

The BetterBirth data are not copied here. The code reads the birth volumes of the facilities from the public R package LAGOtrials.

## How to cite

The paper is a manuscript in preparation. Until it appears, please cite this repository with the entry in `CITATION.cff`. Please also cite the original papers of the designs that you use. `THIRD_PARTY_NOTICES.md` names those whose code was translated or followed.

## License

This repository is under the MIT License (see `LICENSE`). Files that are translated from other projects keep the notices of those projects, which are in `THIRD_PARTY_NOTICES.md`.

## Contact

Please open an issue on GitHub for questions or errors.
