"""collect_results.py -- copies the final result files of a full run into results/.
Usage, from the repository root after the scripts in full_run/: python3 analysis/collect_results.py [run folder] [results folder]
One column is left out: better_than_fixed, an earlier and simpler comparison that the paper does not use. Whether a design is better
is in the columns better, final and recommended of the files named verdict_*, d2_2d_v6.csv, rec_2d_v6.csv and verdicts_centers_v6.csv."""
import csv, os, sys
RUN = sys.argv[1] if len(sys.argv) > 1 else "."
OUT = sys.argv[2] if len(sys.argv) > 2 else "results"
A, B, T, C, S = "one_drug/v6_main/out/", "one_drug/v6_bqd_continual/out/", "two_drugs/v6/out/", "centers/v6/", "analysis/supplement/out/"
FILES = {
    "one_drug": [A + f for f in ("summary_v6_final.csv", "paired_v6_final.csv", "verdict_design_final.csv", "verdict_kind_final.csv",
                                 "verdict_long_final.csv", "widened_v6_final.csv", "chosen_v6a.csv", "onestage_v6.csv", "fragile_v6.csv", "start_v6.csv",
                                 "start_v6_start_continual.csv", "start_v6_start_continualA12.csv", "start_v6_start_otherA12.csv",
                                 "start_v6_start_otherA23.csv")]
    + [B + f for f in ("tune/chosen_v6.csv", "summary_sens.csv", "paired_sens.csv")] + ["one_drug/v4/out/o6/o6_paired.csv"]
    + [S + f for f in ("cat.csv", "scen.csv", "pair.csv", "win.csv", "nulls.csv", "tendose.csv", "reps.csv", "mis.csv", "mis_paired.csv", "mis_tune.csv",
                       "mis_scen.csv", "alt.csv", "alt_rule.csv", "match.csv", "bqd_safe.csv")],
    "two_drugs": [T + f for f in ("cell_2d_v6.csv", "d2_2d_v6.csv", "rec_2d_v6.csv", "paired_2d_v6.csv", "tunings_2d_v6.csv", "tuning_choice_2d_v6.csv",
                                  "summary_2d_v6.csv", "summary_mis3_2d_v6.csv", "paired_mis3_2d_v6.csv", "t2_paired_2d_v6.csv", "cell_2d_v6_nomin.csv",
                                  "d2_2d_v6_nomin.csv", "rec_2d_v6_nomin.csv")]
    + ["two_drugs/v5/out/" + f for f in ("cell_2d_v5_t7new.csv", "paired_2d_v5_t7new.csv", "tuning_choice_t7new.csv", "t8_elig_2d_v5.csv")]
    + ["two_drugs/v6_large/out/" + f for f in ("cell_large.csv", "d2_large.csv", "scenarios_large.csv")],
    "centers": [C + f for f in ("verdicts_centers_v6.csv", "paired_centers_v6.csv", "summary_centers_v6.csv", "rec_inputs_centers_v6.csv",
                                "tuning_centers_v6.csv", "reps_centers_v6.csv", "scenario5_centers_v6.csv", "shares_centers_v6.csv", "c1_paired_v6.csv",
                                "c1_categories_v6.csv", "c1_test_BS0_v6.csv", "c1_mcse_max_v6.csv", "c1_rec_v6.csv")]}
DROP = {"better_than_fixed"}
SORTED = {"chosen_v6.csv"}            # its row order depends on the order in which the designs were tuned
n = 0
for d, fs in FILES.items():
    os.makedirs(os.path.join(OUT, d), exist_ok=True)
    for f in fs:
        with open(os.path.join(RUN, f), encoding="utf-8", newline="") as h:
            q = list(csv.reader(h))
        if os.path.basename(f) in SORTED:
            q[1:] = sorted(q[1:])
        keep = [i for i, k in enumerate(q[0]) if k not in DROP]
        with open(os.path.join(OUT, d, os.path.basename(f)), "w", encoding="utf-8", newline="") as h:
            csv.writer(h, lineterminator="\n").writerows([[r[i] for i in keep] for r in q]); n += 1
print(n, "files written to", OUT)
