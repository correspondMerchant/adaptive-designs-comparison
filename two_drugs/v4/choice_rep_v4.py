"""choice_rep_v4.py -- the chosen settings of the larger final computation (tuning_choice_t3.csv) that are reported: those with
200 patients. With 100 patients this computation is a sensitivity run (two_drugs/v6_large). Writes out/tuning_choice_t3_rep.csv.
Usage: python3 two_drugs/v4/choice_rep_v4.py"""
import csv
O = "two_drugs/v4/out/"
rows = list(csv.DictReader(open(O + "tuning_choice_t3.csv")))
keep = [r for r in rows if r["kind"] == "tuned" and r["N"] == "200"]
with open(O + "tuning_choice_t3_rep.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(keep)
print(len(keep), "settings")
