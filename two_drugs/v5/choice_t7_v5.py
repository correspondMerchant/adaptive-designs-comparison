"""choice_t7_v5.py -- the choice for the design of Jimenez and Tighiouart (key ewoc2v4) with 200 patients: the version chosen by the
tuning over all seven learning settings (T4, two_drugs/v4/out/tuning_choice_t4.csv) in every cell; it equals the
T3c choice at T200_020 (paper, mean_cheapest), so the T200_020 row is the T3c row with the same reporting trials.
Checks that each T4 row agrees with out/t4_wins_v4.csv and that its learning setting has reporting trials (V5 T7 files
for the winners, V4 T3c files otherwise). Writes two_drugs/v5/out/tuning_choice_t7new.csv (columns as the V4
choice files). Usage: python3 two_drugs/v5/choice_t7_v5.py"""
import csv, os
V4 = "two_drugs/v4/out"
V5 = "two_drugs/v5/out"
t4 = list(csv.DictReader(open(os.path.join(V4, "tuning_choice_t4.csv"))))
wins = {r["cell_id"]: r for r in csv.DictReader(open(os.path.join(V4, "t4_wins_v4.csv")))}
t3 = {r["cell_id"]: r for r in csv.DictReader(open(os.path.join(V4, "tuning_choice_t3_rep.csv")))}
rows = []
for r in t4:
    w = wins[r["cell_id"]]
    assert r["setting"] == w["t4_setting"] and r["variant_name"] == w["t4_variant"], r["cell_id"]
    assert abs(float(r["c"]) - float(w["t4_c"])) < 1e-12, r["cell_id"]
    if w["other_setting_wins"] == "False":
        o = t3[r["cell_id"]]
        assert o["setting"] == r["setting"] and o["variant_name"] == r["variant_name"] and abs(float(o["c"]) - float(r["c"])) < 1e-12
    for g in ["RC2"] + ["S%d_2d" % k for k in range(7)] + ["T%d" % k for k in (7, 8, 9, 10)]:
        n = 10 if g == "RC2" else 4
        f5 = [os.path.join(V5, "rep", "N200", "ewoc2v4_L%s_%s_c%02d.rds" % (r["learn"], g, c)) for c in range(1, n + 1)]
        f4 = [os.path.join(V4, "rep", "N200", "ewoc2v4_L%s_%s_c%02d.rds" % (r["learn"], g, c)) for c in range(1, n + 1)]
        assert all(map(os.path.exists, f5)) or all(map(os.path.exists, f4)), "no reporting trials %s L%s %s" % (r["cell_id"], r["learn"], g)
    rows.append(r)
    print("%s: %s %s c %.4f (L%s; T3c choice %s %s c %.4f; other setting wins %s)" % (
        r["cell_id"], r["setting"], r["variant_name"], float(r["c"]), r["learn"], t3[r["cell_id"]]["setting"],
        t3[r["cell_id"]]["variant_name"], float(t3[r["cell_id"]]["c"]), w["other_setting_wins"]))
with open(os.path.join(V5, "tuning_choice_t7new.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(t4[0].keys())); wr.writeheader(); wr.writerows(rows)
print("CHOICE_T7 rows=%d" % len(rows))
