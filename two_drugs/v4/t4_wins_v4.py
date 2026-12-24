"""t4_wins_v4.py -- V4 item T4: does any other learning setting of ewoc2 win at T200? Compares, per limit, the T4
choice over all seven V2.3 learning settings (out/tuning_choice_t4.csv; tuning analysis over learns 1-7) with the T3
choice over the two V3 settings paper and n1_0.25 (out/tuning_choice_t3.csv), on the 1000 tuning surfaces (TR2) at c
from the same bisection. A setting wins when the T4 choice is a setting other than the T3 one (higher tuning-surface
correct selection with both limits met). Also lists every setting's best variant per limit from out/tuning_all_t4.csv.
Writes out/t4_wins_v4.csv (one row per limit) and out/tuning_choice_t4_win.csv (the winning rows, for reporting).
Usage: python3 two_drugs/v4/t4_wins_v4.py"""
import csv, os
OUT = "two_drugs/v4/out"
t3 = [r for r in csv.DictReader(open(os.path.join(OUT, "tuning_choice_t3.csv"))) if r["N"] == "200"]
t4 = list(csv.DictReader(open(os.path.join(OUT, "tuning_choice_t4.csv"))))
al = list(csv.DictReader(open(os.path.join(OUT, "tuning_all_t4.csv"))))
rows, win = [], []
for a in t4:
    b = [r for r in t3 if abs(float(r["lim"]) - float(a["lim"])) < 1e-9][0]
    w = a["learn"] != b["learn"] or a["variant"] != b["variant"]
    d = float(a["correct_TR"]) - float(b["correct_TR"])
    best = {}
    for r in al:
        if abs(float(r["lim"]) - float(a["lim"])) < 1e-9 and r["meets_F"] == "TRUE" and r["meets_U"] == "TRUE":
            if r["setting"] not in best or float(r["correct_TR"]) > float(best[r["setting"]]["correct_TR"]):
                best[r["setting"]] = r
    per = "; ".join("%s %s %.3f" % (s, best[s]["variant_name"], float(best[s]["correct_TR"]))
                    for s in sorted(best, key=lambda s: -float(best[s]["correct_TR"])))
    rows.append(dict(cell_id=a["cell_id"], lim=a["lim"], t3_setting=b["setting"], t3_variant=b["variant_name"],
                     t3_correct_TR=b["correct_TR"], t4_setting=a["setting"], t4_variant=a["variant_name"], t4_c=a["c"],
                     t4_correct_TR=a["correct_TR"], diff_TR=round(d, 4), mcse_TR=a["correct_TR_mcse"],
                     other_setting_wins=w, status=a["status"], best_per_setting=per))
    if w:
        win.append(a)
with open(os.path.join(OUT, "t4_wins_v4.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
with open(os.path.join(OUT, "tuning_choice_t4_win.csv"), "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(t4[0].keys())); wr.writeheader(); wr.writerows(win)
for r in rows:
    print("%s T3 %s/%s %.3f | T4 %s/%s %.3f | diff %+.3f wins=%s" % (r["cell_id"], r["t3_setting"], r["t3_variant"],
          float(r["t3_correct_TR"]), r["t4_setting"], r["t4_variant"], float(r["t4_correct_TR"]), r["diff_TR"],
          r["other_setting_wins"]))
    print("   by setting: " + r["best_per_setting"])
print("T4_WINS cells=%d wins=%d" % (len(rows), len(win)))
