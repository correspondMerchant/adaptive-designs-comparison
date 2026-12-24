#!/usr/bin/env python3
"""mk_lists2_v6.py -- reporting jobs of V6 (V3 reporting seeds). rep_lago: LAGO in the corrected order, the 5000 surfaces
for its 8 settings and every numbered scenario for settings 5, 7, 8. nomin: the settings that the tuning without the
minimum of three patients chose and that had no reporting trials (surfaces, Scenarios 6 and 10): cei rho1 (3) at N 100,
gamma 0.7 and 0.9 (5, 6) at N 200, and ewoc2v4 n1 0.25 (2) at N 200, whose surfaces were run in V5."""
import csv
D = "two_drugs/v6/"
SC = ["S%d_2d" % k for k in range(7)] + ["T7", "T8", "T9", "T10"]


def rep(rule, N, l, groups, sec):
    out = []
    for g in groups:
        R = 5000 if g == "RC2" else 2000
        for c in range(1, R // 500 + 1):
            out.append(dict(phase="rep", rule=rule, learn=l, group=g, chunk=c, R=R, R_chunk=500, N=N, off=0,
                            out="%sout/rep/N%d/%s_L%d_%s_c%02d.rds" % (D, N, rule, l, g, c), est_s=round(500 * sec, 1)))
    return out


def write(name, rows):
    with open(D + "out/jobs_%s.csv" % name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("%-10s jobs %d trials %d core-hours %.1f" % (name, len(rows), 500 * len(rows), sum(x["est_s"] for x in rows) / 3600))


a = []
for N, s in ((100, .011), (200, .016)):
    for l in range(1, 9):
        a += rep("stagewise6", N, l, ["RC2"] + (SC if l in (5, 7, 8) else []), s)
write("rep_lago", a)
H = ["RC2", "S6_2d", "T10"]
write("nomin", rep("cei", 200, 5, H, .71) + rep("cei", 200, 6, H, .71) + rep("cei", 100, 3, H, .355) + rep("ewoc2v4", 200, 2, H[1:], 3.6))
