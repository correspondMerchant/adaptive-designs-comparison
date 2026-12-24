#!/usr/bin/env python3
"""mk_lists_v6.py -- job lists of the V6 two-drug runs and the estimate of core-hours, with the seconds per trial measured
by repro_2d_v6.R. Repetition r has seed offset 20e6 + 1e6 r as in V4 and V5 (r = 1, 2 exist for ewoc2v4 and the 3x3
factorial in V4 and for the 5x5 factorial in V5; they count). List order: short jobs; then by repetition, so that a stop
leaves the same number of complete repetitions for all designs."""
import csv
D = "two_drugs/v6/"
SEC = {("ewoc2v4", 200): 3.6, ("ewoc2", 100): 0.66, ("cei", 200): 0.71, ("cei", 100): 0.355, ("factorial", 100): .012,
       ("factorial", 200): .018, ("factorial5", 100): .012, ("factorial5", 200): .018, ("stagewise6", 100): .011, ("stagewise6", 200): .016}
NL = {"ewoc2v4": 2, "ewoc2": 2, "cei": 6, "factorial": 1, "factorial5": 1, "stagewise6": 8}


def tune(rule, N, r):
    ph = "tune" if r == 0 else "tune_r%d" % r
    off = 0 if r == 0 else 20000000 + 1000000 * r
    return [dict(phase=ph, rule=rule, learn=l, group=g, chunk=c, R=1000, R_chunk=500, N=N, off=off,
                 out="%sout/%s/N%d/%s_L%d_%s_c%02d.rds" % (D, ph, N, rule, l, g, c), est_s=round(500 * SEC[(rule, N)], 1))
            for g in ("TR2", "C0_2d", "C0s_2d") for l in range(1, NL[rule] + 1) for c in (1, 2)]


def write(name, rows):
    with open(D + "out/jobs_%s.csv" % name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    h = sum(x["est_s"] for x in rows) / 3600
    print("%-12s jobs %4d trials %7d core-hours %6.1f" % (name, len(rows), sum(x["R_chunk"] for x in rows), h))
    return h


short = tune("stagewise6", 100, 0) + tune("stagewise6", 200, 0)
for r in range(1, 6):
    for N in (100, 200):
        short += tune("stagewise6", N, r)
        for f in ("factorial", "factorial5"):
            if not (N == 200 and r <= 2):
                short += tune(f, N, r)
h = write("short", short)
tot, per = h, {}
long = []
for r in range(1, 6):
    for rule, N in (("ewoc2v4", 200), ("cei", 200), ("ewoc2", 100)):
        if rule == "ewoc2v4" and r <= 2:
            continue
        x = tune(rule, N, r); long += x
        per[(rule, N)] = per.get((rule, N), 0) + sum(y["est_s"] for y in x) / 3600
tot += write("long", long)
for k, v in per.items():
    print("   %s N%d: %.1f core-hours for the new repetitions" % (k[0], k[1], v))
print("possible reporting of cei settings 3, 5, 6 at N 200 (5000 surfaces each): %.1f" % (3 * 5000 * .71 / 3600)); tot += 3 * 5000 * .71 / 3600
print("total %.1f core-hours = %.1f h on 14 cores" % (tot, tot / 14))
