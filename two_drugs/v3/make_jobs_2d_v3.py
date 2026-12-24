"""make_jobs_2d_v3.py -- writes the job lists of the two-drug V3 set.
Tuning (phase tune): every design x every learning setting x N {100, 200} x groups {C0_2d, C0s_2d, TR2} at 1000 trials,
in chunks of 500 trials. The limit cells (0.05, 0.20) use the same tuning runs as the 0.10 cells (only c differs).
Reporting (phase rep): written by make_jobs_2d_v3.py rep after tuning (needs out/tuning_choice_2d_v3.csv): for each
N, the distinct chosen learning settings over the three limits plus the V2.3 setting (mis-planned column), x groups
RC2 (5000 surfaces), S0_2d-S6_2d, T7-T10 (2000 each).
Estimated seconds per trial come from out/timing_2d_v3.csv (step 4) when it exists, else from built-in guesses.
Usage: python3 two_drugs/v3/make_jobs_2d_v3.py tune|rep"""
import csv, os, sys
TD = "two_drugs/v3"
OUT = os.path.join(TD, "out")
NLEARN = {"factorial": 1, "factorial5": 1, "stagewise": 8, "ewoc2": 2, "cei": 6}
V23LEARN = {"factorial": 1, "factorial5": 1, "stagewise": 8, "ewoc2": 2, "cei": 1}
GUESS = {"factorial": 0.02, "factorial5": 0.02, "stagewise": 0.02, "ewoc2": 1.0, "cei": 0.4}
CHUNK = 500

def ms_table():
    f = os.path.join(OUT, "timing_2d_v3.csv")
    t = {}
    if os.path.exists(f):
        for r in csv.DictReader(open(f)):
            t[(r["rule"], int(r["N"]))] = float(r["s_per_trial"])
    return t

def est(t, rule, N):
    return t.get((rule, N), GUESS[rule] * (N / 100.0) ** 1.3)

def jobfile(phase, N, rule, learn, g, chunk):
    return os.path.join(OUT, phase, "N%d" % N, "%s_L%d_%s_c%02d.rds" % (rule, learn, g, chunk))

def write(rows, name):
    f = os.path.join(OUT, name)
    os.makedirs(OUT, exist_ok=True)
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    tot = sum(r["est_s"] for r in rows) / 3600
    print("%s: %d jobs, %d trials, estimated %.1f core-hours" % (f, len(rows), sum(r["R_chunk"] for r in rows), tot))
    by = {}
    for r in rows:
        by[r["rule"]] = by.get(r["rule"], 0) + r["est_s"] / 3600
    print("  by design: " + ", ".join("%s %.1f" % (k, v) for k, v in sorted(by.items(), key=lambda x: -x[1])))

def jobs_for(phase, N, rule, learn, g, R, t):
    out = []
    for ch in range(1, (R + CHUNK - 1) // CHUNK + 1):
        rc = min(CHUNK, R - (ch - 1) * CHUNK)
        out.append(dict(phase=phase, rule=rule, learn=learn, group=g, chunk=ch, R=R, R_chunk=rc, N=N,
                        out=jobfile(phase, N, rule, learn, g, ch), est_s=round(rc * est(t, rule, N), 1)))
    return out

def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "tune"
    t = ms_table()
    rows = []
    if what == "tune":
        for N in (100, 200):
            for rule, nl in NLEARN.items():
                for learn in range(1, nl + 1):
                    for g in ("C0_2d", "C0s_2d", "TR2"):
                        rows += jobs_for("tune", N, rule, learn, g, 1000, t)
        write(rows, "jobs_tune.csv")
    else:
        ch = list(csv.DictReader(open(os.path.join(OUT, "tuning_choice_2d_v3.csv"))))
        need = set()
        for r in ch:
            need.add((int(r["N"]), r["rule"], int(r["learn"])))
        for N in (100, 200):
            for rule in NLEARN:
                need.add((N, rule, V23LEARN[rule]))
        groups = [("RC2", 5000)] + [("S%d_2d" % k, 2000) for k in range(7)] + [("T%d" % k, 2000) for k in (7, 8, 9, 10)]
        for (N, rule, learn) in sorted(need):
            for g, R in groups:
                rows += jobs_for("rep", N, rule, learn, g, R, t)
        write(rows, "jobs_rep.csv")

main()
