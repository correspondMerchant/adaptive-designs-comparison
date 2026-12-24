"""make_jobs_2d_v4.py -- job lists of the two-drug V4 set (copy of two_drugs/v3/make_jobs_2d_v3.py, edited).
Every job writes under two_drugs/v4/out/<phase>/N<N>/<rule>_L<l>_<group>_cNN.rds (run by run_jobs_2d_v4.R).
  tune: python3 make_jobs_2d_v4.py tune <name> rules=stagewise4:8,ewoc2f4:2 [Ns=100,200] [off=0] [phase=tune]
        every design x learning setting (1..n, or a list a-b-c) x N x groups {C0_2d, C0s_2d, TR2} at 1000 trials.
        off = seed offset of the tuning replication (T6: 20e6 + 1e6 r); phase = output folder (tune, tune_r1, ...).
  rep:  python3 make_jobs_2d_v4.py rep <name> choice=out/<choice>.csv [rules=a,b]
        for each N, the distinct chosen (rule, learning setting) of the choice file, x groups RC2 (5000 surfaces),
        S0_2d-S6_2d, T7-T10 (2000 each).
The list is written to out/jobs_<name>.csv. Seconds per trial: V3 timing (two_drugs/v3/out/timing_2d_v3.csv),
ewoc2 at computation f scaled by sec=<rule>:<s per trial at N 100>.
"""
import csv, os, sys
TD = "two_drugs/v4"
TD3 = "two_drugs/v3"
OUT = os.path.join(TD, "out")
GUESS = {"factorial": 0.02, "factorial5": 0.02, "stagewise": 0.02, "stagewise4": 0.02, "ewoc2": 1.0, "cei": 0.4}
CHUNK = 500

def ms_table():
    t = {}
    for r in csv.DictReader(open(os.path.join(TD3, "out", "timing_2d_v3.csv"))):
        t[(r["rule"], int(r["N"]))] = float(r["s_per_trial"])
    return t

def est(t, rule, N, sec):
    if rule in sec:
        return sec[rule] * (N / 100.0) ** 1.0
    base = "ewoc2" if rule.startswith("ewoc2") else rule
    return t.get((base, N), GUESS.get(base, 1.0) * (N / 100.0) ** 1.3)

def jobfile(phase, N, rule, learn, g, chunk):
    return os.path.join(OUT, phase, "N%d" % N, "%s_L%d_%s_c%02d.rds" % (rule, learn, g, chunk))

def jobs_for(phase, N, rule, learn, g, R, t, off, sec):
    out = []
    for ch in range(1, (R + CHUNK - 1) // CHUNK + 1):
        rc = min(CHUNK, R - (ch - 1) * CHUNK)
        out.append(dict(phase=phase, rule=rule, learn=learn, group=g, chunk=ch, R=R, R_chunk=rc, N=N,
                        out=jobfile(phase, N, rule, learn, g, ch), est_s=round(rc * est(t, rule, N, sec), 1), off=off))
    return out

def main():
    what, name = sys.argv[1], sys.argv[2]
    kw = dict(a.split("=", 1) for a in sys.argv[3:])
    t = ms_table()
    sec = {}
    for s in kw.get("sec", "").split(","):
        if s:
            k, v = s.split(":"); sec[k] = float(v)
    rows = []
    Ns = [int(x) for x in kw.get("Ns", "100,200").split(",")]
    if what == "tune":
        off = int(float(kw.get("off", "0"))); phase = kw.get("phase", "tune")
        for spec in kw["rules"].split(","):
            rule, ls = spec.split(":")
            learns = [int(x) for x in ls.split("-")] if "-" in ls else list(range(1, int(ls) + 1))
            for N in Ns:
                for learn in learns:
                    for g in ("C0_2d", "C0s_2d", "TR2"):
                        rows += jobs_for(phase, N, rule, learn, g, 1000, t, off, sec)
    else:
        ch = list(csv.DictReader(open(os.path.join(TD, kw["choice"]))))
        only = kw.get("rules", "").split(",") if kw.get("rules") else None
        need = sorted(set((int(r["N"]), r["rule"], int(r["learn"])) for r in ch if (only is None or r["rule"] in only)))
        groups = [("RC2", 5000)] + [("S%d_2d" % k, 2000) for k in range(7)] + [("T%d" % k, 2000) for k in (7, 8, 9, 10)]
        for (N, rule, learn) in need:
            if N in Ns:
                for g, R in groups:
                    rows += jobs_for("rep", N, rule, learn, g, R, t, 0, sec)
    f = os.path.join(OUT, "jobs_%s.csv" % name)
    os.makedirs(OUT, exist_ok=True)
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    todo = [r for r in rows if not os.path.exists(r["out"])]
    print("%s: %d jobs (%d to run), %d trials, estimated %.1f core-hours (to run %.1f)" % (
        f, len(rows), len(todo), sum(r["R_chunk"] for r in rows), sum(r["est_s"] for r in rows) / 3600,
        sum(r["est_s"] for r in todo) / 3600))

main()
