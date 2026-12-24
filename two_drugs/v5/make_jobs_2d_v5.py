"""make_jobs_2d_v5.py -- job lists of the two-drug V5 set (copy of two_drugs/v4/make_jobs_2d_v4.py, edited:
output folder two_drugs/v5/out; choice files may be given with an absolute path; new mode elig).
Every job writes under two_drugs/v5/out/<phase>/N<N>/<rule>_L<l>_<group>_cNN.rds (run by run_jobs_2d_v5.R).
  tune: python3 make_jobs_2d_v5.py tune <name> rules=factorial5:1 [Ns=100,200] [off=0] [phase=tune]
        every design x learning setting (1..n, or a list a-b-c) x N x groups {C0_2d, C0s_2d, TR2} at 1000 trials.
        off = seed offset of the tuning replication (T6: 20e6 + 1e6 r); phase = output folder (tune, tune_r1, ...).
  rep:  python3 make_jobs_2d_v5.py rep <name> choice=<choice csv> [rules=a,b] [Ns=200] [groups=RC2] [learns=2]
        for each N, the distinct chosen (rule, learning setting) of the choice file, x groups RC2 (5000 surfaces),
        S0_2d-S6_2d, T7-T10 (2000 each), on the V3 reporting seeds (off 0); groups= / learns= keep only these.
  elig: python3 make_jobs_2d_v5.py elig <name> specs=ewoc2v4:1,factorial5:1 groups=S6_2d,T10 R=6000 off=60000000
        [Ns=200] [phase=elig]: R new trials per (design, learning setting, scenario) on the trial seeds
        BASE + off + 1..R (item T8).
The list is written to out/jobs_<name>.csv. Seconds per trial: V3 timing (two_drugs/v3/out/timing_2d_v3.csv),
ewoc2 at computation f scaled by sec=<rule>:<s per trial at N 100>.
"""
import csv, os, sys
TD = "two_drugs/v5"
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
    elif what == "elig":
        off = int(float(kw["off"])); phase = kw.get("phase", "elig"); R = int(kw["R"])
        if off <= 0:
            sys.exit("elig: off must be a new seed offset (> 0)")
        for spec in kw["specs"].split(","):
            rule, l = spec.split(":")
            for N in Ns:
                for g in kw["groups"].split(","):
                    rows += jobs_for(phase, N, rule, int(l), g, R, t, off, sec)
    else:
        cf = kw["choice"] if (kw["choice"].startswith("/") or os.path.exists(kw["choice"])) else os.path.join(TD, kw["choice"])
        ch = list(csv.DictReader(open(cf)))
        only = kw.get("rules", "").split(",") if kw.get("rules") else None
        need = sorted(set((int(r["N"]), r["rule"], int(r["learn"])) for r in ch if (only is None or r["rule"] in only)))
        groups = [("RC2", 5000)] + [("S%d_2d" % k, 2000) for k in range(7)] + [("T%d" % k, 2000) for k in (7, 8, 9, 10)]
        if kw.get("groups"):
            groups = [gr for gr in groups if gr[0] in kw["groups"].split(",")]
        if kw.get("learns"):
            need = [x for x in need if x[2] in [int(v) for v in kw["learns"].split("-")]]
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
