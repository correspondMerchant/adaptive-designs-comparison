"""make_jobs_large.py -- job list of the sensitivity run: the design of Jimenez and Tighiouart with 100 patients and the larger
final computation (random surfaces, then the numbered scenarios), 100 trials per job. Usage: python3 two_drugs/v6_large/make_jobs_large.py"""
import csv
L = "two_drugs/v6_large"
G = [("RC2", 5000), ("S6_2d", 2000), ("T10", 2000)] + [("S%d_2d" % k, 2000) for k in range(6)] + [("T7", 2000), ("T8", 2000), ("T9", 2000)]
rows = [dict(phase="rep", rule="ewoc2v4", learn=1, group=g, chunk=ch, R=R, R_chunk=100, N=100, off=0,
             out="%s/out/rep/N100/ewoc2v4_L1_%s_c%02d.rds" % (L, g, ch), est_s=410) for g, R in G for ch in range(1, R // 100 + 1)]
with open(L + "/out/jobs_rep.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(rows), "jobs,", sum(r["R_chunk"] for r in rows), "trials")
