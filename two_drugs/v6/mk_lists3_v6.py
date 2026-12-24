"""mk_lists3_v6.py -- repetitions r = 1..5 of the tuning of cei at N 100, which only the table without the minimum of three
patients asks for (there its interval at limit 0.05 lies above 0 against both factorials with tau = 0)."""
import csv, runpy, sys, io, contextlib
D = "two_drugs/v6/"
with contextlib.redirect_stdout(io.StringIO()):
    m = runpy.run_path(D + "mk_lists_v6.py")
rows = [x for r in range(1, 6) for x in m["tune"]("cei", 100, r)]
h = m["write"]("cei100", rows)
