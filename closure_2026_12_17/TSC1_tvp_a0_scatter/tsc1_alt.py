"""TSC1 on the alt footing, added 27 December 2026: tsc1_tvp_scatter.py unchanged except for Omega_Lambda = 1 in place of 0.685 and its own results file (tsc1_alt_results.json).
nice python3 -u -B tsc1_alt.py > tsc1_alt.out        (5 to 15 minutes)
Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled."""
import os
H = os.path.dirname(os.path.abspath(__file__)); f = os.path.join(H, "tsc1_tvp_scatter.py"); t = open(f).read()
for a, b in (("67.4, 0.685", "67.4, 1.0"), ('"tsc1_results.json"', '"tsc1_alt_results.json"')):
    assert t.count(a) == 1, a
    t = t.replace(a, b)
exec(compile(t, f, "exec"), {"__name__": "__main__", "__file__": f})
