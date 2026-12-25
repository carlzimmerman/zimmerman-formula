"""HBM2 scoring by the frozen words."""
import json, math, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."); g = lambda f, s, r="base": json.load(open(f"{R}/_external_data/hbm2/run_{f}_{s}_{r}.json"))
def A(f, r="base"): return json.load(open(f"{R}/_external_data/hbm1/run_alt_A.json")) if (f, r) == ("alt", "base") else g(f, "A", r)
IND = math.sqrt(.034**2 + .0125**2 + .02**2); COM = math.sqrt(IND**2 + .018**2 + .025**2)
def t(x): p = x["post"]["D"]; return p[2], p[2] - math.hypot(p[2] - p[0], 1.96 * COM), p[2] + math.hypot(p[4] - p[2], 1.96 * COM)
S = lambda x: "%+.3f [%+.3f, %+.3f]" % t(x)
h = json.load(open(f"{R}/_external_data/hbm1/run_canonical_A.json")); print("control 3: A again %+.3f against %+.3f (within 0.03)" % (g("canonical", "A")["post"]["D"][2], h["post"]["D"][2]))
for f in ("canonical", "alt"):
    print(f"\n{f:9s} {'A':26s} {'C':26s} apart  {'A + C':26s} word")
    for r in ("base", "f1", "q02", "q05", "nodet", "sig10", "noadc"):
        try: a, c, j = A(f, r), g(f, "C", r), g(f, "AC", r)
        except FileNotFoundError: print(r, "missing"); continue
        z = abs(a["post"]["D"][2] - c["post"]["D"][2]) / math.sqrt(a["sd"]**2 + c["sd"]**2 + 2 * IND**2); print(f"{r:9s} {S(a)}  {S(c)}  {z:4.2f}  {S(j)}  {'TWO ANSWERS' if z > 2 else 'LOW' if t(j)[2] < -.1 else 'REACHES THE LINE'}   drift {max(x['diag']['drift'] for x in (a, c, j)):.2f}")
print("\nBeside, no word:")
for f, s, n in (("canonical", "Cw", "C from published widths"), ("canonical", "F", "FAST, published widths"), ("canonical", "Fcal", "FAST, widths raised"), ("canonical", "ACF", "A + C + FAST as published"), ("canonical", "ACFcal", "A + C + FAST raised"), ("alt", "ACFcal", "alt A + C + FAST raised"), ("R1NFW", "AC", "ordinary halos R1 + NFW, A + C"), ("R2DC14", "AC", "ordinary halos R2 + DC14, A + C")):
    try: print(f"  {n:34s} {S(g(f, s))}")
    except FileNotFoundError: print(" ", n, "missing")
print("\nWhat A + C learned, canonical (2.5, 50, 97.5):")
for k, v in g("canonical", "AC")["post"].items(): print("  ", k, v[0], v[2], v[4])
