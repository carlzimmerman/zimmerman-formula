"""HBM3 scoring by the frozen words."""
import json, math, os, re
H = os.path.dirname(os.path.abspath(__file__)); W = H + "/../../_external_data/hbm3/run_"; g = lambda f, s, r="base": json.load(open(f"{W}{f}_{s}_{r}.json"))
x = float(re.search(r"extra scatter ([\d.]+)", open(H + "/hbm3_plant_sum.out").read()).group(1)); CAL = max(.034, x); IND = math.sqrt(CAL**2 + .0125**2 + .02**2); COM = math.sqrt(IND**2 + .018**2 + .025**2)
def t(r): p = r["post"]["D"]; return p[2], p[2] - math.hypot(p[2] - p[0], 1.96 * COM), p[2] + math.hypot(p[4] - p[2], 1.96 * COM)
S = lambda r: "%+.3f [%+.3f, %+.3f]" % t(r); D = lambda *a: g(*a)["post"]["D"][2]
print(f"calibration error {CAL:.3f}, outside errors together {COM:.3f}")
q = D("canonical", "AC", "half") - D("canonical", "AC"); print(f"control 2, every second node: {q:+.3f} (0.03) {'PASS' if abs(q) <= .03 else 'FAIL'}")
q = D("canonicalx10", "AC") - D("canonical", "AC"); print(f"control 3, a0 x 10: {q:+.3f} (-0.35 to -0.65) {'PASS' if -.65 <= q <= -.35 else 'FAIL'}")
for f in ("canonical", "alt"):
    print(f"\n{f:9s} {'A':26s} {'C':26s} apart  {'A + C':26s} word"); ws = []
    for r in ("base", "f1", "q02", "q05", "nodet", "sig10", "noadc", "err0", "err6"):
        try: a, c, j = (g(f, s, r) for s in ("A", "C", "AC"))
        except FileNotFoundError: print(r, "MISSING"); continue
        z = abs(a["post"]["D"][2] - c["post"]["D"][2]) / math.sqrt(a["sd"]**2 + c["sd"]**2 + 2 * IND**2); w = "TWO ANSWERS" if z > 2 else "LOW" if t(j)[2] < -.1 else "REACHES THE LINE"; ws.append(w); print(f"{r:9s} {S(a)}  {S(c)}  {z:4.2f}  {S(j)}  {w}   drift {max(y['diag']['drift'] for y in (a, c, j)):.2f}")
    n = g(f, "AC", "nobright"); q = n["post"]["D"][2] - D(f, "AC"); print(f"WORD {ws[0]}{', FRAGILE' if len(set(ws)) > 1 else ''} | seed 2 {S(g(f,'AC','seed2'))}\nwithout the six: A + C {S(n)}, C {S(g(f,'C','nobright'))}; moves by {q:+.3f} -> THE REPAIR {'WORKS' if abs(q) <= .06 else 'DOES NOT WORK'}")
print("\nordinary halos, A + C:", *(k + " " + S(g(k, "AC")) for k in ("R1NFW", "R2DC14")), sep="\n  ")
print("\nlearned (2.5, 50, 97.5), canonical:")
for s in ("AC", "A", "C"): print(" ", s, " ".join(f"{k} [{v[0]:.2f} {v[2]:.2f} {v[4]:.2f}]" for k, v in g("canonical", s)["post"].items()))
