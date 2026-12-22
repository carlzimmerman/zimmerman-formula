#!/usr/bin/env python3
"""BLW2 part 3: reads runs/, prints every ratio, the edges of D by log interpolation, and the word per footing -> words.out"""
from law import *
import json, glob, re
from scipy.optimize import brentq
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
R = {}
for p in glob.glob(HERE + "/runs/*.json"): R[re.match(r"B(\d+)_N(\d+)_(\w+?)_D([\w.]+?)(_\w+)?\.json", os.path.basename(p)).groups()] = json.load(open(p))
def pct(b, n, f, D, t, z, k, i):
    r = R.get((b, n, f, D, t)); s = R.get((b, n, "canonical", "none", None if t == "_dl" else t))
    if r is None or s is None or k not in r[z] or k not in s[z]: return None
    return 100 * (math.sqrt(r[z][k][i] / s[z][k][i]) - 1)
DN = ("2", "3", "5.55", "10", "12.5", "20", "50", "200", "crit"); G_ = [("4.2", "3"), ("3.0", "3"), ("2.2", "3")]; M_ = [("2.0", "0.05"), ("2.0", "0.2"), ("1.0", "0.05"), ("0.0", "0.05"), ("0.0", "0.2")]
fmt = lambda x: "   --" if x is None else f"{x:+6.2f}"
for title, b, cols, i in (("GAS LINE: baryon density amplitude at k = 3, z 4.2 / 3 / 2.2, per cent over standard (line 5)", "20", G_, 1), ("FOREST FLUX amplitude at k = 3 (information, no line in the freeze)", "20", G_, 2), ("GROWTH LINE: matter, z 2 k 0.05, z 2 k 0.2, z 1 k 0.05, today k 0.05, today k 0.2, per cent (line 2)", "100", M_, 0)):
    P("\n" + title)
    for f in FOOT:
        for D in DN:
            row = []
            for n, t in ((("64", None), ("128", None), ("128", "_s2"), ("128", "_s3"), ("256", None), ("128", "_ns"), ("128", "_dl"))):
                v = [pct(b, n, f, D, t, z, k, i) for z, k in cols]
                if any(x is not None for x in v): row.append(f"N{n}{t or ''}: " + " ".join(fmt(x) for x in v))
            if row: P(f"[{f}] D {D:>4} | " + " | ".join(row))
def best(f, D, b, cols, i):
    """largest departure in size, finest mesh there is; mean over seeds at 128 shifts nothing"""
    for n in ("256", "128"):
        v = [pct(b, n, f, D, None, z, k, i) for z, k in cols]
        if all(x is not None for x in v): return max(abs(x) for x in v), n
def edge(f, b, cols, i, line, n):
    x, y = [], []
    for D in DN[:-1]:
        v = [pct(b, n, f, D, None, z, k, i) for z, k in cols]
        if all(q is not None for q in v): x.append(math.log(DTA if D == "5.55" else float(D))); y.append(max(abs(q) for q in v))
    if not x: return None
    if y[-1] > line: return f"> {math.exp(x[-1]):.3g}", 1e9
    j = max([q for q in range(len(x)) if y[q] > line], default=-1)
    if j < 0: return f"< {math.exp(x[0]):.3g}", math.exp(x[0])
    d = math.exp(x[j] + (x[j + 1] - x[j]) * (math.log(y[j]) - math.log(line)) / (math.log(y[j]) - math.log(max(y[j + 1], 1e-6)))); return f"{d:.3g}", d
P("\nEDGES (D at least; discs: at most)")
for f, a0 in FOOT.items():
    hi = min(math.exp(brentq(lambda l: frac(M, .01, math.exp(l), 1 / (1 + z), a0) - .9, 0, 12)) for M in (1e10, 1e11) for z in (1, 2.5))
    for n in ("128", "256"):
        g, ga, fl = edge(f, "100", [c for c in M_ if c[0] != "1.0"], 0, 2, n), edge(f, "20", G_, 1, 5, n), edge(f, "20", G_, 2, 5, n)
        if None in (g, ga, fl): continue
        ea = {z: edge(f, "20", [(z, "3")], 1, 5, n)[0] for z in ("4.2", "3.0", "2.2")}
        P(f"[{f}] mesh {n}: growth D {g[0]}; gas D {ga[0]} (z 4.2 alone {ea['4.2']}, z 3 {ea['3.0']}, z 2.2 {ea['2.2']}); flux instead of gas D {fl[0]}; discs D <= {hi:.1f}")
        lo = max(g[1], ga[1]); lo2 = max(g[1], fl[1])
        P(f"[{f}] mesh {n}: WORD {'GROWTH FITS for D in [%.3g, %.3g]' % (lo, hi) if lo <= hi else 'GROWTH FAILS (gas at k 3 and past discs exclude each other)'};  second word, flux in place of density (mine): {'GROWTH FITS for D in [%.3g, %.3g]' % (lo2, hi) if lo2 <= hi else 'GROWTH FAILS'}")
    c = [best(f, "crit", "20", G_, 1), best(f, "crit", "20", G_, 2), best(f, "crit", "100", M_, 0)]; P(f"[{f}] D_c(z): gas, flux, growth largest departures: {c}")
open(os.path.join(HERE, "words.out"), "w").write("\n".join(OUT) + "\n")
