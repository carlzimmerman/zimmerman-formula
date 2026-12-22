#!/usr/bin/env python3
"""PKW2: reads runs/, prints every ratio over the standard run, and the mesh part of the word -> words.out"""
from law import *
import json, glob, re
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
R = {}
for p in glob.glob(HERE + "/runs/B*.json"):
    q = re.match(r"B(\d+)_N(\d+)_([a-z]+)_([a-zA-Z0-9]+)(_\w+)?\.json", os.path.basename(p)).groups(); R[q] = json.load(open(p))
def pct(b, n, f, l, t, z, k, i):
    r = R.get((b, n, f, l, t)); s = R.get((b, n, "canonical", "none", None if t == "_dl" else t))
    if r is None or s is None or k not in r[z] or k not in s[z]: return None
    return 100 * (math.sqrt(r[z][k][i] / s[z][k][i]) - 1)
LW = ("m3", "m4", "m3J1", "m3J2", "m4J1", "m4J2"); G_ = [("4.2", "3"), ("3.0", "3"), ("2.2", "3")]; M_ = [("2.0", "0.05"), ("2.0", "0.2"), ("0.0", "0.05"), ("0.0", "0.2")]; TG = [("64", None), ("128", None), ("128", "_s2"), ("128", "_s3"), ("256", None), ("128", "_ns"), ("128", "_dl")]
fmt = lambda x: "   --" if x is None else f"{x:+7.2f}"
P("PKW2 mesh runs over the standard run of the same seed, per cent in amplitude. J1, J2 = 'the stronger pull wins' (information). _s2, _s3 other seeds; _ns twice the time steps; _dl half the window step")
for title, b, cols, i in (("GAS LINE (5): ordinary-matter density, k = 3, z 4.2 / 3 / 2.2", "20", G_, 1), ("  information: the same with cells clipped at contrast 100", "20", G_, 3), ("  information: forest flux, k = 3", "20", G_, 2), ("  information: ordinary matter, k = 1", "20", [("4.2", "1"), ("3.0", "1"), ("2.2", "1")], 1), ("GROWTH LINE (2): all matter, z 2 k 0.05, z 2 k 0.2, today k 0.05, today k 0.2", "100", M_, 0), ("  information: ordinary matter alone, the same places", "100", M_, 1)):
    P("\n" + title)
    for f in FOOT:
        for l in LW:
            for n, t in TG:
                v = [pct(b, n, f, l, t, z, k, i) for z, k in cols]
                if any(x is not None for x in v): P(f"[{f:9s}] {l:5s} N{n}{t or '':4s} " + " ".join(fmt(x) for x in v))
P("\nShare of ordinary matter in cells above contrast 100 (above 1000), 20 Mpc box, z 10 / 6 / 4.2 / 3 / 2.2")
for (b, n, f, l, t), r in sorted(R.items(), key=lambda x: (x[0][1].zfill(3), x[0][3], x[0][2], str(x[0][4]))):
    if b == "20" and t in (None, "_s2", "_s3"): P(f"[{f if l != 'none' else 'both':9s}] {l:5s} N{n}{t or '':4s} " + "  ".join(f"{100*r[z]['dense']:.3f} ({100*r[z]['dense1000']:.3f})" for z in ("10.0", "6.0", "4.2", "3.0", "2.2")) + " per cent")
P("\nMESH PART OF THE WORD (finest mesh, seed 1)")
for f in FOOT:
    for l in LW:
        o = []; F = []
        for nm, b, cols, i, line in (("growth", "100", M_, 0, 2), ("gas", "20", G_, 1, 5)):
            w = {}
            for n, t in TG:
                v = [pct(b, n, f, l, t, z, k, i) for z, k in cols]
                if all(x is not None for x in v): w[n + (t or "")] = max(v, key=abs)
            if not w: continue
            n = max((q for q in w if "_" not in q), key=int); ok = abs(w[n]) <= line; same = all((abs(x) <= line) == ok for x in w.values()); o.append(f"{nm} {'holds' if ok else 'FAILS'}{'' if same else ' FRAGILE'} (worst {w[n]:+.1f} on N{n}; all runs {min(w.values()):+.1f} to {max(w.values()):+.1f})")
        P(f"[{f:9s}] {l:5s} " + "; ".join(o))
open(os.path.join(HERE, "words.out"), "w").write("\n".join(OUT) + "\n")
