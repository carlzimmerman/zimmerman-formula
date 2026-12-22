#!/usr/bin/env python3
"""BRC5: reads runs/B*.json and F*.npz, prints every ratio over the standard run of the same seed and mesh, matched halos, and the mesh part of the word -> words.out"""
from law import *
import json, glob, re
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
R = {}
for p in glob.glob(HERE + "/runs/B*.json"): q = re.match(r"B(\d+)_N(\d+)_([a-z]+)_([a-zA-Z0-9]+)(_[\w.]+)?\.json", os.path.basename(p)).groups(); R[q] = json.load(open(p))
ref = lambda t: next((x for x in ("_s2", "_s3", "_ns") if t and t.endswith(x)), None)
def pct(b, n, f, l, t, z, k, i):
    r = R.get((b, n, f, l, t)); s = R.get((b, n, "canonical", "none", ref(t)))
    if r is None or s is None or k not in r[z] or k not in s[z]: return None
    return 100 * (math.sqrt(r[z][k][i] / s[z][k][i]) - 1)
LW = ("T1T2", "T2", "T1"); G_ = [("4.2", "3"), ("3.0", "3"), ("2.2", "3")]; M_ = [("2.0", "0.05"), ("2.0", "0.2"), ("0.0", "0.05"), ("0.0", "0.2")]; TG = [("64", None), ("128", None), ("128", "_s2"), ("128", "_s3"), ("256", None), ("128", "_ns"), ("128", "_dl"), ("64", "_ex"), ("128", "_ex"), ("64", "_sig.02"), ("64", "_sig.03"), ("64", "_sig.08"), ("128", "_sig.02"), ("128", "_sig.02_s2"), ("128", "_sig.03"), ("128", "_sig.03_s2")]; WORD = ("_s2", "_s3", "_ns", "_dl", None)
fmt = lambda x: "    --" if x is None else f"{x:+7.2f}"
P("BRC5 mesh runs over the standard run of the same seed, per cent in amplitude. _s2, _s3 other seeds; _ns twice the time steps; _dl half the step in ball size; _ex centre factor from the excess density (reading B); _sig other sigma (information)")
for title, b, cols, i in (("GAS LINE (5): ordinary-matter density, k = 3, z 4.2 / 3 / 2.2", "20", G_, 1), ("  information: cells clipped at contrast 100", "20", G_, 3), ("  information: forest flux, k = 3 (stand-in)", "20", G_, 2), ("  information: ordinary matter, k = 1", "20", [("4.2", "1"), ("3.0", "1"), ("2.2", "1")], 1), ("  information: all matter, k = 3", "20", G_, 0), ("GROWTH LINE (2): all matter, z 2 k 0.05, z 2 k 0.2, today k 0.05, today k 0.2", "100", M_, 0), ("  information: all matter, k = 1, z 2, 1, 0.5, today", "100", [("2.0", "1"), ("1.0", "1"), ("0.5", "1"), ("0.0", "1")], 0), ("  information: k = 0.2, z 1, 0.5, today", "100", [("1.0", "0.2"), ("0.5", "0.2"), ("0.0", "0.2")], 0), ("  information: 50 Mpc box, all matter, k = 0.2 today, k = 1 at z 1, today", "50", [("0.0", "0.2"), ("1.0", "1"), ("0.0", "1")], 0)):
    P("\n" + title)
    for f in FOOT:
        for l in LW:
            for n, t in TG:
                v = [pct(b, n, f, l, t, z, k, i) for z, k in cols]
                if any(x is not None for x in v): P(f"[{f:9s}] {l:5s} N{n}{t or '':10s} " + " ".join(fmt(x) for x in v))
P("\nMATCHED HALOS (friends of friends, link 0.2, cold particles; same seed): mass with the law over mass without, dex, median (16 to 84 per cent), by standard mass; then number of halos above that mass over the standard number")
for (b, n, f, l, t), r in sorted(R.items(), key=lambda x: (x[0][0], x[0][1], x[0][3], x[0][2], str(x[0][4]))):
    if l == "none": continue
    for z in ("1", "0"):
        p = lambda f_, l_: f"{HERE}/runs/FB{b}_N{n}_{f_}_{l_}{t or ''}_z{z}.npz"
        if not (os.path.exists(p(f, l)) and os.path.exists(p("canonical", "none"))): continue
        A, B = np.load(p("canonical", "none"))["lab"], np.load(p(f, l))["lab"]; mp = RHOM * (float(b) / int(n) * MPC) ** 3 / MS; ca, cb = np.bincount(A[A >= 0]), np.bincount(B[B >= 0]); ia = np.nonzero(ca >= 40)[0]; o = []; key = A.astype(np.int64) * (B.max() + 2) + B + 1; on = (A >= 0) & (B >= 0); kk, kn = np.unique(key[on], return_counts=True); ka, kb_ = kk // (B.max() + 2), kk % (B.max() + 2) - 1; best = {}
        for x, y, c in zip(ka, kb_, kn):
            if c > best.get(x, (0, 0))[0]: best[x] = (c, y)
        ma, mb = [], []
        for x in ia:
            if x in best and best[x][0] > .3 * ca[x]: ma.append(ca[x] * mp); mb.append(cb[best[x][1]] * mp)
        ma, mb = np.array(ma), np.array(mb)
        for lo, hi in ((12., 12.5), (12.5, 13), (13, 13.5), (13.5, 14), (14, 14.5), (14.5, 15.5)):
            s = (np.log10(ma) >= lo) & (np.log10(ma) < hi)
            if s.sum() >= 4: d = np.log10(mb[s] / ma[s]); w = f"{(cb*mp >= 10**lo).sum()/max((ca*mp >= 10**lo).sum(), 1):.2f}"; o.append(f"{lo:g}-{hi:g}: {np.median(d):+.2f} ({np.percentile(d, 16):+.2f} to {np.percentile(d, 84):+.2f}; {s.sum()}) x {w}")
        P(f"[{f:9s}] {l:5s} box {b} N{n}{t or ''} z {z}: " + " | ".join(o))
P("\nMESH PART OF THE WORD (T1 + T2, finest mesh, seed 1)")
for f in FOOT:
    for l in LW:
        o = []
        for nm, b, cols, i, line in (("growth", "100", M_, 0, 2), ("gas", "20", G_, 1, 5)):
            w = {}
            for n, t in TG:
                if t not in WORD: continue
                v = [pct(b, n, f, l, t, z, k, i) for z, k in cols]
                if all(x is not None for x in v): w[n + (t or "")] = max(v, key=abs)
            if not w: continue
            n = max((q for q in w if "_" not in q), key=int); ok = abs(w[n]) <= line; same = all((abs(x) <= line) == ok for x in w.values()); o.append(f"{nm} {'holds' if ok else 'FAILS'}{'' if same else ' FRAGILE'} (worst {w[n]:+.1f} on N{n}; all runs {min(w.values()):+.1f} to {max(w.values()):+.1f})")
        P(f"[{f:9s}] {l:5s} " + "; ".join(o))
open(os.path.join(HERE, "words.out"), "w").write("\n".join(OUT) + "\n")
