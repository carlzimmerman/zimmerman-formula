#!/usr/bin/env python3
"""BRC5 section 4: how many halos of a given mass, and which halo a galaxy of ordinary mass M_b sits in, with the ball law. Reads runs/H_*.json; NWT28's count and matching are run as they are, read only.
Way (a): every halo keeps its place and its M200 grows by the factor of the lone halo. Way (b): the lone halo's barrier goes into the count (sigma divided by barrier over the standard barrier), then the mass that
has fallen in is turned into M200 with the lone halo's own share. count.py -> count.out, count.json (table for BRC4)"""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.argv = sys.argv[:1]
import numpy as np
SRC = os.path.join(HERE, "..", "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.py"); t = open(SRC).read(); q = "for r in R]); dl ="; assert t.count(q) == 1
N = {"__file__": os.path.abspath(SRC), "__name__": "nwt28_lib", "BARR": 1.}; exec(compile(t[:t.index('P("NWT28 budget.')].replace(q, "for r in R]) / BARR; dl ="), SRC, "exec"), N); lumps, match, bmf, B, LM, h = (N[k] for k in ("lumps", "match", "bmf", "B", "LM", "h"))
OUT = []; RES = {}; MS_ = (1e10, 1e11, 1e12, 1e13, 1e14, 1e15); FEET = ("canonical", "alt"); SHOW = (10., 10.5, 10.75, 11., 11.3)
def P(s=""): print(s, flush=True); OUT.append(str(s))
def get(M, p, f, l, s=.05, x=1.):
    f_ = f"{HERE}/runs/H_{M:.0e}_{p}_{f}_{l}_s{s:g}_x{x:g}.json"; return json.load(open(f_)) if os.path.exists(f_) else None
P("BRC5 halo counts. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("\n== 1. One halo: M200c today over Newton's, dex | mass fallen in once over Newton's, dex | barrier over the standard one | redshift at which it held Newton's M200 of today")
ROW = {}
def row(p, f, l, s=.05, x=1.):
    o = []
    for M in MS_:
        a, b = get(M, p, f, l, s, x), get(M, p, "canonical", "none")
        if a is None or b is None: return None
        z = np.array(a["z"]); m = np.maximum.accumulate(np.array(a["M200"])); m0 = b["M200"][-1]; i = int(np.argmax(m >= m0)); ze = z[i] if i == 0 else float(np.interp(math.log(m0), [math.log(max(m[i - 1], 1)), math.log(m[i])], [z[i - 1], z[i]])); o.append((math.log10(a["M200"][-1] / m0), math.log10(a["fallen"] / b["fallen"]), a["barrier"] / b["barrier"], ze, m0, b["fallen"], (a["edge"] or [np.nan])[0], (b["edge"] or [np.nan])[0]))
    return np.array(o)
keys = [(p, f, l, .05, 1.) for p in ("hist", "mean") for f in FEET for l in ("T1T2", "T2", "T1")] + [("hist", f, l, s, x) for f in FEET for l, s, x in (("big", .05, 1.), ("T1T2", .02, 1.), ("T1T2", .03, 1.), ("T1T2", .08, 1.), ("T1T2", .05, 0.))]
for k in keys:
    r = row(*k)
    if r is None: continue
    ROW[k] = r; P(f"[{k[1]:9s}] start {k[0]:4s} {k[2]:4s} sigma {k[3]:g}{' D from the excess' if k[4]==0 else ''}: lg M 10 to 15: " + "  ".join(f"{a[0]:+.2f} | {a[1]:+.2f} | {a[2]:.2f} | {a[3]:.2f}" for a in r))
P("\n== 2. Count of halos over the standard count at the same M200c, and the halo at fixed ordinary mass (change in dex; line 0.2)"); L0 = lumps(); P0 = bmf(); y0, _, e0, _ = match(L0, P0, .2); at = lambda y, l: float(np.interp(l, B, y)); share = lambda x, n, c: float(np.trapz(np.where(x > c, 10 ** np.minimum(x, 17) * n, 0), x) / (N['OMC'] * 2.77536627e11 * h * h)); SM = (11., 11.5, 12., 12.5, 13., 13.5, 14., 14.5)
P(f"  standard: miss of the matched counts {100*e0:.1f} per cent; lg M200c at lg M_b {', '.join(map(str, SHOW))}: " + ", ".join(f"{at(y0, l):.2f}" for l in SHOW)); P(f"  standard: share of all matter inside halos over 1e10 / 1e11.5: {', '.join(f'{share(L0[0], L0[2], c):.2f}' for c in (10., 11.5))}"); RES["lgMb"] = B.tolist(); RES["standard"] = y0.tolist(); RES["show"] = SHOW; RES["change"] = {}; RES["lgM200c"] = {}
for k, r in ROW.items():
    l200 = np.log10(r[:, 4]); lf = np.log10(r[:, 5]); W = {}
    up = np.interp(L0[0], l200, r[:, 0]); x = L0[0] + up; W["a"] = (x, L0[1] / np.gradient(x, L0[0]))
    N["BARR"] = np.interp(LM - math.log10(h), lf, r[:, 2]); L = lumps(); N["BARR"] = 1.; sh = np.interp(L[0], lf + r[:, 1], r[:, 0] - r[:, 1]); x = L[0] + sh; W["b"] = (x, L[1] / np.gradient(x, L[0]))
    nm = "|".join(map(str, k)); RES["change"][nm] = {}; RES["lgM200c"][nm] = {}
    for w, (x, n) in W.items():
        y, _, e, _ = match((x, n), P0, .2); d = [at(y, l) - at(y0, l) for l in SHOW]; ra = [float(np.exp(np.interp(m, x, np.log(np.maximum(n, 1e-300))) - np.interp(m, L0[0], np.log(L0[1])))) for m in SM]; RES["change"][nm][w] = d; RES["lgM200c"][nm][w] = y.tolist()
        P(f"[{k[1]:9s}] start {k[0]:4s} {k[2]:4s} sigma {k[3]:g}{' D from the excess' if k[4]==0 else ''}, way ({w}): count x " + " ".join(f"{v:.2f}" for v in ra) + f" at lg M200c {SM[0]:g} to {SM[-1]:g} | halo at fixed M_b " + " ".join(f"{v:+.2f}" for v in d) + f" ({'holds' if max(map(abs, d)) <= .2 else 'MOVED'}; miss {100*e:.0f}) | share of all matter inside halos (M200c, no companions) over 1e10 / 1e11.5 Msun: {', '.join(f'{share(x, n * L0[2] / np.maximum(L0[1], 1e-300), c):.2f}' for c in (10., 11.5))}")
P("\n== 3. Where a lone group's shells stand still today (Mpc), T1 + T2 against Newton, and the mass inside"); 
for k in keys[:12]:
    if k in ROW and k[2] == "T1T2": P(f"[{k[1]:9s}] start {k[0]}: " + "; ".join(f"M200c {10**0*a[4]*10**a[0]:.1e}: {a[6]:.2f} (Newton's halo of {a[4]:.1e}: {a[7]:.2f})" for a in ROW[k]))
P("  the edge for 2e12 Msun inside it, D from the true blurred density of the shells (quick_look/edge2.py, all mass at a point: Newton 0.99, law 1.30 / 1.32; Local Group 0.93 +- 0.12):")
for p in ("hist", "mean"):
    for f, l, s, x in [("canonical", "none", .05, 1.)] + [(f, l, s, x) for f in FEET for l, s, x in (("T1T2", .05, 1.), ("T1T2", .05, 0.), ("T1T2", .02, 1.), ("T1T2", .03, 1.), ("T1T2", .08, 1.))]:
        g = [get(M, p, f, l, s, x) for M in MS_[:4]]; g = [d["edge"] for d in g if d and d["edge"]]
        if len(g) >= 2: g = np.log(np.array(sorted(g, key=lambda e: e[1]), float)); P(f"[{f:9s}] start {p} {l:4s} sigma {s:g}{' D from the excess' if x == 0 else ''}: {math.exp(np.interp(math.log(2e12), g[:, 1], g[:, 0])):.2f} Mpc")
P("\n== 4. Mass inside r over Newton's, the same halo, T1 + T2"); RR = (.03, .1, .2, .3, .5, 1., 2.); P("  r, Mpc: " + ", ".join(map(str, RR)))
for f in FEET:
    for p in ("hist", "mean"):
        for M in MS_[1:5]:
            a, b = get(M, p, f, "T1T2"), get(M, p, "canonical", "none")
            if a and b: g = lambda q: np.interp(np.log(RR), np.log(np.maximum(q["r_M"][0], 1e-6)), np.log(q["r_M"][1])); d = np.exp(g(a) - g(b)); RES.setdefault("inside", {})[f"{p}|{f}|{M:.0e}"] = d.tolist(); P(f"[{f:9s}] start {p} {M:.0e}: " + " ".join(f"{v:.2f}" for v in d))
RES["r_inside_Mpc"] = RR; json.dump(RES, open(os.path.join(HERE, "count.json"), "w")); open(os.path.join(HERE, "count.out"), "w").write("\n".join(OUT) + "\n")
