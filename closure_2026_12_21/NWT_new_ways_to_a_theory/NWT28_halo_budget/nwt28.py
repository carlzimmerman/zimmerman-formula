#!/usr/bin/env python3
"""NWT28 word, by the frozen rule, from nwt28_g10a.json and nwt28_g11a.json.   python3 -B nwt28.py -> nwt28.out ;  MUTATE: budget (a) divided by 10, no floor; must change a word and exit 1.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv[1:]; sys.argv = sys.argv[:1]; J = lambda n: json.load(open(os.path.join(HERE, n))); OUT = []
def P(x=""): print(x); OUT.append(x)
T, L = J("nwt28_g10a.json"), J("nwt28_g11a.json"); LAW = {"canonical": 127.03, "alt": 95.08}; A, LO = "(a) counting", "LOWEST from the table"; W = {}
def word(g10a, g11a, g10l, g11l, law): return "BUDGET FITS" if g10a <= 0.0660 and g11a <= law else "BUDGET TOO LARGE" if g10l > 0.0660 or g11l > law + 9 else "BETWEEN"
P("NWT28" + (" MUTATE (budget (a) divided by 10)" if MUT else "") + ". Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
if MUT:
    import nwt28_g10a as G; G.J["lgM200"]["a10"] = (G.np.array(G.J["lgM200"]["a"]) - 1).tolist(); M = J("nwt28_g11a_MUTATE.json")["arms"]["MUTATE: (a) / 10"]
for f in LAW:
    v = [T["rows"][A][f], L["arms"][A][f]["krr"], T["rows"][LO][f], L["arms"][LO][f]["krr"]]; true = word(*v, LAW[f]); s3 = [T["rows"]["(a) lowered by root sum of squares, 2 sigma"][f], L["arms"]["(a) lowered, 2 sigma"][f]["krr"]]
    if MUT: x = [G.rms(f, "a10"), M[f]["krr"]]; v = x + x
    W[f] = word(*v, LAW[f]); P(f"[{f}] at budget (a): G10a {v[0]:.4f} (line 0.0660), G11a {v[1]:.1f} (law alone {LAW[f]}, line 73.68); at the lowest budget: G10a {v[2]:.4f}, G11a {v[3]:.1f} ({v[3] - LAW[f]:+.1f}, limit +9) -> {W[f]}")
    if MUT: W[f] = W[f] != true
    else:
        P(f"    information, errors added as a root sum of squares (2 sigma): G10a {s3[0]:.4f}, G11a {s3[1]:.1f}: the same rule would read {word(v[0], v[1], *s3, LAW[f])}")
        c = [T["rows"]["(a), concentration x 0.67"][f], L["arms"]["(a), concentration x 0.67"][f]["krr"], T["rows"]["(c), concentration x 0.67"][f], L["arms"]["(c), concentration x 0.67"][f]["krr"]]; w = word(*c, LAW[f]); P(f"    concentration x 0.67: {c[0]:.4f}, {c[1]:.1f}; {c[2]:.4f}, {c[3]:.1f}: {w} -> {'same word' if w == W[f] else 'FRAGILE'}")
if not MUT:
    import math; B = J("nwt28_budget.json"); S, t = B["show"], B["table"]; r1 = [math.log10(u / a) for u, a in zip(t["up_rss_1s"], t["a"])]; lin = [math.log10(a / l) / 2 for a, l in zip(t["a"], t["low_unclipped"])]
    P("How far budget (a) is from the fair share, 6.41 M_b"); P("  lg M_b                                       " + " ".join(f"{x:6.2f}" for x in S)); P("  (a)                                          " + " ".join(f"{x:6.1f}" for x in t["a"])); P("  one sigma, root sum of squares (dex)         " + " ".join(f"{x:6.2f}" for x in r1))
    P("  distance in those sigmas                     " + " ".join(f"{math.log10(a / 6.41) / r:6.1f}" for a, r in zip(t["a"], r1))); P("  distance if every error moves together       " + " ".join(f"{math.log10(a / 6.41) / r:6.1f}" for a, r in zip(t["a"], lin)))
    P("  lowest without the not-average item          " + " ".join(f"{x * 2:6.1f}" for x in t["low_unclipped"]) + "   (x 10^0.30)")
    P("Escape speed of budget (a)'s lump, 2.69 v_vir as in CK4 (kicks above about 560 km/s fail the forest)"); vv = [(4.30091e-6 * a * 10 ** l * 10 * 67.4e-3 ) ** (1 / 3) for a, l in zip(t["a"], S)]; P("  km/s                                         " + " ".join(f"{2.69 * v:6.0f}" for v in vv))
if MUT:
    for f in LAW: g, k = T["rows"]["law alone"][f], round(L["arms"]["law alone"][f]["krr"], 2); w = word(g, k, g, k, LAW[f]); P(f"second mutation, no cold at all [{f}]: {g:.4f}, {k}: {w}")
if MUT: P("mutation (a) / 10 changes the word on: " + (", ".join(f for f in W if W[f]) or "neither footing"))
open(os.path.join(HERE, "nwt28_MUTATE.out" if MUT else "nwt28.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if MUT and any(W.values()) else 0)
