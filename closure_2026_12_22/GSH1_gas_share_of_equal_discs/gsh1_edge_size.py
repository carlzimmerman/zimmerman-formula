#!/usr/bin/env python3
"""GSH1 addendum A2, after the fact: do the atlas's star sizes lean on gas share, and what does a second, independent size do to the slope? Changes no word.
python3 -B gsh1_edge_size.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, math; sys.dont_write_bytecode = True
import gsh1_edge_after as Q, gsh1_edge as E, numpy as np
A, P, L10, LI, F = Q.A, Q.P, Q.L10, E.LI, E.LI.f; sh, fit = Q.sh, Q.fit; a0 = P.A0["canonical"]; S = P.Out()
def iso(x):
    """disc length in arcsec from the radius of the 26 mag isophote and the r light inside it: plain tilted disc"""
    m, r, q = F(x["r_mag_sb26"]), F(x["sma_sb26"]), max(F(x["ba"]), 0.15)
    if not (m > 5 and r > 0): return float("nan")
    h = np.geomspace(r / 12, r / 1.2, 600); mu = m + 2.5 * np.log10(2 * math.pi * q * h * h * (1 - np.exp(-r / h) * (1 + r / h))) + 1.0857 * r / h; k = np.where(np.diff(np.sign(mu - 26)))[0]
    return float(h[k[-1]]) if len(k) else float("nan")
rows = list(csv.DictReader(open(LI.SGA))); byk = {}; o = []
for x in rows: byk.setdefault(LI.key(x["galaxy"] or "-"), x)
for n, m in P.meta().items():
    x = byk.get(LI.key(n)); Ms, Mg = 0.5 * m["L"], 1.33 * m["MHI"]; mb = L10(max(Ms + Mg, 1.0))
    if x is None or m["inc"] < 30 or m["Q"] > 2 or mb < 9: continue
    k = m["D"] * 1e3 / 206264.8; a = F(x["r_sma50"]); o.append((L10(Mg / Ms) - A.mid(np.clip(mb, 8.5, 11.5)), mb, L10(E.J["size"]["k"] * a * k / m["Rd"]) if a > 0 else float("nan"), L10(iso(x) * k / m["Rd"])))
o = np.array(o); S(f"SPARC galaxies in the atlas: {len(o)}"); cs = {}
for lab, c in (("half-light axis", 2), ("isophote", 3), ("mean of the two", None)):
    s = o[:, c] if c else 0.5 * (o[:, 2] + o[:, 3]); k = np.isfinite(s); H = [dict(x=a, mb=b) for a, b in o[k][:, :2]]; p, e = fit(s[k], H); cs[lab] = (p[0], e[0]); S(f"  disc length from {lab:16s} over SPARC's own: n {k.sum()}, middle {np.median(s[k]):+.3f}, scatter {1.4826 * np.median(abs(s[k] - np.median(s[k]))):.3f}, lean on gas share {sh(p, e)}")
z = float(np.nanmedian(o[:, 3])); old, mk0 = LI.light, E.mk; ISO = {}
def light(x): d = old(x); d["iso"] = iso(x); return d
def mk(n, D_, a, *r): return dict(mk0(n, D_, a, *r), iso=a["iso"] * D_ * 1e3 / 206264.8 * 10 ** -z)
LI.light, E.mk = light, mk; G = Q.fresh(); al = np.array([L10(g["iso"] / g["Rd"]) for g in G]); k = np.isfinite(al); GG = [g for g, q in zip(G, k) if q]
S(f"fresh galaxies {len(G)}, with both sizes {k.sum()}: isophote over half-light size: middle {np.median(al[k]):+.3f}, scatter {1.4826 * np.median(abs(al[k] - np.median(al[k]))):.3f}, lean on gas share {sh(*fit(al[k], GG))}")
raw = [{a: b for a, b in g.items() if a not in ("i", "x", "mb")} for g in GG]
for lab, f in (("half-light axis", lambda g: g["Rd"]), ("isophote", lambda g: g["iso"]), ("mean of the two", lambda g: math.sqrt(g["Rd"] * g["iso"]))):
    T = E.prep([dict(g, Rd=f(g), st=P.exp_v2(g["r"], g["Ms"], f(g))) for g in raw]); lr = L10(np.array([g["Rd"] for g in T]))
    for m in ("law", "moster", "lensing"): e, i = E.misses(T, m, a0); p, r = fit(e - i, T, [lr]); S(f"  sizes from {lab:16s} {m:8s} n {len(T)}: edge {sh(*fit(e, T))}, inside {sh(*fit(i, T))}, edge minus inside {sh(*fit(e - i, T))}; with disc length in the fit {sh(p, r)} (its own {sh(p, r, 2)})")
open(os.path.join(Q.HERE, "gsh1_edge_size.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
