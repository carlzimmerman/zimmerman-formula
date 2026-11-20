#!/usr/bin/env python3
"""A0R1: do raw SPARC rotation curves, at fixed mass-to-light, tell the footings from a0 re-anchored on the framework's
own CMB fit? Criteria: FROZEN_CRITERIA.md. Run from this folder: python3 a0r1.py -> a0r1.out, a0r1.json"""
import os, glob, json, hashlib, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
P("criteria sha256 " + hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest())
P("kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.")
UNIT = 1e6 / 3.0857e19                                   # (km/s)^2 / kpc -> m/s^2
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RE = {"canonical": {"tau prior (L6T)": 9.5565e-11, "tau free (L6P)": 9.6939e-11},
      "alt": {"tau prior (L6T)": 1.1460e-10, "tau free (L6P)": 1.1559e-10}}
# ---------------------------------------------------------------- Table 1: Q and Inc
lines = open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")).read().splitlines()
last = max(i for i, l in enumerate(lines) if l.startswith("-----"))
META = {}
for l in lines[last + 1:]:
    t = l.split()
    if len(t) >= 18: META[t[0]] = dict(Inc=float(t[5]), Q=int(t[17]))
P(f"Table 1 rows parsed: {len(META)}")
assert len(META) == 175
def load(Ud, Ub):
    gal, gb, go = [], [], []
    files = sorted(glob.glob(os.path.join(DATA, "sparc_data", "*_rotmod.dat"))); assert len(files) == 175
    for k, f in enumerate(files):
        name = os.path.basename(f).replace("_rotmod.dat", ""); m = META[name]
        if m["Q"] > 2 or m["Inc"] < 30.0: continue
        a = np.atleast_2d(np.loadtxt(f, comments="#")); R, V, e, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
        vb2 = np.sign(Vg) * Vg ** 2 + Ud * Vd ** 2 + Ub * Vb ** 2
        ok = (R > 0) & (V > 0) & (e / V <= 0.10) & (vb2 > 0)
        if ok.sum() == 0: continue
        gal.append(np.full(int(ok.sum()), len(set(sum([list(x) for x in gal], []))) if False else k)); gb.append(vb2[ok] / R[ok] * UNIT); go.append(V[ok] ** 2 / R[ok] * UNIT)
    gal = np.concatenate(gal); _, gid = np.unique(gal, return_inverse=True)
    return gid, np.concatenate(gb), np.concatenate(go)
def D(gb, go, a0): return np.log10(go) - np.log10(gb / 2 + np.sqrt(gb * gb / 4 + a0 * gb))
GRID = np.arange(0.60e-10, 1.6001e-10, 0.002e-10); rng = np.random.default_rng(20261119); NBOOT = 1000
RES = {}
def analyse(Ud, Ub, verdicts):
    gid, gb, go = load(Ud, Ub); NG = gid.max() + 1; n = np.bincount(gid, minlength=NG).astype(float)
    P(f"\n===== U_disk {Ud}, U_bul {Ub}: {len(gb):,} points in {NG} galaxies")
    if verdicts: assert 2300 <= len(gb) <= 3100 and 130 <= NG <= 165, "K1: count far from the standard cuts"
    def per_gal(a0):
        d = D(gb, go, a0); return np.bincount(gid, weights=d * d, minlength=NG), np.bincount(gid, weights=d, minlength=NG)
    SQ = np.stack([per_gal(a)[0] for a in GRID], 1); SM = np.stack([per_gal(a)[1] for a in GRID], 1)
    M = rng.multinomial(NG, np.full(NG, 1 / NG), size=NBOOT).astype(float)             # galaxy multiplicities
    S1 = np.sqrt(SQ.sum(0) / n.sum()); S2 = np.sqrt((SQ / n[:, None]).mean(0)); mean = SM.sum(0) / n.sum()
    S1b = np.sqrt((M @ SQ) / (M @ n)[:, None]); a_star_b = GRID[S1b.argmin(1)]
    a_star = GRID[S1.argmin()]; a_zero = float(np.interp(0.0, mean[::-1], GRID[::-1]))
    a2 = GRID[S2.argmin()]
    P(f"  a0* (min S1) = {a_star:.4e} +- {a_star_b.std():.2e} (bootstrap over galaxies; 16-84 % {np.percentile(a_star_b, 16):.3e} to {np.percentile(a_star_b, 84):.3e}); S1 at a0* {S1.min():.4f}")
    P(f"  a0 with zero mean residual = {a_zero:.4e};  a0* on S2 (galaxies weighted equally) = {a2:.4e}, S2 there {S2.min():.4f}")
    out = dict(points=int(len(gb)), galaxies=int(NG), a_star=float(a_star), a_star_sigma=float(a_star_b.std()), a_zero=a_zero, a_star_S2=float(a2), S1_min=float(S1.min()))
    if not verdicts: return out
    def word(dr, s): return "DISFAVOURED" if (dr > 0 and dr / s >= 2) else ("PREFERRED" if (dr < 0 and -dr / s >= 2) else "NOT SEPARATED")
    for f in FOOT:
        sq0, sm0 = per_gal(FOOT[f]); s10 = math.sqrt(sq0.sum() / n.sum()); s20 = math.sqrt((sq0 / n).mean())
        P(f"  [{f}] footing {FOOT[f]:.4e}: S1 {s10:.4f}, S2 {s20:.4f}, mean residual {sm0.sum() / n.sum():+.4f}; distance from a0*: {(FOOT[f] - a_star) / a_star_b.std():+.2f} sigma (stat)")
        out[f] = dict(S1=s10, S2=s20, mean=float(sm0.sum() / n.sum()), rows={})
        tests = dict(RE[f]); tests["M1: 2 x footing"] = 2 * FOOT[f]; tests["M2: footing itself"] = FOOT[f]
        for nm, a in tests.items():
            sq, sm = per_gal(a); s1 = math.sqrt(sq.sum() / n.sum()); s2 = math.sqrt((sq / n).mean())
            b1 = np.sqrt((M @ sq) / (M @ n)) - np.sqrt((M @ sq0) / (M @ n)); b2 = np.sqrt((M @ (sq / n)) / NG) - np.sqrt((M @ (sq0 / n)) / NG)
            d1, d2 = s1 - s10, s2 - s20; e1, e2 = b1.std(), b2.std()
            w1 = "identical" if d1 == 0 else word(d1, e1); w2 = "identical" if d2 == 0 else word(d2, e2)
            P(f"    {nm:20s} a0 {a:.4e} ({100 * (a / FOOT[f] - 1):+5.1f} %): S1 {s1:.4f}, Dr {d1:+.5f} +- {e1:.5f} ({(d1 / e1 if e1 > 0 else 0):+.2f} sigma) -> {w1};  S2 Dr {d2:+.5f} +- {e2:.5f} -> {w2};  mean residual {sm.sum() / n.sum():+.4f}")
            out[f]["rows"][nm] = dict(a0=a, S1=s1, Dr=d1, sDr=float(e1), word=w1, S2=s2, Dr2=d2, sDr2=float(e2), word2=w2, mean=float(sm.sum() / n.sum()))
    return out
RES["U0.5"] = analyse(0.5, 0.7, True)
RES["U0.4"] = analyse(0.4, 0.56, False); RES["U0.6"] = analyse(0.6, 0.84, False)
P(f"\nmass-to-light range of a0* (U_disk 0.4 / 0.5 / 0.6): {RES['U0.4']['a_star']:.3e} / {RES['U0.5']['a_star']:.3e} / {RES['U0.6']['a_star']:.3e}")
P("kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "a0r1.json"), "w"), indent=1)
open(os.path.join(HERE, "a0r1.out"), "w").write("\n".join(OUT) + "\n")
