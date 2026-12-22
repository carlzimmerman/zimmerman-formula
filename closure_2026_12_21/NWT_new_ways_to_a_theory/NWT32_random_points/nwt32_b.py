#!/usr/bin/env python3
"""NWT32 part B: the signal around random points, split by sky, mask, pointing, source bin, galaxies near the point and catalogue; the word by the order fixed in CANDIDATES.md.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import json
P = Out("nwt32_b"); P(__doc__.split("\n")[0]); l = np.load(os.path.join(C, "lens.npz")); NP, NN = int(l["npatch"]), int(l["npn"]); RES = {}; O = slice(12, 15); M = slice(9, 12)
def load(cat, st):
    out = {}
    for f in sorted(glob.glob(os.path.join(C, f"B_{cat}_{st}_*of*.npz"))):
        z = np.load(f)
        for k in z.files:
            a = z[k]
            if k in out and out[k].shape[0] != a.shape[0]: n = max(out[k].shape[0], a.shape[0]); pad = lambda q: np.concatenate([q, np.zeros((n - len(q),) + q.shape[1:])]); out[k] = pad(out[k]) + pad(a)
            else: out[k] = out.get(k, 0) + a
    return out
def S(a, col="t", rings=O, sel=slice(None), tb=slice(None)):          # a: [patch, ring, Z_B bin, NQ]
    b = a[sel][:, rings][:, :, tb]; r, e, L = jack(b[..., Q[col]].sum((1, 2)), b[..., 0].sum((1, 2))); return float(r), float(e)
f1 = lambda v: f"{v[0]:+.3f} +- {v[1]:.3f} ({v[0]/v[1]:+.1f})" if np.isfinite(v[0]) else "no source behind the cut"; NO, SO = slice(0, NN), slice(NN, None)
D = load("D", "P"); CH = ["P1", "P2", "P3", "P4", "P5"]; NAME = dict(P1="near a source", P2="ring normal", P3="lens mask", P4="mask + ring", P5="mask, off edges")
# mean ellipticity per hemisphere and Z_B bin (e2 in this lane's sign)
fc = os.path.join(C, "cbar.npz")
if not os.path.exists(fc):
    s = Src("D", s2=-1.0); h = (s.dec > -15 * D2R).astype(int) * 5 + s.tb; W = np.bincount(h, s.w); np.savez(fc, c=np.array([np.bincount(h, s.w * s.e[:, a]) / W for a in (0, 1)]).reshape(2, 2, 5)[:, ::-1], p=np.array([np.bincount(h, s.w * s.e[:, 6 + a]) / W for a in (0, 1)]).reshape(2, 2, 5)[:, ::-1]); del s
cb = np.load(fc)["c"]          # [component, north/south, Z_B bin]
P(f"mean ellipticity x 1e4, e1 north {np.round(cb[0,0]*1e4,1)} south {np.round(cb[0,1]*1e4,1)}; e2 north {np.round(cb[1,0]*1e4,1)} south {np.round(cb[1,1]*1e4,1)} (Z_B bins 1 to 5)")
def addpred(a, rings=O):
    n = 0; d = a[:, rings][..., 0].sum()
    for h, sl in enumerate((NO, SO)): b = a[sl][:, rings].sum((0, 1)); n += np.sum(b[:, 3] * cb[0, h] + b[:, 4] * cb[1, h])
    return float(n / d)
def meane():
    f_ = os.path.join(C, "ebar_patch.npz")
    if not os.path.exists(f_):
        s = Src("D", s2=-1.0); from scipy.spatial import cKDTree; import healpy as hp
        pts = np.load(os.path.join(C, "points.npz")); t = cKDTree(unit(pts["ra"][:400000], pts["dec"][:400000])); px = hp.ang2pix(512, (s.ra / D2R - 60) % 360, s.dec / D2R, lonlat=True); up, iv = np.unique(px, return_inverse=True); pa = pts["patch"][:400000][t.query(unit(*hp.pix2ang(512, up, lonlat=True)))[1]].astype(int)[iv]
        np.savez(f_, W=np.bincount(pa, s.w, NP), a=np.bincount(pa, s.w * s.e[:, 0], NP), b=np.bincount(pa, s.w * s.e[:, 1], NP))
    return np.load(f_)
def lop(a, h, rings=O): b = a[h][:, rings].sum((0, 1, 2)); d = np.sqrt(1.0); return b[3] / b[0], b[4] / b[0]
P("\nTable 1. S = signal of the points from 1.2 to 3 Mpc, Msun/pc^2, sky error, (sigma)")
P("choice of points        share |  DR4.1 all            |  north                |  south                |  0.5-1.2 Mpc          |  cross                |  mean e off           |  rotated              | constant e predicts")
tot = D["P1"][..., 2].sum()
for c in CH:
    a = D[c].sum(0); r = dict(all=S(a), north=S(a, sel=NO), south=S(a, sel=SO), mid=S(a, rings=M), cross=S(a, "x"), eoff=S(a, "ct"), rot=S(a, "rt"), psf=S(a, "pt"), add=addpred(a)); RES[c] = r
    P(f"{c} {NAME[c]:18s} {a[...,2].sum()/tot:6.3f} | " + " | ".join(f1(r[k]) for k in ("all", "north", "south", "mid", "cross", "eoff", "rot")) + f" | {r['add']:+.4f}")
P("\nTable 2. Ring by ring (P1, P3, P5; DR4.1), and the counted noise if every pair were independent")
for i in range(5, 15): P(f"  {RC[i]:.3f} Mpc " + " | ".join(f"{c} {f1(S(D[c].sum(0), rings=slice(i, i+1)))} n {f1(S(D[c].sum(0), rings=slice(i, i+1), sel=NO))} s {f1(S(D[c].sum(0), rings=slice(i, i+1), sel=SO))}" for c in ("P1", "P3")) + f" | P5 {f1(S(D['P5'].sum(0), rings=slice(i, i+1)))}")
RES["rings"] = {c: [S(D[c].sum(0), rings=slice(i, i + 1)) for i in range(15)] for c in CH}
P("\nTable 3. Splits, S in 1.2 to 3 Mpc")
LAB = dict(edge="outer edge, in outer-ring radii (<0.5, 0.5-1, 1-2, >2)", hole="nearest hole, arcmin (<2, 2-4, 4-7, >7)", tile="pointing centre, deg (<0.25, 0.25-0.4, 0.4-0.55, >0.55)", ngal="bright galaxies within 1 arcmin (0, 1, 2, 3+)", dens="sources in the ring over normal (<0.7, -0.85, -1, -1.15, more)")
for k, t in LAB.items():
    for c in ("P1", "P3"):
        a = D[f"{k}_{c}"]; v = [S(q) for q in a]; RES[f"{k}_{c}"] = v; P(f"  {t:66s} {c}: " + " | ".join(f"{f1(q)} [{b[...,2].sum()/D[c][...,2].sum():.2f}]" for q, b in zip(v, a)))
        P(f"  {'':66s}     north " + " | ".join(f1(S(q, sel=NO)) for q in a) + "   south " + " | ".join(f1(S(q, sel=SO)) for q in a))
for c in ("P1", "P3"):
    a = D[c].sum(0); v = [S(a, tb=slice(i, i + 1)) for i in range(5)]; RES[f"zb_{c}"] = v; P(f"  Z_B bin of the source 1 to 5 {'':37s} {c}: " + " | ".join(f1(q) for q in v))
    b = a[:, O].sum((0, 1)); r2 = [np.sqrt(b[i, 0]) for i in range(5)]
P("\nTable 4. How lopsided the rings are (answer to a constant e of 1, in Msun/pc^2: e1, e2) and the stack of the PSF ellipticity")
for c in CH: a = D[c].sum(0); P(f"  {c}: north {np.round(lop(a,NO),2)} south {np.round(lop(a,SO),2)}; PSF stack {f1(S(a,'pt'))}, so a leak of 5 per cent gives {0.05*RES[c]['psf'][0]:+.4f}")
pp = np.concatenate([np.load(os.path.join(C, f"pp_D_{i}of4.npy")) for i in range(4)]); f = np.load(os.path.join(C, "points.npz")); pt = f["patch"].astype(int)
def fit(num):                                                                    # t_i = c1 T1_i + c2 T2_i, weights 1 / D_i, patches left out one by one
    ok = pp[:, 0] > 0; d = pp[ok, 0].astype(float); T = pp[ok, 1:3].astype(float); y = num[ok]; p = pt[ok]; A = np.array([[np.bincount(p, T[:, i] * T[:, j] / d, NP) for j in (0, 1)] for i in (0, 1)]); B = np.array([np.bincount(p, T[:, i] * y / d, NP) for i in (0, 1)]); out = []
    for h in (NO, SO):
        a, b = A[:, :, h], B[:, h]; n = a.shape[2]; r = np.linalg.solve(a.sum(2), b.sum(1)); L = np.array([np.linalg.solve(a.sum(2) - a[:, :, i], b.sum(1) - b[:, i]) for i in range(n)]); out.append((r, np.sqrt((n - 1) / n * ((L - L.mean(0)) ** 2).sum(0))))
    return out
y = pp[:, 3].astype(float); nrt = pt < NN; ft = fit(y); fp = fit(y + 5e-4 * pp[:, 1] * nrt); fs = lambda q: " ".join(f"{v*1e4:+.2f} +- {e*1e4:.2f}" for v, e in zip(*q))
P(f"\nC5 additive ellipticity (x 1e4) read from the points' own rings, e1 e2: north {fs(ft[0])}, south {fs(ft[1])}; with 5e-4 added to e1 in the north: north {fs(fp[0])}, south {fs(fp[1])}")
seen = abs(fp[0][0][0] / fp[0][1][0]) > 3 and abs(fp[0][0][0] - ft[0][0][0] - 5e-4) < 2 * fp[0][1][0] and np.allclose(fp[1][0], ft[1][0]); a = D["P1"].sum(0)[:, O].sum((1, 2)); P(f"   seen: {seen}; S itself moves by only {5e-4*a[NO,3].sum()/a[:,0].sum():+.4f} (all) and {5e-4*a[NO,3].sum()/a[NO,0].sum():+.4f} (north)")
m_ = meane(); em = [jack(m_[q][h], m_["W"][h])[:2] for h in (NO, SO) for q in "ab"]; P("   the plain mean ellipticity x 1e4 with sky errors, e1 e2 north, e1 e2 south: " + ", ".join(f"{1e4*v:+.2f} +- {1e4*e:.2f}" for v, e in em) + f"; the added 5e-4 is {5e-4/em[0][1]:.1f} errors there"); RES["C5"] = dict(fit_sees=bool(seen), mean_sigma=float(5e-4 / em[0][1]))
E = load("D", "E")["E"].sum(0); G = load("D", "G"); e_ = S(E); P(f"C4 points everywhere: S {f1(e_)}; 0.5 to 1.2 Mpc {f1(S(E, rings=M))}")
rg = S(G["G"].sum(0)); r3 = S(G["G_P3"].sum(0)); P(f"points that follow the bright sample: S {f1(rg)}; with the lens mask {f1(r3)}; 0.5 to 1.2 Mpc {f1(S(G['G'].sum(0), rings=M))}"); RES["follow"] = rg; RES["everywhere"] = e_
Lg = load("L", "P")
if Lg:
    P("\nTable 5. The same points on the KiDS-Legacy shear (Z_B up to 1.2, the same 1/k)")
    for c in CH: a = Lg[c].sum(0); RES["L_" + c] = r = dict(all=S(a), north=S(a, sel=NO), south=S(a, sel=SO), mid=S(a, rings=M), cross=S(a, "x"), eoff=S(a, "ct")); P(f"  {c}: " + " | ".join(f"{k} {f1(v)}" for k, v in r.items()))
    for c in ("P1", "P3"): P(f"  {c} rings: " + " | ".join(f"{RC[i]:.2f} {f1(S(Lg[c].sum(0), rings=slice(i, i+1)))}" for i in range(9, 15)))
    for k in LAB: P(f"  {k} P1: " + " | ".join(f1(S(q)) for q in Lg[f"{k}_P1"]))
# the word
z = lambda v: v[0] / v[1]; b = RES["P1"]["all"]; rem = [c for c in CH[1:] if z(RES[c]["all"]) < 2 and RES[c]["all"][0] <= 0.5 * b[0] and RES[c]["all"][1] <= 1.5 * b[1]]
g0 = RES["ngal_P1"][0]; real = z(g0) < 2 and rg[0] > b[0]; both = (z(RES["P1"]["north"]) >= 3 and z(RES["P1"]["south"]) >= 3) or (Lg and z(b) >= 3 and z(RES["L_P1"]["all"]) >= 3)
guard = abs(z(RES["P3"]["all"])) < 2
word = "FAULT OF THE POINTS" if rem else "NOT SETTLED" if z(b) < 3 else ("REAL MASS" if real and guard else "SYSTEMATIC, SUBTRACT IT" if both and not (real and guard) else "NOT SETTLED")
P(f"\nS(P1) at {z(b):.1f} sigma; choices that remove it by the rule: {rem or 'none'}; letter of REAL MASS {real}, its guard {guard}; at 3 sigma in both hemispheres or both catalogues: {bool(both)}")
RES["word"] = word; P(f"PART B WORD BY THE FROZEN ORDER: {word}"); json.dump(RES, open(os.path.join(HERE, "nwt32_b.json"), "w"), indent=1); P.save()
