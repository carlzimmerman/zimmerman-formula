#!/usr/bin/env python3
"""EMR1: how much of the early-type lensing excess can the stellar-mass assumptions remove? Criteria: FROZEN_CRITERIA.md.
Run from this folder: python3 -I emr1.py -> emr1.out, emr1.json"""
import os, csv, math, json, hashlib
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
GKV = {"G09": os.path.join(REPO, "..", "_external_data", "gama_dr4_gkv", "gkv_stellarmass_g09.csv"),
       "G23": os.path.join(REPO, "_external_data", "sls3_gama_g23_2026_11_20", "gkv_stellarmass_g23.csv")}
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
P("criteria sha256 " + hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest())
P("kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.")
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; NPAT = 50
rng = np.random.default_rng(20261120); RES = {}
zg = np.linspace(0, 1.2, 12001); chi_g = np.concatenate([[0], cumulative_trapezoid(299792.458 / (70 * np.sqrt(0.3 * (1 + zg) ** 3 + 0.7)), zg)])
DL = lambda z: (1 + z) * np.interp(z, zg, chi_g)
def uv(r, d):
    r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
# ------------------------------------------------------------------ Part A
b = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; L = fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data
ra = np.array(b["RAJ2000"], "f8"); dec = np.array(b["DECJ2000"], "f8"); zp = np.array(b["zphot_ANNz2"], "f8")
lms = np.array(L["MASS_MED"], "f8") + 0.15; ur = np.array(L["MAG_ABS_u"], "f8") - np.array(L["MAG_ABS_r"], "f8"); T = cKDTree(uv(ra, dec))
ln = np.load(os.path.join(DATA, "lr_lenses.npz")); hf = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
key = {(a, d): i for i, (a, d) in enumerate(zip(ra, dec))}; li = np.array([key[(a, d)] for a, d in zip(ln["ra"], ln["dec"])])
isl = np.zeros(len(ra), bool); isl[li] = True; ishf = np.zeros(len(ra), bool); ishf[li[hf]] = True
def med(x):
    if len(x) < 30: return float("nan"), float("nan")
    bs = np.median(x[rng.integers(0, len(x), (2000, len(x)))], axis=1); return float(np.median(x)), float(bs.std())
P("\n== PART A: GKV (total-flux) stellar mass minus KiDS LePhare (MASS_MED + 0.15), by type")
rows = {}
for fld, path in GKV.items():
    g = np.array([(float(r["RA"]), float(r["DEC"]), float(r["redshift"]), float(r["logmstar"])) for r in csv.DictReader(open(path, newline=""))])
    dd, j = T.query(uv(g[:, 0], g[:, 1]), distance_upper_bound=np.radians(1 / 3600)); m = np.isfinite(dd); g = g[m]; j = j[m]
    ok = (g[:, 3] > 8) & (g[:, 2] >= 0.1) & (g[:, 2] <= 0.5) & (np.abs(zp[j] - g[:, 2]) <= 0.05) & (lms[j] >= 10.2) & (lms[j] <= 11.2)
    g, j = g[ok], j[ok]; raw = g[:, 3] - lms[j]; cor = raw - 2 * np.log10(DL(g[:, 2]) / DL(zp[j]))
    rows[fld] = dict(j=j, raw=raw, cor=cor); P(f"  {fld}: matched and in sample {len(j):,}")
J = np.concatenate([rows[f]["j"] for f in rows]); RAW = np.concatenate([rows[f]["raw"] for f in rows]); COR = np.concatenate([rows[f]["cor"] for f in rows]); FLD = np.concatenate([[f] * len(rows[f]["j"]) for f in rows])
A_ = {}
for nm, sel in (("all matched", np.ones(len(J), bool)), ("G09", FLD == "G09"), ("G23", FLD == "G23"), ("W10 lenses", isl[J]), ("host-free lenses", ishf[J])):
    out = []
    for tn, tm in (("early", ur[J] > 2.0), ("late", ur[J] <= 2.0)):
        s = sel & tm; r_, rs = med(RAW[s]); c_, cs = med(COR[s]); out.append((tn, int(s.sum()), r_, rs, c_, cs)); A_[(nm, tn)] = (c_, cs, r_, rs, int(s.sum()))
    P(f"  {nm:17s} " + " | ".join(f"{tn} N {n:6d}: raw {r_:+.3f} +- {rs:.3f}, distance-corrected {c_:+.3f} +- {cs:.3f}" for tn, n, r_, rs, c_, cs in out))
DE, sDE = A_[("all matched", "early")][:2]; DLt, sDLt = A_[("all matched", "late")][:2]
P(f"  PRIMARY (both fields, distance-corrected): D_early {DE:+.3f} +- {sDE:.3f}, D_late {DLt:+.3f} +- {sDLt:.3f}, difference {DE - DLt:+.3f} +- {math.hypot(sDE, sDLt):.3f}")
for lo, hi in ((10.2, 10.5), (10.5, 10.8), (10.8, 11.2)):
    s = (lms[J] >= lo) & (lms[J] < hi); P(f"    log M* {lo}-{hi}: early {np.median(COR[s & (ur[J] > 2)]):+.3f} (N {int((s & (ur[J] > 2)).sum())}), late {np.median(COR[s & (ur[J] <= 2)]):+.3f} (N {int((s & (ur[J] <= 2)).sum())})")
RES["A"] = {f"{k[0]} / {k[1]}": dict(cor=v[0], s_cor=v[1], raw=v[2], s_raw=v[3], N=v[4]) for k, v in A_.items()}
# ------------------------------------------------------------------ Part B machinery
PL = np.load(os.path.join(DATA, "cfg110_perlens.npz")); WG, WW, E = PL["WG"], PL["WW"], PL["gbar_edges"]; patch = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
Ms = 10 ** ln["logM"]; Mb = ln["Mgal"]; gas = Mb - Ms; typ = ln["typ"]; NB = len(E) - 1; north = ln["dec"] > -15
k1 = float(np.max(np.abs(gas / (Ms * 10 ** (-0.69 * ln["logM"] + 6.63)) - 1))); P(f"\nK1 gas mass equals the record's formula: max relative difference {k1:.1e} -> {'PASS' if k1 < 1e-6 else 'FAIL'}")
th = (np.arange(4000) + 0.5) / 4000 * (math.pi / 2); dm = lambda x: 2 * x / np.sqrt(1 + 4 * x * x)
lX = np.linspace(math.log(1e-5), math.log(1e5), 2401); X = np.exp(lX); sig = np.array([dm(x / np.cos(th)).mean() * (math.pi / 2) / (2 * math.pi * x) for x in X]); integ = sig * X * X
cum = np.concatenate([[0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(lX))]) + sig[0] * X[0] ** 2 / 2; F = 4 * (1 / (math.pi * X ** 2) + 2 * cum / X ** 2 - sig)
def amp(mask, a0, shift=0.0, lo=1):
    """amplitude of the stack against the law computed with M_b' = M* 10^shift + M_gas, in the cells set by the catalogued M_b"""
    I = np.where(mask)[0]; Sm = np.zeros(NB); Sw = np.zeros(NB); sh = np.broadcast_to(np.asarray(shift, float), ln["z"].shape)
    for Jc in np.array_split(I, max(1, len(I) // 20000)):
        Mo = Mb[Jc] * Msun; Mn = (Ms[Jc] * 10 ** sh[Jc] + gas[Jc]) * Msun
        t_lo = G * Mo[:, None] / E[None, 1:]; t_hi = np.minimum(G * Mo[:, None] / E[None, :-1], (3 * Mpc) ** 2); ok = t_hi > t_lo
        u = (np.arange(48) + 0.5) / 48; R = np.sqrt(np.where(ok[..., None], t_lo[..., None] + (t_hi - t_lo)[..., None] * u, 1.0))
        c = np.where(ok, (a0 * np.exp(np.interp(np.log(R / np.sqrt(G * Mn / a0)[:, None, None]), lX, np.log(F)))).mean(-1), 0.0); Sm += (WW[Jc] * c).sum(0); Sw += WW[Jc].sum(0)
    pm = patch[I]; Sg = np.stack([np.bincount(pm, weights=WG[I][:, k], minlength=NPAT) for k in range(NB)], 1); Sp = np.stack([np.bincount(pm, weights=WW[I][:, k], minlength=NPAT) for k in range(NB)], 1)
    use = Sp.sum(1) > 0; Sg, Sp = Sg[use], Sp[use]; n_p = int(use.sum())
    Dv = 4 * G * Sg.sum(0) / Sp.sum(0); Dl = 4 * G * (Sg.sum(0) - Sg) / (Sp.sum(0) - Sp); d_ = Dl - Dl.mean(0); C = (n_p - 1) / n_p * np.einsum("pi,pj->ij", d_, d_); M = Sm / Sw
    Dv, C, M = Dv[lo:], C[lo:, lo:], M[lo:]; n = len(Dv); Ci = np.linalg.inv(C) * (n_p - n - 2) / (n_p - 1); A = M @ Ci @ Dv / (M @ Ci @ M); r = Dv - A * M
    return float(A), 1.25 * float(1 / math.sqrt(M @ Ci @ M)), float(r @ Ci @ r)
EARLY = hf & (typ == 1); LATE = hf & (typ == 0)
for f, a0 in A0.items():
    P(f"\n== PART B [{f}] host-free early {int(EARLY.sum()):,}, late {int(LATE.sum()):,} (errors x 1.25)")
    R_ = {}
    e0 = amp(EARLY, a0); l0 = amp(LATE, a0); ref = {"canonical": (1.766, 1.270), "alt": (1.611, 1.161)}[f]
    P(f"  B0 no shift: early {e0[0]:.3f} +- {e0[1]:.3f} (chi2 {e0[2]:.1f}), late {l0[0]:.3f} +- {l0[1]:.3f} (chi2 {l0[2]:.1f})  M0 {'PASS' if abs(e0[0] - ref[0]) < 1e-3 and abs(l0[0] - ref[1]) < 1e-3 else 'FAIL'} against {ref}")
    up = amp(EARLY, a0, 0.20), amp(LATE, a0, 0.20); dn = amp(EARLY, a0, -0.20), amp(LATE, a0, -0.20)
    m1 = all(10 ** -0.10 <= x[0] / y[0] < 1 for x, y in zip(up, (e0, l0))); m2 = all(x[0] > y[0] for x, y in zip(dn, (e0, l0)))
    P(f"  M1 +0.20 dex on all: early x {up[0][0] / e0[0]:.3f}, late x {up[1][0] / l0[0]:.3f} (must lie in [{10 ** -0.10:.3f}, 1)) -> {'PASS' if m1 else 'FAIL'};  M2 -0.20 dex raises both -> {'PASS' if m2 else 'FAIL'}")
    e1 = amp(EARLY, a0, DE); l1 = amp(LATE, a0, DLt)
    P(f"  B1 measured Part A shifts (early {DE:+.3f}, late {DLt:+.3f}): early {e1[0]:.3f} +- {e1[1]:.3f} (chi2 {e1[2]:.1f}), late {l1[0]:.3f} +- {l1[1]:.3f} (chi2 {l1[2]:.1f})")
    R_.update(B0=dict(early=e0, late=l0), B1=dict(early=e1, late=l1), B2={})
    for imf in (0.10, 0.15, 0.20, 0.24):
        e2 = amp(EARLY, a0, DE + imf); fr = 1 - math.log(e2[0]) / math.log(e0[0])
        P(f"  B2 B1 + {imf:.2f} dex in early types: early {e2[0]:.3f} +- {e2[1]:.3f} (chi2 {e2[2]:.1f}); fraction of log A_E removed {fr:.2f}; early / late {e2[0] / l1[0]:.3f}; distance from the late level {(e2[0] - l1[0]) / math.hypot(e2[1], l1[1]):+.2f} sigma")
        R_["B2"][f"{imf:.2f}"] = dict(early=e2, f=fr)
    for nm, reg in (("KiDS-N", north), ("KiDS-S", ~north)):
        a, b_, c = amp(EARLY & reg, a0), amp(EARLY & reg, a0, DE), amp(EARLY & reg, a0, DE + 0.24); P(f"  {nm} early: B0 {a[0]:.3f} +- {a[1]:.3f}, B1 {b_[0]:.3f}, B1 + 0.24 {c[0]:.3f} +- {c[1]:.3f}")
        R_[nm] = dict(B0=a, B1=b_, B24=c)
    # Part C: needed shift on top of B1
    def need(target):
        lo_, hi_ = -0.3, 2.0
        for _ in range(40):
            mid = 0.5 * (lo_ + hi_)
            if amp(EARLY, a0, DE + mid)[0] > target: lo_ = mid
            else: hi_ = mid
        return 0.5 * (lo_ + hi_)
    def need_err(target, scale):   # move the data amplitude by +- 1 sigma: A scales, so the target scales inversely
        return need(target / scale)
    n1 = need(1.122); n1p = need_err(1.122, 1 + e1[1] / e1[0]); n1m = need_err(1.122, 1 - e1[1] / e1[0]); n2 = need(l1[0]); n2p = need(l1[0] - l1[1]); n2m = need(l1[0] + l1[1])
    P(f"  PART C shift needed on top of B1 (dex): to reach 1.122: {n1:+.3f} (range {n1m:+.3f} to {n1p:+.3f} for the early amplitude -+ 1 sigma); to equal the late level {l1[0]:.3f}: {n2:+.3f} (range {n2m:+.3f} to {n2p:+.3f} for the late level +- 1 sigma)")
    e24 = R_["B2"]["0.24"]["early"]; f24 = R_["B2"]["0.24"]["f"]; f15 = R_["B2"]["0.15"]["f"]
    word = "MASS ASSUMPTIONS CARRY IT" if e24[0] - 2 * e24[1] <= 1.122 else ("CARRY PART" if f24 >= 0.20 else "DO NOT CARRY IT")
    P(f"  VERDICT [{f}]: {word}  (A24 {e24[0]:.3f} +- {e24[1]:.3f}; A24 - 2 s24 = {e24[0] - 2 * e24[1]:.3f} against 1.122; f at +0.15 {f15:.2f}, at +0.24 {f24:.2f})")
    R_.update(C=dict(to_window=[n1, n1m, n1p], to_late=[n2, n2m, n2p]), verdict=word); RES[f] = R_
P("\nkappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "emr1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "emr1.out"), "w").write("\n".join(OUT) + "\n")
