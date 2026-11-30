#!/usr/bin/env python3
"""K3B1 route (ii-a): an independently coded second build of KO2's estimator (CRITERIA.md section 5).

Re-coded from KO2's FROZEN_CRITERIA definitions, not from ko2.py's functions:
  * the law's mean-density function Q(g) and D(g), checked against direct quadrature of nu (KA-K4a);
  * own band columns by the enclosed-mass form, 64-node Gauss-Legendre in ln R per cell (KO2: 24 nodes in R^2);
  * class thresholds from the stated tie rule (pool read from the catalogue);
  * weighted least squares by Householder QR of whitened rows per patch, combined by QR of the stacked R factors
    (no normal matrix); jackknife and ratio recoded.
Neighbour columns: KO2's cache (230 Mpc float32 -> primary; 115 Mpc float64 -> B1), as in KO2.
The one block marked REFERENCE copies ko2.py's own_cells only to run known answer KA-K4c.

Run:  KO2_CACHE=<cache dir> python3 -I -B k3b1_second_build.py [--mutate]  -> k3b1_second_build.json / .out (twin TW3: _MUTATE)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "2"
import json, math, time
import numpy as np
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
KO2J = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")
CACHE = os.environ.get("KO2_CACHE", "")
if not CACHE:
    sys.exit("set KO2_CACHE")
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

GN = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22
AZERO = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ["canonical", "alt"]
NPATCH = 50; NBIN = 13; RCAP = 3.0 * MPC

# ---- the law, coded afresh
def D_of(g, a0):
    """4 G DeltaSigma of the law at the radius where the baryonic field is g: g nu(g/a0), nu = 1/2 + sqrt(1/4 + a0/g)."""
    return 0.5 * g + np.sqrt(0.25 * g * g + g * a0)
def Q_of(g, a0):
    """int_0^g nu(h/a0) dh  (4 G x mean surface density inside R)."""
    return 0.5 * g + 0.5 * np.sqrt(g * (g + 4.0 * a0)) + 2.0 * a0 * np.arcsinh(np.sqrt(g / (4.0 * a0)))
def Q_num(g, a0):
    f = lambda u: 2.0 * u * (0.5 + math.sqrt(0.25 + a0 / (u * u))) if u > 0 else 2.0 * math.sqrt(a0)
    return integrate.quad(f, 0.0, math.sqrt(g), epsabs=0, epsrel=1e-13, limit=200)[0]

P(f"K3B1 route (ii-a){' MUTATE (TW3: neighbours far band left out of ext)' if MUT else ''}")
dq = 0.0
for a0 in AZERO.values():
    for g in np.logspace(-16, -11, 50):
        dq = max(dq, abs(Q_of(g, a0) / Q_num(g, a0) - 1))
if not MUT:
    check("KA-K4a Q(g) against direct quadrature of nu at 50 g per footing, 1e-10 relative", dq < 1e-10, f"max {dq:.1e}")

# ---- data
L = np.load(os.path.join(DATA, "lr_lenses.npz"))
PLW = np.load(os.path.join(DATA, "cfg110_perlens.npz"))
WWt, WGt, EDG = PLW["WW"][:, :NBIN].astype(np.float64), PLW["WG"][:, :NBIN].astype(np.float64), PLW["gbar_edges"]
PATCH = np.load(os.path.join(DATA, "cfg96_stack.npz"))["patch"]
NLENS = len(L["z"]); TYP = L["typ"].astype(int); LOGM = L["logM"]; MG = L["Mgal"] * MSUN

# ---- own columns by the enclosed-mass form
XL, WL = np.polynomial.legendre.leggauss(64)
BANDG = {"inner": (EDG[7], EDG[13]), "middle": (EDG[4], EDG[7]), "outer": (EDG[0], EDG[4])}
def own_columns(M, a0):
    """(n, 13, 5): centre, inner, middle, outer, law (cell averages of 4 G DeltaSigma)."""
    n = len(M); out = np.zeros((n, NBIN, 5))
    m = lambda R: R * R * Q_of(GN * M[:, None] / (R * R), a0)          # 4G/pi x projected mass inside R
    R13 = np.sqrt(GN * M / EDG[13])[:, None]
    for b in range(NBIN):
        Rlo = np.sqrt(GN * M / EDG[b + 1]); Rhi = np.minimum(np.sqrt(GN * M / EDG[b]), RCAP)
        ok = Rhi > Rlo
        Rhi = np.where(ok, Rhi, Rlo * 1.0000001)
        lr = 0.5 * (np.log(Rlo) + np.log(Rhi))[:, None] + 0.5 * (np.log(Rhi) - np.log(Rlo))[:, None] * XL[None, :]
        R = np.exp(lr); wq = 0.5 * (np.log(Rhi) - np.log(Rlo))[:, None] * WL[None, :]
        g = GN * M[:, None] / (R * R)
        S = Q_of(g, a0) - D_of(g, a0)
        prof = {"centre": m(R13) / (R * R), "law": D_of(g, a0)}
        for nm, (g1, g2) in BANDG.items():
            Rin = np.sqrt(GN * M / g2)[:, None]; Rout = np.sqrt(GN * M / g1)[:, None]
            inside = (R >= Rin) & (R < Rout)
            prof[nm] = (m(np.clip(R, Rin, Rout)) - m(Rin)) / (R * R) - np.where(inside, S, 0.0)
        area = (Rhi * Rhi - Rlo * Rlo)[:, None]
        for j, nm in enumerate(("centre", "inner", "middle", "outer", "law")):
            val = (2.0 * R * R * prof[nm] * wq).sum(1) / area[:, 0]
            out[:, b, j] = np.where(ok, val, 0.0)
    return out
OWNI = {}
for f in FOOTS:
    OWNI[f] = np.concatenate([own_columns(MG[c:c + 10000], AZERO[f]) for c in range(0, NLENS, 10000)])
P(f"independent own columns done  [{time.time() - T0:.0f} s]")
if not MUT:
    d4b = max(float(np.max(np.abs(OWNI[f][:, :, :4].sum(2) - OWNI[f][:, :, 4]) / np.maximum(np.abs(OWNI[f][:, :, 4]), 1e-300) * (OWNI[f][:, :, 4] != 0))) for f in FOOTS)
    check("KA-K4b independent own bands at amplitude 1 sum to the independent law cells, 1e-10 relative", d4b < 1e-10, f"max {d4b:.1e}")

    # ---- REFERENCE (copied from ko2.py: own_cells' law cell, KO1's 24-node quadrature in R^2), used only for KA-K4c
    XGr, WGr = np.polynomial.legendre.leggauss(24); R3r = (3.0 * MPC) ** 2
    def ko2_law_cells(Mg_arr, a0):
        out = np.zeros((len(Mg_arr), NBIN))
        for b in range(NBIN):
            t_lo = GN * Mg_arr / EDG[b + 1]; t_hi = np.minimum(GN * Mg_arr / EDG[b], R3r); ok = t_hi > t_lo
            t = t_lo[:, None] + (t_hi - t_lo)[:, None] * (XGr[None, :] + 1) / 2
            g = GN * Mg_arr[:, None] / t
            out[:, b] = np.where(ok, ((0.5 + np.sqrt(0.25 + a0 / g)) * g * WGr[None, :]).sum(1) / 2, 0.0)
        return out
    d4c = 0.0
    for f in FOOTS:
        ref = ko2_law_cells(MG, AZERO[f]); msk = WWt > 0
        d4c = max(d4c, float(np.max(np.abs(OWNI[f][:, :, 4][msk] / ref[msk] - 1))))
    check("KA-K4c independent law cells equal KO2's (KO1's) law cells to 1e-7 relative where WW > 0", d4c < 1e-7, f"max {d4c:.1e}")

# ---- classes: thresholds by the tie rule, pool from the catalogue
from astropy.io import fits
with fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True) as h1, fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True) as h2:
    rmag = np.array(h1[1].data["MAG_AUTO_CALIB"], dtype=float); zph = np.array(h1[1].data["zphot_ANNz2"], dtype=float)
    lm = np.array(h2[1].data["MASS_MED"], dtype=float) + 0.15
pool_m = lm[(rmag < 20) & (zph >= 0.02) & (zph <= 0.8) & np.isfinite(lm) & (lm > 7)]
del rmag, zph, lm
wsum = WWt.sum(1)
THRI = {}
for t in (0, 1):
    sel = TYP == t; o = np.argsort(LOGM[sel], kind="mergesort"); vals = LOGM[sel][o]; cw = np.cumsum(wsum[sel][o])
    med = float(vals[np.argmax(cw >= 0.5 * cw[-1])])
    nxt = float(np.min(pool_m[pool_m > med]))
    THRI[t] = 0.5 * (med + nxt)
KO2 = json.load(open(KO2J))
if not MUT:
    d4d = max(abs(THRI[0] - KO2["thresholds"]["late"]), abs(THRI[1] - KO2["thresholds"]["early"]))
    check("KA-K4d independent class thresholds equal ko2.json's to 1e-9", d4d < 1e-9, f"late {THRI[0]:.6f}, early {THRI[1]:.6f}; max deviation {d4d:.1e}")
CLASS = np.where(TYP == 1, 2, 0) + (LOGM >= np.where(TYP == 1, THRI[1], THRI[0])).astype(int)
CN = ["late-low", "late-high", "early-low", "early-high", "giant"]

# ---- design by names: parameter j = 3 c + {centre 0, inner 1, ext 2}
BANDS_NB = ["centre", "inner", "middle", "outer", "far"]
EXT_NB = ["middle", "outer"] + ([] if MUT else ["far"])
def design_rows(ids, f, Xnb):
    """(n, 13, 15) design columns for lenses ids: own (lens class) + neighbours (all 5 classes), tied."""
    n = len(ids); A = np.zeros((n, NBIN, 15)); own = OWNI[f][ids]
    for c in range(5):
        nb = lambda B: Xnb[:, :, 5 * c + BANDS_NB.index(B)]
        A[:, :, 3 * c + 0] = nb("centre"); A[:, :, 3 * c + 1] = nb("inner")
        A[:, :, 3 * c + 2] = sum(nb(B) for B in EXT_NB)
    for c in range(4):
        is_c = (CLASS[ids] == c)[:, None]
        A[:, :, 3 * c + 0] += np.where(is_c, own[:, :, 0], 0.0)
        A[:, :, 3 * c + 1] += np.where(is_c, own[:, :, 1], 0.0)
        A[:, :, 3 * c + 2] += np.where(is_c, own[:, :, 2] + own[:, :, 3], 0.0)
    return A

def fit(f, which):
    X = (np.memmap(os.path.join(CACHE, f"ko2_X230_{f}.f32"), dtype=np.float32, mode="r", shape=(NLENS, NBIN, 25)) if which == "primary"
         else np.memmap(os.path.join(CACHE, f"ko2_X115_{f}.f64"), dtype=np.float64, mode="r", shape=(NLENS, NBIN, 25)))
    Rf = []
    for p in range(NPATCH):
        ids = np.flatnonzero(PATCH == p)
        A = design_rows(ids, f, np.asarray(X[ids], dtype=np.float64))
        w = WWt[ids]; keep = w > 0
        sw = np.sqrt(w[keep])
        rows = np.concatenate([A[keep] * sw[:, None], (4.0 * GN * WGt[ids][keep] / w[keep] * sw)[:, None]], axis=1)   # (rows, 16)
        Rf.append(np.linalg.qr(rows, mode="r"))
    def solve_from(Rlist):
        Rr = np.linalg.qr(np.concatenate(Rlist, 0), mode="r")
        return np.linalg.solve(Rr[:15, :15], Rr[:15, 15])     # back-substitution via a general solve on the triangle
    a = solve_from(Rf)
    al = np.array([solve_from(Rf[:p] + Rf[p + 1:]) for p in range(NPATCH)])
    return a, al
def jackknife_sd(xl):
    xl = np.asarray(xl, dtype=float); n = len(xl)
    return float(np.sqrt((n - 1) / n * np.sum((xl - xl.mean(0)) ** 2, axis=0))) if xl.ndim == 1 else np.sqrt((n - 1) / n * np.sum((xl - xl.mean(0)) ** 2, axis=0))

RES = dict(lane="K3B1", route="ii-a", criteria_sha256="1138f6acff30fa2e2a6289fd24ab395186d08647928e7426b7d1e76c1f56c5df", foot={})
TOL = 1e-4
for f in FOOTS:
    lawc = OWNI[f][:, :, 4]
    wcls = np.array([float(np.sum(WWt[CLASS == c] * lawc[CLASS == c] ** 2)) for c in range(4)])
    RES["foot"][f] = {}
    for which, key in (("primary", "primary"), ("B1", "B1 window 115")):
        if MUT and which == "B1":
            continue
        a, al = fit(f, which); s = jackknife_sd(al)
        ref = KO2["foot"][f]["fits"][key]
        out = dict(a=a.tolist(), s=s.tolist(), R={})
        da = float(np.max(np.abs(a - np.array(ref["a"])) / np.maximum(1.0, np.abs(np.array(ref["a"])))))
        dR = dS = 0.0
        for t, tn in ((0, "late"), (1, "early")):
            W = wcls[2 * t:2 * t + 2] / wcls[2 * t:2 * t + 2].sum()
            ie = [3 * (2 * t) + 2, 3 * (2 * t + 1) + 2]; ii = [3 * (2 * t) + 1, 3 * (2 * t + 1) + 1]
            R = float(W @ a[ie] / (W @ a[ii])); Rl = (al[:, ie] @ W) / (al[:, ii] @ W); sR = jackknife_sd(Rl)
            out["R"][tn] = dict(R=R, s_jk=sR, ko2_R=ref["R"][tn]["R"], ko2_s_jk=ref["R"][tn]["s_jk"],
                                dR=R - ref["R"][tn]["R"], ds=sR - ref["R"][tn]["s_jk"])
            dR = max(dR, abs(R - ref["R"][tn]["R"])); dS = max(dS, abs(sR - ref["R"][tn]["s_jk"]))
            P(f"  {f:9s} {which:7s} {tn:5s}: R {R:.6f} (ko2 {ref['R'][tn]['R']:.6f}, diff {R - ref['R'][tn]['R']:+.1e}); s_jk {sR:.6f} (ko2 {ref['R'][tn]['s_jk']:.6f}, diff {sR - ref['R'][tn]['s_jk']:+.1e})")
        out["max_da"] = da; out["max_dR"] = dR; out["max_ds"] = dS
        ok = da <= TOL and dR <= TOL and dS <= TOL
        out["agrees"] = bool(ok)
        RES["foot"][f][which] = out
        if MUT:
            check(f"TW3 {f} {which}: the second build with the far band left out must FAIL the tolerance", not ok, f"max |da| {da:.2e}, |dR| {dR:.2e}, |ds| {dS:.2e} -> {'agrees (twin does not bite)' if ok else 'disagrees (twin bites)'}")
        else:
            P(f"  {f} {which}: max |Delta a| / max(1,|a|) {da:.2e}; max |Delta R| {dR:.2e}; max |Delta s_jk| {dS:.2e} -> {'WITHIN' if ok else 'OUTSIDE'} the frozen tolerance 1e-4")
        P(f"  [{time.time() - T0:.0f} s]")
RES["checks"] = CHK
RES["thresholds"] = THRI
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass  [{time.time() - T0:.0f} s]")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, f"k3b1_second_build{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"k3b1_second_build{TAG}.out"), "w").write("\n".join(OUT) + "\n")
