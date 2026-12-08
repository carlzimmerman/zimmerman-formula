#!/usr/bin/env python3
"""KO3 KA-R2 / KA-R5 / TW1 (FROZEN_CRITERIA.md sha256 34f9a58080..., sections 5 and 8): a COPY of K3B1's k3b1_columns.py
(closure_2026_11_30/K3B1_ko2_instrument_known_answer/), unchanged in its pair search, kernel and line. Changes, and only these:
--cache <dir> names the column set compared (KO3's repaired or KO2-table build); --seed 7301 draws K3B1's 40 lenses, --seed 7303
draws 40 fresh ones as K3B1 drew them (20 late, 20 early, none of the 7301 set); KA-K5a is replaced by KA-R5 (the reference
kernel at delta 1e-4, 1e-5, 1e-6: ratios of deviations in [7, 13], dev(1e-6) <= 1e-4); --twin labels the TW1 run (unrepaired
columns must FAIL). Outputs ko3_kar2_<label>.json / .out.
K3B1's docstring follows.
K3B1 route (ii-b): independent neighbour columns for 40 lenses, against KO2's cached columns (CRITERIA.md section 5).

Independent of ko2.py's neighbour pass: pool rebuilt from the catalogue by KO2's stated cuts; comoving distances by adaptive
quadrature of 1/E(z); separations by the haversine formula; pairs by brute force over the whole pool; the five shuffles by
KO2's stated permutation definition (default_rng(52 + s).permutation over lens order). Kernel: the band's projected mass
inside a circle about the lens, in lens-centred polar coordinates, band edges solved exactly in azimuth, radial integral split
at every edge crossing with a cosine-mapped Gauss-Legendre rule; cell value from the mass function by integration by parts;
the centre point in closed form.

Run:  KO2_CACHE=<cache dir> python3 -I -B k3b1_columns.py [--mutate]   -> k3b1_columns.json / .out  (TW4: _MUTATE)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, time
import numpy as np
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
KO2J = os.path.join(REPO, "closure_2026_11_09", "KO2_kids_own_field_by_type", "ko2.json")
CACHE = sys.argv[sys.argv.index("--cache") + 1]
SEED = int(sys.argv[sys.argv.index("--seed") + 1]); assert SEED in (7301, 7303)
TWIN = "--twin" in sys.argv
LABEL = sys.argv[sys.argv.index("--label") + 1]
MUT = False
TAG = "_" + LABEL
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

GN = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22; CL = 2.998e8; H0 = 70e3 / MPC
AZ = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FT = ["canonical", "alt"]
NBIN = 13; NSH = 5; WINS = (230.0, 115.0)
KO2 = json.load(open(KO2J))

def Dl(g, a0): return 0.5 * g + np.sqrt(0.25 * g * g + g * a0)
def Ql(g, a0): return 0.5 * g + 0.5 * np.sqrt(g * (g + 4.0 * a0)) + 2.0 * a0 * np.arcsinh(np.sqrt(g / (4.0 * a0)))

PLW = np.load(os.path.join(DATA, "cfg110_perlens.npz")); EDG = PLW["gbar_edges"]; e0 = EDG[0]; e13 = EDG[13]
def Sx(x, a0):
    """4 G Sigma of the law at distance x (units l = sqrt(G M / e0)) from its galaxy."""
    g = e0 / (x * x); return Ql(g, a0) - Dl(g, a0)
XE = np.sqrt(e0 / EDG)
BANDS = [(XE[13], XE[7]), (XE[7], XE[4]), (XE[4], XE[0]), (XE[0], np.inf)]    # inner, middle, outer, far
MUC = {f: math.pi * e0 * float(Ql(e13, AZ[f])) / e13 for f in FT}           # centre point: 4 G M_c / l^2

XT, WT = np.polynomial.legendre.leggauss(24)
XR, WR = np.polynomial.legendre.leggauss(24)
def band_cells(redges, delta, x1, x2, a0):
    """cell values (13,) of one band seen from a lens at separation delta, cells between consecutive redges (decreasing)."""
    rmax = redges[0]
    bps = {0.0, rmax}
    for xe in (x1, x2):
        if np.isfinite(xe):
            for v in (abs(delta - xe), delta + xe):
                if 0 < v < rmax: bps.add(v)
    for v in redges:
        if 0 < v < rmax: bps.add(float(v))
    bps = np.array(sorted(bps))
    a, b = bps[:-1], bps[1:]
    u = (XR + 1) / 2                                    # cosine map: rho = a + (b - a)(1 - cos(pi u))/2
    t = (1 - np.cos(np.pi * u)) / 2; dt = np.pi / 2 * np.sin(np.pi * u) * WR / 2
    rho = a[:, None] + (b - a)[:, None] * t[None, :]; w = (b - a)[:, None] * dt[None, :]
    rho = rho.ravel(); w = w.ravel()
    # azimuth limits: x in [x1, x2)  <=>  cos(theta) in (c2, c1]
    c1 = (rho ** 2 + delta ** 2 - x1 ** 2) / (2 * rho * delta)
    th1 = np.arccos(np.clip(c1, -1, 1))
    if np.isfinite(x2):
        c2 = (rho ** 2 + delta ** 2 - x2 ** 2) / (2 * rho * delta); th2 = np.arccos(np.clip(c2, -1, 1))
    else:
        th2 = np.full_like(rho, np.pi)
    span = np.maximum(th2 - th1, 0.0)
    th = th1[:, None] + span[:, None] * (XT[None, :] + 1) / 2
    x = np.sqrt(np.maximum(rho[:, None] ** 2 + delta ** 2 - 2 * rho[:, None] * delta * np.cos(th), 1e-300))
    integ = (Sx(x, a0) * WT[None, :]).sum(1) * span / 2
    f = 2 * rho * integ                                       # d mu / d rho
    seg = np.repeat(np.arange(len(a)), len(XR))
    segM = np.bincount(seg, weights=f * w, minlength=len(a)); segL = np.bincount(seg, weights=np.log(np.maximum(rho, 1e-300)) * f * w, minlength=len(a))
    cumM = np.concatenate([[0.0], np.cumsum(segM)]); cumL = np.concatenate([[0.0], np.cumsum(segL)])
    def at(r):
        i = int(np.searchsorted(bps, r)); assert abs(bps[i] - r) <= 1e-12 * max(r, 1e-30), (bps[i], r)
        return cumM[i], cumL[i]
    out = np.zeros(NBIN)
    for k in range(NBIN):
        rhi, rlo = redges[k], redges[k + 1]
        if rhi <= rlo * (1 + 1e-12):
            continue
        Mh, Lh = at(rhi); Ml, Llo = at(rlo)
        num = 2 * Mh * math.log(rhi) - 2 * Ml * math.log(rlo) - 2 * (Lh - Llo) - (Mh - Ml)
        out[k] = num / (math.pi * (rhi * rhi - rlo * rlo))
    return out
def centre_cells(redges, delta, mu):
    out = np.zeros(NBIN)
    for k in range(NBIN):
        rhi, rlo = redges[k], redges[k + 1]
        if rhi <= rlo * (1 + 1e-12) or rhi <= delta:
            continue
        num = 2 * mu * math.log(rhi / max(rlo, delta)) - (mu if rlo < delta else 0.0)
        out[k] = num / (math.pi * (rhi * rhi - rlo * rlo))
    return out

# ------------------------------------------------------------------ KA-K5 (model only)
if not TWIN and SEED == 7301:
    a0 = AZ["canonical"]
    red = np.array([20.0, 8.0, 3.0, 1.0, 0.6, 0.3, 0.1, 0.05, 0.03, 0.02, 0.015, 0.012, 0.011, 0.0105])
    def conc_cell(x1, x2, rhi, rlo):
        mu = lambda r: integrate.quad(lambda x: 2 * math.pi * x * float(Sx(x, a0)), x1, min(r, x2), epsrel=1e-12, limit=200)[0] if r > x1 else 0.0
        inner = integrate.quad(lambda r: 2 * mu(r) / r, rlo, rhi, points=[p for p in (x1, x2) if rlo < p < rhi], epsrel=1e-10, limit=200)[0]
        return (inner - (mu(rhi) - mu(rlo))) / (math.pi * (rhi ** 2 - rlo ** 2))
    devs = {}
    refs = [np.array([conc_cell(x1, x2, red[k], red[k + 1]) for k in range(NBIN)]) for (x1, x2) in BANDS[:3]]
    for dlt in (1e-4, 1e-5, 1e-6):
        devs[dlt] = max(float(np.max(np.abs(band_cells(red, dlt, x1, x2, a0) - ref)) / np.max(np.abs(ref))) for (x1, x2), ref in zip(BANDS[:3], refs))
    r1, r2 = devs[1e-4] / devs[1e-5], devs[1e-5] / devs[1e-6]
    check("KA-R5 reference kernel offset is O(delta): dev(1e-4)/dev(1e-5) and dev(1e-5)/dev(1e-6) in [7, 13]; dev(1e-6) <= 1e-4",
          7 <= r1 <= 13 and 7 <= r2 <= 13 and devs[1e-6] <= 1e-4, f"dev {devs[1e-4]:.3e}, {devs[1e-5]:.3e}, {devs[1e-6]:.3e}; ratios {r1:.2f}, {r2:.2f}")
    # (b) total mass of the three finite bands inside a circle of radius 50 about a neighbour at delta 0.3
    k5b = 0.0
    for (x1, x2) in BANDS[:3]:
        tot = integrate.quad(lambda x: 2 * math.pi * x * float(Sx(x, a0)), x1, x2, epsrel=1e-13, limit=200)[0]
        # mu(50) from the radial machinery: one cell [50, 49.999] -> reuse internals through a two-edge call
        bps_cells = np.array([50.0] + [49.0] * 13)
        rr = np.array(sorted({0.0, 50.0, abs(0.3 - x1), 0.3 + x1, abs(0.3 - x2), 0.3 + x2}))
        u = (XR + 1) / 2; t = (1 - np.cos(np.pi * u)) / 2; dt = np.pi / 2 * np.sin(np.pi * u) * WR / 2
        tot_m = 0.0
        for aa, bb in zip(rr[:-1], rr[1:]):
            rho = aa + (bb - aa) * t; w = (bb - aa) * dt
            c1 = (rho ** 2 + 0.09 - x1 ** 2) / (0.6 * rho); c2 = (rho ** 2 + 0.09 - x2 ** 2) / (0.6 * rho)
            th1 = np.arccos(np.clip(c1, -1, 1)); th2 = np.arccos(np.clip(c2, -1, 1)); span = np.maximum(th2 - th1, 0)
            th = th1[:, None] + span[:, None] * (XT[None, :] + 1) / 2
            x = np.sqrt(np.maximum(rho[:, None] ** 2 + 0.09 - 0.6 * rho[:, None] * np.cos(th), 1e-300))
            tot_m += float((2 * rho * (Sx(x, a0) * WT[None, :]).sum(1) * span / 2 * w).sum())
        k5b = max(k5b, abs(tot_m / tot - 1))
    check("KA-K5b mass of each finite band inside a circle of radius 50 l (delta 0.3 l) equals its total mass, 1e-6 relative", k5b < 1e-6, f"max {k5b:.1e}")
    k5c = 0.0
    for dl in (0.02, 0.4, 2.5):
        tab = centre_cells(red, dl, 1.0)
        for k in range(NBIN):
            rhi, rlo = red[k], red[k + 1]
            inner = integrate.quad(lambda r: 2 * (1.0 if r > dl else 0.0) / r, rlo, rhi, points=[dl] if rlo < dl < rhi else None, epsrel=1e-12)[0]
            ring = 1.0 if rlo < dl < rhi else 0.0
            ref = (inner - ring) / (math.pi * (rhi ** 2 - rlo ** 2))
            k5c = max(k5c, abs(tab[k] - ref) / max(abs(ref), 1e-30) if ref != 0 else abs(tab[k]))
    check("KA-K5c centre-point cells against direct numerical integration, 1e-8", k5c < 1e-8, f"max {k5c:.1e}")

# ------------------------------------------------------------------ pool and lenses (independent)
from astropy.io import fits
with fits.open(os.path.join(DATA, "KiDS_DR4_brightsample.fits"), memmap=True) as h1, fits.open(os.path.join(DATA, "KiDS_DR4_brightsample_LePhare.fits"), memmap=True) as h2:
    d1, d2 = h1[1].data, h2[1].data
    rmag = np.array(d1["MAG_AUTO_CALIB"], float); zph = np.array(d1["zphot_ANNz2"], float)
    ra = np.array(d1["RAJ2000"], float); dec = np.array(d1["DECJ2000"], float)
    lm = np.array(d2["MASS_MED"], float) + 0.15; ur = np.array(d2["MAG_ABS_u"], float) - np.array(d2["MAG_ABS_r"], float)
sel = (rmag < 20) & (zph >= 0.02) & (zph <= 0.8) & np.isfinite(lm) & (lm > 7)
pra, pdec, pz, pm, pur = np.radians(ra[sel]), np.radians(dec[sel]), zph[sel], lm[sel], ur[sel]
del rmag, zph, ra, dec, lm, ur, d1, d2
NPOOL = len(pz)
zg = np.linspace(0, 0.85, 1701)
chig = np.array([integrate.quad(lambda z: 1 / math.sqrt(0.3 * (1 + z) ** 3 + 0.7), 0, zz, epsrel=1e-12)[0] for zz in zg]) * CL / H0 / MPC
from scipy.interpolate import CubicSpline
chi_of = CubicSpline(zg, chig)
pchi = chi_of(pz)
pmg = 10 ** pm * (1 + 10 ** (-0.69 * pm + 6.63))
pell = np.sqrt(GN * pmg * MSUN / e0) / MPC
THR = {0: KO2["thresholds"]["late"], 1: KO2["thresholds"]["early"]}
ptyp = (pur > 2.0).astype(int)
pgrp = np.where(pm >= 11.0, 4, 2 * ptyp + (pm >= np.where(ptyp == 1, THR[1], THR[0])).astype(int))
L = np.load(os.path.join(DATA, "lr_lenses.npz"))
NL = len(L["z"]); ltyp = L["typ"]; lz = L["z"]; lra = np.radians(L["ra"]); ldec = np.radians(L["dec"]); lMg = L["Mgal"] * MSUN
lchi_rec = L["chi"]
rng = np.random.default_rng(7301)
PICK = np.concatenate([rng.choice(np.flatnonzero(ltyp == 0), 20, replace=False), rng.choice(np.flatnonzero(ltyp == 1), 20, replace=False)])
if SEED == 7303:
    ex = set(PICK.tolist()); rng = np.random.default_rng(7303)
    PICK = np.concatenate([rng.choice(np.array([i for i in np.flatnonzero(ltyp == t) if i not in ex]), 20, replace=False) for t in (0, 1)])
PERM = [np.random.default_rng(52 + s).permutation(NL) for s in range(NSH)]
# pool rows of every lens that is queried (the 40 and the 200 borrowed positions)
need = np.unique(np.concatenate([PICK] + [PERM[s][PICK] for s in range(NSH)]))
key = {}
for i in need:
    m = np.flatnonzero((np.abs(pra - lra[i]) < 1e-12) & (np.abs(pdec - ldec[i]) < 1e-12))
    key[i] = int(m[0]) if len(m) == 1 else -1
okk = all(key[i] >= 0 for i in need) and all(abs(pm[key[i]] - L["logM"][i]) < 1e-12 and (pur[key[i]] > 2.0) == (ltyp[i] == 1) for i in need)
if not MUT:
    check("KA-K6 the queried lenses' pool rows found by position with equal log M* and type; pool size equals KO2's", okk and NPOOL == sum(KO2["classes"]["pool"].values()), f"{len(need)} lenses; pool {NPOOL:,} (ko2.json pool classes sum {sum(KO2['classes']['pool'].values()):,})")
P(f"lenses picked (rng {SEED}): {len(PICK)}; max |chi_quad - chi_record| over them {np.max(np.abs(chi_of(lz[PICK]) - lchi_rec[PICK])):.2e} Mpc  [{time.time() - T0:.0f} s]")

def hav(ra1, de1, ra2, de2):
    return 2 * np.arcsin(np.sqrt(np.sin((de2 - de1) / 2) ** 2 + np.cos(de1) * np.cos(de2) * np.sin((ra2 - ra1) / 2) ** 2))

def columns(i, qi):
    """for lens i queried at lens qi's position (qi = i for real): {W: (13, 25, 2)} values and |values| sums."""
    chi_i = float(chi_of(lz[i])); DA = chi_i / (1 + lz[i])
    dfac = chi_i if MUT else DA
    Rh = min(3.0, math.sqrt(GN * lMg[i] / e0) / MPC); dmax = Rh + 2.0
    RE = np.minimum(np.sqrt(GN * lMg[i] / EDG[:14]) / MPC, 3.0)
    th = hav(lra[qi], ldec[qi], pra, pdec)
    d = th * dfac
    dchi = np.abs(pchi - chi_i)
    cand = np.flatnonzero((d >= 0.005) & (d < dmax) & (dchi < max(WINS)))
    cand = cand[cand != key[qi]]
    val = {W: np.zeros((NBIN, 25, 2)) for W in WINS}; ab = {W: np.zeros((NBIN, 25, 2)) for W in WINS}
    for j in cand:
        ell = pell[j]; red = RE / ell; dl = d[j] / ell; gidx = 5 * pgrp[j]
        for fi, f in enumerate(FT):
            ks = [centre_cells(red, dl, MUC[f])] + [band_cells(red, dl, x1, x2, AZ[f]) for (x1, x2) in BANDS]
            for B, kk in enumerate(ks):
                for W in WINS:
                    if dchi[j] < W:
                        val[W][:, gidx + B, fi] += kk; ab[W][:, gidx + B, fi] += np.abs(kk)
    return val, ab, len(cand)

X230 = {f: np.memmap(os.path.join(CACHE, f"ko2_X230_{f}.f32"), dtype=np.float32, mode="r", shape=(NL, NBIN, 25)) for f in FT}
X115 = {f: np.memmap(os.path.join(CACHE, f"ko2_X115_{f}.f64"), dtype=np.float64, mode="r", shape=(NL, NBIN, 25)) for f in FT}
RES = dict(lane="KO3", route="KA-R2 (K3B1 ii-b copied)", criteria_sha256="34f9a5808012524d60ff2f4f495ec683695a4ffe864487df6cebf9065bfce509", cache=os.path.basename(os.path.normpath(CACHE)), seed=SEED, twin=TWIN, lenses=[int(i) for i in PICK], per_lens=[])
worst = {(W, f): 0.0 for W in WINS for f in FT}; nout = {(W, f): 0 for W in WINS for f in FT}; npairs = 0
worst_by_type = {(W, f, t): 0.0 for W in WINS for f in FT for t in (0, 1)}
for n_, i in enumerate(PICK):
    v_r, a_r, np_r = columns(i, i); npairs += np_r
    v_s = {W: np.zeros((NBIN, 25, 2)) for W in WINS}; a_s = {W: np.zeros((NBIN, 25, 2)) for W in WINS}
    for s in range(NSH):
        vv, aa, nps = columns(i, PERM[s][i]); npairs += nps
        for W in WINS:
            v_s[W] += vv[W] / NSH; a_s[W] += aa[W] / NSH
    rec = dict(lens=int(i), type=int(ltyp[i]), pairs_real=int(np_r))
    for W in WINS:
        for fi, f in enumerate(FT):
            Xi = v_r[W][:, :, fi] - v_s[W][:, :, fi]
            Sc = a_r[W][:, :, fi] + a_s[W][:, :, fi]
            Xc = np.asarray((X230 if W == 230.0 else X115)[f][i], dtype=np.float64)
            tol = 0.01 * Sc + 0.003 * Sc.max(0, keepdims=True)
            dev = np.abs(Xi - Xc)
            bad = dev > tol
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(Sc > 0, dev / Sc, np.where(dev > 0, np.inf, 0.0))
            worst[(W, f)] = max(worst[(W, f)], float(np.max(ratio))); nout[(W, f)] += int(bad.sum())
            worst_by_type[(W, f, int(ltyp[i]))] = max(worst_by_type[(W, f, int(ltyp[i]))], float(np.max(ratio)))
            rec[f"{int(W)}_{f}"] = dict(outside=int(bad.sum()), max_dev_over_S=float(np.max(ratio)))
    RES["per_lens"].append(rec)
    if n_ % 5 == 0:
        P(f"  lens {n_ + 1} / {len(PICK)} (index {i}, type {ltyp[i]}, real pairs {np_r}); outside so far {dict((f'{int(k[0])} {k[1]}', v) for k, v in nout.items())}  [{time.time() - T0:.0f} s]")
P("")
allok = True
for W in WINS:
    for f in FT:
        ok = nout[(W, f)] == 0; allok &= ok
        P(f"  window {int(W)} Mpc, {f}: entries outside the line {nout[(W, f)]} of {len(PICK) * NBIN * 25}; largest |X_indep - X_cache| / S {worst[(W, f)]:.2e} "
          f"(late {worst_by_type[(W, f, 0)]:.2e}, early {worst_by_type[(W, f, 1)]:.2e})")
RES["outside"] = {f"{int(k[0])}_{k[1]}": v for k, v in nout.items()}; RES["worst_over_S"] = {f"{int(k[0])}_{k[1]}": v for k, v in worst.items()}
RES["pairs_evaluated"] = npairs
if TWIN:
    check("TW1 (unrepaired instrument) must FAIL the column comparison", not allok, f"{'all within (twin does not bite)' if allok else 'entries outside (twin bites)'}; outside {RES['outside']}")
else:
    check(f"KA-R2 independent columns of 40 lenses (rng {SEED}) within KO2's kernel line, both windows, both footings", allok, f"outside {RES['outside']}")
RES["checks"] = CHK
P(f"\nchecks: {sum(CHK.values())} of {len(CHK)} pass; pairs evaluated {npairs:,}  [{time.time() - T0:.0f} s]")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, f"ko3_kar2{TAG}.json"), "w"), indent=1)
open(os.path.join(HERE, f"ko3_kar2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
