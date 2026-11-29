#!/usr/bin/env python3
"""MLE2 (FROZEN_CRITERIA.md): the mechanism's KiDS lensing. Law inside the energy edge R_e, NFW envelope outside, through ILC1's
pipeline (exec of ilc1.py's pre-run part, unchanged). Usage: nice -n 10 python3 -I -B mle2.py  -> mle2.out / .json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, glob, time
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EV = os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence")
src = open(os.path.join(EV, "ilc1.py")).read().split("# ---------------------------------------------------------------- run")[0]
src = src.replace('os.path.dirname(os.path.abspath(__file__))', repr(EV))
MYDIR = HERE
exec(src)                                         # defines G, Msun, kpc, A0, nodes, cellmean, stack, fit, law_cells, lcdm_cells, nfw_ds, ...
OUT.clear()
HERE = MYDIR
from scipy.interpolate import RegularGridInterpolator as RGI
T0 = time.time()
LOG = []
def Q(s): print(s, flush=True); LOG.append(s)
Q(f"MLE2 criteria sha256 {open(os.path.join(HERE, 'FROZEN_SHA256.txt')).read().split()[0]}")
dm = lambda x: 2 * x / math.sqrt(1 + 4 * x * x); hfun = lambda x: (math.sqrt(1 + 4 * x * x) - 1) / 2
# ---- table 1: the law's halo truncated at X_e, 4 G DS / a0
XL = np.logspace(-3, 3.5, 240); XE = np.logspace(-0.5, 3.0, 48)
TL = np.zeros((XL.size, XE.size))
for j, Xe in enumerate(XE):
    for i, X in enumerate(XL):
        if X >= Xe:
            TL[i, j] = 4 * hfun(Xe) / (math.pi * X * X); continue
        umax = math.sqrt(Xe * Xe - X * X)
        sig = quad(lambda u: dm(math.sqrt(X * X + u * u)) / (2 * math.pi * (X * X + u * u)), 0, umax, limit=200)[0]
        outer = quad(lambda x: dm(x) * (1 - math.sqrt(max(0.0, 1 - X * X / (x * x)))), X, Xe, limit=200)[0]
        TL[i, j] = 4 * ((hfun(X) + outer) / (math.pi * X * X) - sig)
fTL = RGI((np.log(XL), np.log(XE)), TL, bounds_error=False, fill_value=None)
# ---- table 2: NFW inner sphere r < b (units r_s, rho_s): DeltaSigma / (rho_s r_s)
rho = lambda x: 1 / (x * (1 + x) ** 2); M3 = lambda x: 4 * math.pi * (math.log(1 + x) - x / (1 + x))
YN = np.logspace(-3, 2.5, 240); BN = np.logspace(-3, 1.5, 48)
TN = np.zeros((YN.size, BN.size))
for j, b in enumerate(BN):
    for i, yv in enumerate(YN):
        if yv >= b:
            TN[i, j] = M3(b) / (math.pi * yv * yv); continue
        umax = math.sqrt(b * b - yv * yv)
        sig = 2 * quad(lambda u: rho(math.sqrt(yv * yv + u * u)), 0, umax, limit=200)[0]
        m2 = M3(yv) + quad(lambda x: 4 * math.pi * x * x * rho(x) * (1 - math.sqrt(max(0.0, 1 - yv * yv / (x * x)))), yv, b, limit=200)[0]
        TN[i, j] = m2 / (math.pi * yv * yv) - sig
fTN = RGI((np.log(YN), np.log(BN)), TN, bounds_error=False, fill_value=None)
Q(f"tables built in {time.time() - T0:.0f} s")
# ---- edge per lens: x_e (1 + h(x_e)) = R_ta / r_M, R_ta from XJ1's law-off zero-velocity radius
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface", "shells")
def rta_interp(fo):
    files = glob.glob(os.path.join(XJ, f"xj1_shells_{fo}_M*.json")); ms = []; tabs = []
    zg = np.linspace(0.0, 1.0, 41)
    for p in files:
        lM = float(os.path.basename(p).split("_M")[1][:-5]); s = np.array(json.load(open(p))["series"])
        z = s[:, 1]; rt = s[:, 3]; o = np.argsort(z); ms.append(lM); tabs.append(np.interp(zg, z[o], rt[o]))
    o = np.argsort(ms); ms = np.array(ms)[o]; tabs = np.array(tabs)[o]
    return RGI((ms, zg), tabs, bounds_error=False, fill_value=None)
def solve_xe(xt):
    lo = np.full_like(xt, 1e-3); hi = xt.copy()
    for _ in range(80):
        m = 0.5 * (lo + hi); f = m * (1 + (np.sqrt(1 + 4 * m * m) - 1) / 2) - xt
        lo = np.where(f < 0, m, lo); hi = np.where(f < 0, hi, m)
    return 0.5 * (lo + hi)
lMb_all = np.log10(Mg / Msun)
# ---- mechanism cells
def mech_cells(mask, fo, shmr, shift, w2h, edge_scale=1.0, no_law=False, no_trunc=False):
    a0 = A0[fo]; R, ok = nodes(Mg[mask]); z = zl[mask]; Mb_ = Mg[mask]
    rM = np.sqrt(G * Mb_ / a0)
    Rta = rta_interp(fo)(np.column_stack([np.clip(lMb_all[mask], 6.5, 12.0), np.clip(z, 0, 1)])) * kpc * edge_scale
    xe = solve_xe(Rta / rM); Re = xe * rM
    Xs = shmr                                                  # MLE2: 'shmr' slot carries X_s
    target = Xs * Mb_
    lo = np.full(len(z), 9.0); hi = np.full(len(z), 15.5)
    for _ in range(60):
        lm = 0.5 * (lo + hi); M2 = 10 ** lm * Msun; cc = c_dm14(10 ** lm, z)
        r2 = (3 * M2 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); rsx = r2 / cc
        mu = lambda x: np.log(1 + x) - x / (1 + x)
        Min = M2 * mu(Rta / rsx) / mu(cc)
        lo = np.where(Min < target, lm, lo); hi = np.where(Min < target, hi, lm)
    lMh = 0.5 * (lo + hi); M200 = 10 ** lMh * Msun; c = c_dm14(10 ** lMh, z)
    nuv = 1.686 / (sigmaM(10 ** lMh) * growth(z)); bias = np.array([tinker_bias(v) for v in nuv])
    r200 = (3 * M200 / (4 * math.pi * 200 * rho_c(z))) ** (1 / 3); rs = r200 / c
    dch = (200 / 3) * c ** 3 / (np.log(1 + c) - c / (1 + c)); kk = rs * dch * rho_c(z)
    n = mask.sum(); f = np.empty(R.shape)
    for i0 in range(0, n, 3000):
        sl = slice(i0, min(i0 + 3000, n)); Rr = R[sl]; sh = Rr.shape; m_ = sh[1] * sh[2]
        env = nfw_ds(Rr.ravel(), np.repeat(M200[sl], m_), np.repeat(c[sl], m_), np.repeat(z[sl], m_)).reshape(sh)
        if not no_trunc:
            yv = (Rr / rs[sl, None, None]).ravel(); bv = np.repeat(Re[sl] / rs[sl], m_)
            tin = fTN(np.column_stack([np.log(np.clip(yv, YN[0], YN[-1])), np.log(np.clip(bv, BN[0], BN[-1]))])).reshape(sh)
            tin = np.where(np.repeat(Re[sl] / rs[sl], m_).reshape(sh) < BN[0], 0.0, tin)
            env = env - kk[sl, None, None] * tin
        law = 0.0
        if not no_law:
            Xv = (Rr / rM[sl, None, None]).ravel(); Xev = np.repeat(xe[sl], m_)
            law = a0 / (4 * G) * fTL(np.column_stack([np.log(np.clip(Xv, XL[0], XL[-1])), np.log(np.clip(Xev, XE[0], XE[-1]))])).reshape(sh)
        f[sl] = env + law + Mb_[sl, None, None] / (math.pi * Rr ** 2)
    if w2h: f += w2h * ds2h(R, z[:, None, None], bias[:, None, None])
    return cellmean(4 * G * f, ok), dict(Re_kpc_med=float(np.median(Re / kpc)), xe_med=float(np.median(xe)), lMh_med=float(np.median(lMh)))
def fitcols(D, C, M, cols):
    cc = np.array(cols); Ci = np.linalg.inv(C[np.ix_(cc, cc)]) * ((NPAT - len(cc) - 2) / (NPAT - 1))
    d, m = D[cc], M[cc]; A = float(m @ Ci @ d / (m @ Ci @ m)); r = d - A * m
    return A, float(r @ Ci @ r), float(1 / math.sqrt(m @ Ci @ m))
# ---- known answers on host-free
mk = hf
_, _, Mlaw = stack(mk, law_cells(A0["canonical"], mk))
Mk1, _ = mech_cells(mk, "canonical", 59.5, 0.0, 0, edge_scale=1e6, no_trunc=True)
# K1: huge edge, envelope still present -> law + NFW; compare the law part alone by subtracting the NFW-only cells
Mnfw, _ = mech_cells(mk, "canonical", 59.5, 0.0, 0, no_law=True, no_trunc=True)
_, _, Mk1s = stack(mk, Mk1 - Mnfw + (4 * G * Mg[mk][:, None] / (math.pi * 1.0)) * 0)
# baryon point mass is in both Mk1 and Mnfw; the law cells contain it once: add it back
Rn, okn = nodes(Mg[mk]); bar = cellmean(4 * G * Mg[mk][:, None, None] / (math.pi * Rn ** 2), okn)
_, _, Mk1s = stack(mk, Mk1 - Mnfw + bar)
k1 = float(np.max(np.abs(Mk1s / Mlaw - 1)))
Q(f"K1 edge -> infinity (law part) vs ILC1 law cells: max rel diff {k1:.2e} -> {'PASS' if k1 <= 1e-3 else 'FAIL'}")
Q("K2 (MLE1 envelope-only check) not repeated: same code path, mass solver only")
D, C, _ = stack(mk)
Mc, _ = mech_cells(mk, "canonical", 59.5, 0.0, 1); WGi = np.zeros_like(WG); WGi[mk] = WW[mk] * Mc / (4 * G) * 1.3
Di, _, _ = stack(mk, WGx=WGi); _, _, Ms = stack(mk, Mc); Ai, x2i, _ = fitcols(Di, C, Ms, list(range(NB)))
Q(f"K3 injected mechanism x1.3 recovered: A {Ai:.6f} chi2 {x2i:.1e} -> {'PASS' if abs(Ai - 1.3) < 1e-6 else 'FAIL'}")
# ---- grade
samples = {"host-free late": hf & (typ == 0), "host-free early": hf & (typ == 1), "host-free all": hf}
VAR = [(x, 0.0, w) for x in (59.5, 30.0, 15.0) for w in (0, 1)]
RES = {}
for fo in ("canonical", "alt"):
    cells = {v: mech_cells(hf, fo, *v) for v in VAR}
    if fo == "canonical": LCD = {v: lcdm_cells(hf, "Moster13", 0.0, v[2])[0] for v in VAR}   # ILC1 LCDM central, reference only
    lawc = law_cells(A0[fo], hf)
    for sname, smask in samples.items():
        sub = smask[hf]
        D, C, _ = stack(smask)
        _, _, Ml = stack(smask, lawc[sub])
        for cols_name, cols in (("bins 1-14", list(range(1, NB))), ("all 15", list(range(NB)))):
            Al, xl, sl = fitcols(D, C, Ml, cols)
            for v in VAR:
                Mm, info = cells[v]; _, _, Ms = stack(smask, Mm[sub]); Am, xm, sm = fitcols(D, C, Ms, cols)
                _, _, Mls = stack(smask, LCD[v][sub]); Ac, xc, sc = fitcols(D, C, Mls, cols)
                word = "FITS" if abs(Am - 1) <= 2 * sm else ("HIGH" if Am > 1 else "LOW")
                RES[f"{fo}|{sname}|{cols_name}|{v}"] = dict(A=Am, sA=sm, chi2=xm, A_law=Al, chi2_law=xl, A_lcdm=Ac, chi2_lcdm=xc, word=word, **info)
                if cols_name == "bins 1-14":
                    Q(f"[{fo}] {sname:16s} {cols_name:9s} X_s {v[0]:g}/2h{v[2]}: mechanism A {Am:.3f} +- {sm:.3f} chi2 {xm:5.1f} -> {word:4s} | "
                      f"law A {Al:.2f} chi2 {xl:5.1f} | LCDM A {Ac:.2f} chi2 {xc:5.1f} | R_e med {info['Re_kpc_med']:.0f} kpc (x_e {info['xe_med']:.1f}), lMh {info['lMh_med']:.2f}")
for fo in ("canonical", "alt"):
    wl = RES[f"{fo}|host-free late|bins 1-14|(59.5, 0.0, 1)"]["word"]; we = RES[f"{fo}|host-free early|bins 1-14|(59.5, 0.0, 1)"]["word"]
    Q(f"[{fo}] central variant, bins 1-14: late {wl}, early {we} -> {'ONE MODEL FITS BOTH TYPES' if wl == we == 'FITS' else 'NOT BOTH'}")
Q(f"runtime {time.time() - T0:.0f} s. Envelope from the supply X_s per baryon inside R_ta (no SHMR). Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "mle2.out"), "w").write("\n".join(LOG) + "\n"); json.dump(RES, open(os.path.join(HERE, "mle2.json"), "w"), indent=1, default=float)
