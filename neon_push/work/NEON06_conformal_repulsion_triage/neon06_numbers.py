#!/usr/bin/env python3
"""NEON06 numbers: nucleation, health, Phase 2 endpoint and cosmology for Neon's conformal repulsion (dust term
(mu^2/2K)(C Q - 1)^2, C = 1 - (v*^2/c^2) B(K|P|/a0), P on AEK1's frame). Criteria CRITERIA.md (sha in CRITERIA_SHA256.txt),
A0 in AMENDMENTS.md. Equations from neon06_derive.py.
  nice -n 19 python3 -I -B neon06_numbers.py          -> neon06_numbers.out / .json
  nice -n 19 python3 -I -B neon06_numbers.py MT1      -> neon06_numbers_MT1.*  (sign of v*^2 flipped: attractive)
  nice -n 19 python3 -I -B neon06_numbers.py MT2      -> neon06_numbers_MT2.*  (screening removed from the P equation)
Reads (read only): RRG1 rrg1_budget.json (cells, R_k, X_s, demand), KRR1 krr1.json (form A amplitudes, corner c only).
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

np.seterr(all="ignore")
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
_args = [x for x in sys.argv[1:] if not x.startswith("--")]
MODE = _args[0] if _args else "main"
assert MODE in ("main", "MT1", "MT2")
QUICK = "--quick" in sys.argv
T0 = time.time(); LOG = []
def out(s=""):
    LOG.append(str(s)); print(s, flush=True)

# ---------------------------------------------------------------- SI constants (own set)
G = 6.67430e-11; MSUN = 1.988409870698051e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; CL = 299792458.0
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
MU = 8.89e6 / MPC                                     # W1 BBN line, per m
FLINE = {"canonical": 0.345, "alt": 0.215}             # SPARC-shape line (DEC1 [N19])
H9L = {"canonical": (1.270, 0.207), "alt": (1.161, 0.189)}
H9A = 10 ** 0.05
KMS = 1e3
# record constants (RRG1 / SRH1 / ONE1) used only to rebuild the record's dimensionless reference layout
G_R, MSUN_R, MPC_R = 6.674e-11, 1.989e30, 3.0857e22
# halo model (FRZ1 / CFG556)
hh = 0.6736; om_b, om_c = 0.02237, 0.1200; Om = (om_b + om_c) / hh ** 2; FB = om_b / (om_b + om_c)
RHO_M = Om * 2.77536627e11
RHO_D_MEAN = om_c * 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)          # kg/m^3, cosmic mean cold density today
H0 = hh * 100e3 / MPC

RES = dict(lane="NEON06", mode=MODE, quick=QUICK,
           criteria_sha256=hashlib.sha256((HERE / "CRITERIA.md").read_bytes()).hexdigest(),
           note="kappa = 1/2 and 5.41 FITTED. Adopts nothing. Written by Claude (Opus) on a proposal from Gemini's Neon.")
out(f"NEON06 numbers, mode {MODE}{' (QUICK)' if QUICK else ''}. kappa = 1/2 and 5.41 FITTED. Adopts nothing.")
out(f"criteria sha256 {RES['criteria_sha256']}")

RR = json.load(open(REPO / "closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json"))["rows"]
KR = json.load(open(REPO / "closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.json"))["runs"]

def m_nfw(y):
    y = np.asarray(y, float); return np.log1p(y) - y / (1 + y)
def Omz(z): return Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + 1 - Om)
def dta_of(z): return 5.55 + (11.81 - 5.55) * (1 - Omz(z)) / (1 - Om)
def hbz(M, z):
    c = 10.14 * (M / 2e12) ** -0.081 * (1 + z) ** -1.01
    r2 = (3 * M / (4 * math.pi * 200 * RHO_M)) ** (1 / 3); mc = float(m_nfw(c)); dta = dta_of(z)
    xta = brentq(lambda x: float(m_nfw(c * x)) / mc / x ** 3 - dta / 200.0, 1.0, 80.0, xtol=1e-12)
    return dict(c=c, rs=r2 / c, rta=xta * r2, Mta=M * float(m_nfw(c * xta)) / mc)
def halo(ft, lMb, z, X):
    Mta = X * 10 ** lMb * hh / (1 - FB)
    lM = brentq(lambda l: hbz(10 ** l, z)["Mta"] / Mta - 1, math.log10(Mta) - 2, math.log10(Mta) + 1, xtol=1e-12)
    hb = hbz(10 ** lM, z); rM = math.sqrt(G_R * 10 ** lMb * MSUN_R / A0[ft]); conv = MPC_R / ((1 + z) * hh)
    return hb["rs"] * conv / rM, hb["rta"] * conv / rM
def row(ft, z, k, lM): return RR[f"{ft}|z{z:.1f}|k{k}|{lM:g}" if lM != int(lM) else f"{ft}|z{z:.1f}|k{k}|{lM:.1f}"]

# ---------------------------------------------------------------- KA6 (SI) and KA2 (FLH1's gathered cold part)
KA = {}
rm1045 = math.sqrt(G * 10 ** 10.45 * MSUN / A0["canonical"]) / KPC
KA["KA6_rM"] = dict(value=rm1045, record=6.4783, ok=bool(abs(rm1045 / 6.4783 - 1) < 1e-4))
a0mu = {ft: A0[ft] / MU for ft in FOOTS}
KA["KA6_a0_over_mu"] = dict(canonical_m2s2=a0mu["canonical"], alt_m2s2=a0mu["alt"],
                            hand="9.3603e-11 / (8.89e6 / 3.0857e22) = 3.249e5 m^2/s^2 = (0.570 km/s)^2",
                            ok=bool(abs(a0mu["canonical"] / 3.249e5 - 1) < 1e-3))
out(f"KA6 r_M(10.45, canonical) = {rm1045:.4f} kpc (6.4783); a0/mu_K = {a0mu['canonical']:.4e} / {a0mu['alt']:.4e} m^2/s^2 "
    f"= ({math.sqrt(a0mu['canonical'])/KMS:.3f} / {math.sqrt(a0mu['alt'])/KMS:.3f} km/s)^2")
ka2rows, mx = [], 0.0; srng = {ft: [9, -9] for ft in FOOTS}
for ft in FOOTS:
    for z in (0.0, 0.3):
        for k in (2, 3):
            for lM in (9.4, 10.45, 11.5):
                r = row(ft, z, k, lM); xs, xta = halo(ft, lM, z, r["X_s"])
                cr = r["X_s"] * float(m_nfw(min(r["x_k"], xta) / xs)) / float(m_nfw(xta / xs))
                rel = abs(cr / r["C_R_k"] - 1); mx = max(mx, rel, abs(xta / r["x_ta"] - 1))
                sk = cr / r["demand"]; srng[ft] = [min(srng[ft][0], sk), max(srng[ft][1], sk)]
                ka2rows.append(dict(key=f"{ft}|z{z}|k{k}|{lM}", C_R_mine=cr, C_R_rrg1=r["C_R_k"], rel=rel, s_k=sk))
KA["KA2"] = dict(max_rel=mx, s_k_range=srng, flh1_printed={"canonical": [0.780, 1.704], "alt": [0.708, 1.539]},
                 ok=bool(mx < 1e-6 and all(abs(srng[f][0] - p[0]) < 6e-4 and abs(srng[f][1] - p[1]) < 6e-4
                                            for f, p in {"canonical": (0.780, 1.704), "alt": (0.708, 1.539)}.items())))
out(f"KA2 reference layout vs RRG1 C_R(<R_k) in FLH1's 12 cells: max rel {mx:.1e} (1e-6); s_k canonical "
    f"{srng['canonical'][0]:.3f}-{srng['canonical'][1]:.3f} (FLH1 0.780-1.704), alt {srng['alt'][0]:.3f}-{srng['alt'][1]:.3f} "
    f"(0.708-1.539): {'PASS' if KA['KA2']['ok'] else 'FAIL'}")

# ---------------------------------------------------------------- the B family
def fam():
    L = []
    for q in (1.0, 1.1, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0):
        if q == 1.0:
            L.append(dict(name="q1", q=1.0, B=lambda s: s, B1=lambda s: np.ones_like(s), B2=lambda s: np.zeros_like(s), cone=True))
        else:
            L.append(dict(name=f"q{q:g}", q=q, B=(lambda s, q=q: s ** q / q), B1=(lambda s, q=q: s ** (q - 1)),
                          B2=(lambda s, q=q: np.where(s > 0, (q - 1) * s ** (q - 2), np.inf if q < 2 else (1.0 if q == 2 else 0.0))),
                          cone=False))
    for s0 in (1e-4, 1e-3, 1e-2, 0.1, 0.3, 1.0):
        L.append(dict(name=f"sm{s0:g}", q=1.0, s0=s0, B=(lambda s, s0=s0: np.sqrt(s * s + s0 * s0) - s0),
                      B1=(lambda s, s0=s0: s / np.sqrt(s * s + s0 * s0)), B2=(lambda s, s0=s0: s0 * s0 / (s * s + s0 * s0) ** 1.5),
                      cone=False))
    return L
FAM = fam()
if QUICK: FAM = [FAM[0], FAM[4], FAM[12]]

def Ff(s): return s * s / (1 - s)
def Fp(s): return s * (2 - s) / (1 - s) ** 2
def s_law(gam): return 0.5 * (-gam + np.sqrt(gam * gam + 4 * gam))

def solve_s(gam, Sig, Bd, twin=False, it=110):
    """root of F(s) + sign * Sigma B'(s) = gamma_N; main: on [0, s_law] (unique: F' > 0, B'' >= 0);
    MT1 (anti-screening): on [s_law, 1) (the branch continuous with the law)."""
    gam = np.broadcast_to(gam, Sig.shape); sl = s_law(gam)
    if not twin:
        lo = np.zeros_like(Sig); hi = sl.copy()
        if Bd["cone"]:
            full = Sig >= gam
        for _ in range(it):
            mid = 0.5 * (lo + hi); e = Ff(mid) + Sig * Bd["B1"](mid) - gam
            pos = e > 0; hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
        s = 0.5 * (lo + hi)
        if Bd["cone"]:
            s = np.where(full, 0.0, s)
        return s
    lo = sl.copy(); hi = np.full_like(Sig, 1 - 1e-15)
    for _ in range(it):
        mid = 0.5 * (lo + hi); e = Ff(mid) - Sig * Bd["B1"](mid) - gam
        pos = e > 0; hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
    return 0.5 * (lo + hi)

# ---------------------------------------------------------------- cells
CELLS = [9.0, 9.4, 10.45, 10.9, 11.5]
def baryon_models(lM):
    return [("plummer1.5", 1.5), ("plummer2.0", 2.0)] if lM == 9.0 else [("plummer0.3", 0.3), ("point", 0.0), ("plummer0.1", 0.1), ("plummer1.0", 1.0)]
def make_cell(ft, lM, z=0.0):
    r3, r2 = row(ft, z, 3, lM), row(ft, z, 2, lM)
    xs, xta = halo(ft, lM, z, r3["X_s"])
    Mb = 10 ** lM * MSUN; rM = math.sqrt(G * Mb / A0[ft])
    return dict(ft=ft, lM=lM, Mb=Mb, rM=rM, xs=xs, xta=xta, X=r3["X_s"], rs=xs * rM, rta=xta * rM,
                R3=r3["R_k_kpc"] * KPC, R2=r2["R_k_kpc"] * KPC, dem3=r3["demand"], s3=r3["s_k"],
                rho_s=Mb * r3["X_s"] / (4 * math.pi * (xs * rM) ** 3 * float(m_nfw(xta / xs))))
def baryons(C, b, r):
    Mb, rM = C["Mb"], C["rM"]
    if b == 0.0:
        return G * Mb / r ** 2, np.zeros_like(r), Mb * np.ones_like(r)
    bb = b * rM; q = r * r + bb * bb
    return G * Mb * r / q ** 1.5, 3 * Mb * bb * bb / (4 * math.pi * q ** 2.5), Mb * r ** 3 / q ** 1.5
def dust_ref(C, r):
    y = r / C["rs"]; inside = r <= C["rta"]
    rho = np.where(inside, C["rho_s"] / (y * (1 + y) ** 2), 0.0)
    Md = C["Mb"] * C["X"] * m_nfw(np.minimum(r, C["rta"]) / C["rs"]) / float(m_nfw(C["xta"] / C["xs"]))
    dlnrho = -(1 + 2 * y / (1 + y)) / r
    return rho, Md, dlnrho

# ---------------------------------------------------------------- nucleation scan for one cell, one footing, one baryon model
VS = 10 ** np.arange(-3.0, math.log10(3e5) + 1e-9, 0.025 if not QUICK else 0.1) * KMS
NR = 800 if not QUICK else 200
def nucleation(C, b, mode=MODE):
    ft = C["ft"]; a0 = A0[ft]
    r = C["rM"] * np.geomspace(0.01, C["xta"], NR)
    gb, rhob, Mbr = baryons(C, b, r); rhod, Md, dlnrho = dust_ref(C, r)
    gd = G * Md / r ** 2; gN = gb + gd; gam = gN / a0
    gam_p = (4 * math.pi * G * (rhob + rhod) - 2 * gN / r) / a0
    kap = 4 * math.pi * G * rhod / a0 ** 2                      # Sigma = v*^2 kappa
    domd = gd >= gb
    # bound (derive D6) and exact q = 1 sup
    alpha = -dlnrho * r; beta = 2 - 4 * math.pi * G * (rhob + rhod) * r / gN
    pref = gN / (4 * math.pi * G * rhod * r)
    Psi = np.where(beta <= 0, 0.0, np.where(beta <= alpha, alpha * (1 - np.sqrt(np.clip(1 - beta / alpha, 0, None))) ** 2 / 2, np.inf))
    bound = pref * Psi
    tt = np.unique(np.concatenate([[0.0], np.geomspace(1e-14, 0.5, 3000), 1 - np.geomspace(0.5, 1e-12, 3000)]))
    sup_q1 = np.zeros_like(r)
    for i in range(len(r)):
        Gs = tt * gam[i]; st = s_law((1 - tt) * gam[i])
        f = (Gs / kap[i]) * (dlnrho[i] * Gs - gam_p[i]) / Fp(np.maximum(st, 1e-300))
        R = f / (a0 * (gam[i] + st)); R = np.where(st > 0, R, 0.0)
        sup_q1[i] = np.max(R)
    # grid scan
    nv = len(VS); Nmax = np.full(len(r), -np.inf); Nh = np.full(len(r), -np.inf); arg = [None] * len(r)
    start_any = np.zeros(len(r) - 1, bool); local_any = np.zeros(len(r), bool); hill_best = np.zeros(len(r) - 1)
    health = {}; viol = 0; vsup = 0; supmax = 0.0; nbad = 0; ntot = 0
    for Bd in FAM:
        Sig = VS[:, None] ** 2 * kap[None, :]
        if mode == "MT2":
            s = np.broadcast_to(s_law(gam), Sig.shape).copy(); dsdr = np.broadcast_to(gam_p / Fp(s_law(gam)), Sig.shape)
            sgn = 1.0
        elif mode == "MT1":
            s = solve_s(gam, Sig, Bd, twin=True); den = Fp(s) - Sig * Bd["B2"](s)
            dsdr = (gam_p + Sig * dlnrho * Bd["B1"](s)) / den; bad = ~(den > 0); nbad += int(bad.sum()); dsdr = np.where(bad, np.nan, dsdr)
            sgn = -1.0
        else:
            s = solve_s(gam, Sig, Bd); den = Fp(s) + Sig * Bd["B2"](s)
            dsdr = np.where(s > 0, (gam_p - Sig * dlnrho * Bd["B1"](s)) / den, 0.0); sgn = 1.0
        ntot += s.size
        B1 = Bd["B1"](s); Bv = Bd["B"](s)
        f_out = -sgn * VS[:, None] ** 2 * B1 * dsdr               # outward barrier force
        g = a0 * (gam + s)
        R = f_out / g
        if mode == "main":
            viol += int(np.sum(np.isfinite(bound)[None, :] & (R > bound[None, :] * (1 + 1e-6) + 1e-12)))
            vsup += int(np.sum(R > sup_q1[None, :] * (1 + 1e-3) + 1e-9))
            pos = sup_q1 > 0
            if pos.any(): supmax = max(supmax, float(np.nanmax(np.where(np.isfinite(R[:, pos]), R[:, pos], 0) / sup_q1[pos])))
        # health (UV, derive D5): (mu v*^2 B'/a0)^2 < F' + Sigma B''  (twin: F' - Sigma B'')
        lhs = (MU * VS[:, None] ** 2 * B1 / a0) ** 2
        rhs = Fp(s) + (-1 if mode == "MT1" else 1) * Sig * np.where(np.isfinite(Bd["B2"](s)), Bd["B2"](s), 1e300)
        okA = np.all(lhs < rhs, axis=1)
        inR3 = r <= C["R3"]; sb = s_law(gb[inR3] / a0)
        okB = np.all((MU * VS[:, None] ** 2 * Bd["B1"](sb)[None, :] / a0) ** 2 < Fp(sb)[None, :], axis=1)
        okC = np.full(nv, not Bd["cone"]) | (VS == 0)
        ok = okA & okB & okC
        maxR = np.nanmax(np.where(np.isfinite(R), R, -np.inf), axis=1)
        idx = np.nonzero(ok)[0]
        health[Bd["name"]] = dict(v_ghost_kms=float(VS[idx[-1]] / KMS) if len(idx) else 0.0,
                                  maxR_at_v_ghost=float(maxR[idx[-1]]) if len(idx) else float("nan"),
                                  maxR_healthy=float(np.max(maxR[ok])) if ok.any() else float("nan"),
                                  okA=okA.tolist(), okB=okB.tolist(), okC=okC.tolist(), maxR=maxR.tolist())
        # per-radius maxima
        Rf = np.where(np.isfinite(R), R, -np.inf)
        jm = np.argmax(Rf, axis=0); val = Rf[jm, np.arange(len(r))]
        better = val > Nmax
        for i in np.nonzero(better)[0]:
            arg[i] = (Bd["name"], float(VS[jm[i]] / KMS))
        Nmax = np.maximum(Nmax, val)
        if ok.any():
            Nh = np.maximum(Nh, np.max(Rf[ok], axis=0))
        local_any |= np.any(Rf > 1, axis=0)
        # hill test on the discrete Phi_eff (Phi from the cumulative integral of g)
        Phi = np.concatenate([np.zeros((nv, 1)), np.cumsum(0.5 * (g[:, 1:] + g[:, :-1]) * np.diff(r)[None, :], axis=1)], axis=1)
        Pe = Phi + sgn * VS[:, None] ** 2 * Bv                     # Phi_eff = Phi + v*^2 B (twin MT1: Phi - v*^2 B)
        dP = np.diff(Pe, axis=1)
        for j in np.nonzero(np.any(dP < 0, axis=1))[0]:
            neg = dP[j] < 0
            edges = np.diff(np.concatenate([[0], neg.astype(int), [0]]))
            st_, en_ = np.nonzero(edges == 1)[0], np.nonzero(edges == -1)[0]
            for a_, e_ in zip(st_, en_):
                H = Pe[j, a_] - Pe[j, e_]; sig2 = g[j, a_] * r[a_] / 2
                hill_best[a_:e_] = np.maximum(hill_best[a_:e_], H / sig2)
                if H >= sig2:
                    start_any[a_:e_] = True
    RES_c = dict(r_kpc=(r / KPC).tolist(), dust_dom=domd.tolist(), N=Nmax.tolist(), N_healthy=Nh.tolist(), bound=bound.tolist(),
                 sup_q1=sup_q1.tolist(), argmax=arg, start=start_any.tolist(), local=local_any.tolist(),
                 hill_over_sigma2=hill_best.tolist(), health=health, bound_violations=viol, sup_violations=vsup, max_R_over_supq1=supmax,
                 solver_bad=nbad, solver_total=ntot,
                 rbd_kpc=float(r[np.argmax(domd)] / KPC) if domd.any() else float("nan"))
    return RES_c

def word_cell(rc, C):
    r = np.array(rc["r_kpc"]) * KPC; dd = np.array(rc["dust_dom"]); st = np.array(rc["start"]); loc = np.array(rc["local"])
    if rc["solver_total"] and rc["solver_bad"] / rc["solver_total"] > 0.01:
        return dict(word="NO VERDICT", why="solver")
    sdd = st & dd[:-1]; sbd = st & ~dd[:-1]
    w = dict(local_dust_dom=bool(np.any(loc & dd)), local_baryon_dom=bool(np.any(loc & ~dd)),
             local_rmax_kpc=float(r[loc].max() / KPC) if loc.any() else 0.0)
    if sdd.any():
        rr = r[:-1][sdd]
        w.update(word="CLEARS", where_kpc=[float(rr.min() / KPC), float(rr.max() / KPC)], inside_R3=bool(np.any(rr <= C["R3"])),
                 R3_kpc=C["R3"] / KPC)
    else:
        w.update(word="DEADLOCK", R3_kpc=C["R3"] / KPC)
        if sbd.any():
            w.update(baryon_start_rc_kpc=float(r[:-1][sbd].max() / KPC), rbd_kpc=rc["rbd_kpc"])
    return w

# ---------------------------------------------------------------- run the nucleation scans
NUC = {}; WORDS = {}
CELLDEF = {(ft, lM): make_cell(ft, lM) for ft in FOOTS for lM in CELLS}
mk1 = 0.0
for (ft, lM), C in CELLDEF.items():
    r = C["rM"] * np.geomspace(0.01, C["xta"], 400); gb, _, _ = baryons(C, baryon_models(lM)[0][1], r); _, Md, _ = dust_ref(C, r)
    gam = (gb + G * Md / r ** 2) / A0[ft]
    s0 = solve_s(gam, np.zeros_like(gam), FAM[0]); gtot = A0[ft] * (gam + s0)
    mk1 = max(mk1, float(np.max(np.abs(A0[ft] * s0 / (A0[ft] * gtot / (A0[ft] + gtot)) - 1))))
KA["KA1"] = dict(max_rel=mk1, ok=bool(mk1 < 1e-10))
out(f"KA1 v* = 0: K|P| = a0 g/(a0+g) at every radius, max rel {mk1:.1e} (1e-10): {'PASS' if KA['KA1']['ok'] else 'FAIL'}")
for ft in FOOTS:
    for lM in CELLS:
        C = CELLDEF[(ft, lM)]
        mods = baryon_models(lM) if MODE == "main" else baryon_models(lM)[:1]
        for bname, b in mods:
            t1 = time.time(); rc = nucleation(C, b)
            key = f"{ft}|{lM}|{bname}"; NUC[key] = rc; WORDS[key] = word_cell(rc, C)
            N = np.array(rc["N"]); dd = np.array(rc["dust_dom"]); Nh = np.array(rc["N_healthy"]); bd = np.array(rc["bound"])
            Nd = N[dd].max() if dd.any() else float("nan"); Nb = N[~dd].max() if (~dd).any() else float("nan")
            hb = np.array(rc["hill_over_sigma2"]); rk_ = np.array(rc["r_kpc"])
            if dd.any():
                iM = np.nonzero(dd)[0][np.argmax(N[dd])]; bdd = bd[dd]; fin = np.isfinite(bdd)
                rc["dustdom_max"] = dict(N=float(N[iM]), r_kpc=float(rk_[iM]), x_over_xta=float(rk_[iM] * KPC / C["rta"]), argmax=rc["argmax"][iM],
                                         bound_max_finite=float(bdd[fin].max()) if fin.any() else float("nan"), frac_bound_infinite=float(1 - fin.mean()),
                                         sup_q1_max=float(np.array(rc["sup_q1"])[dd].max()))
                out(f"      dust-dominated max N {N[iM]:.4f} at {rk_[iM]:.1f} kpc (r/r_ta {rk_[iM]*KPC/C['rta']:.3f}) by {rc['argmax'][iM]}; "
                    f"q=1 sup there {rc['dustdom_max']['sup_q1_max']:.4f}; analytic bound max (finite part) {rc['dustdom_max']['bound_max_finite']:.4f}, "
                    f"infinite on {100*rc['dustdom_max']['frac_bound_infinite']:.1f} % of dust-dominated radii")
            out(f"[{ft}] {lM:5.2f} {bname:10s}: x_s {C['xs']:.2f} x_ta {C['xta']:.1f} R_3 {C['R3']/KPC:.1f} kpc; "
                f"max N dust-dom {Nd:.3g}, baryon-dom {Nb:.3g}; max hill/sigma^2 {hb.max():.3g}; healthy max N {np.nanmax(np.where(np.isfinite(Nh), Nh, np.nan)) if np.isfinite(Nh).any() else float('nan'):.3g}; "
                f"bound viol {rc['bound_violations']}, sup viol {rc['sup_violations']} (max R/sup_q1 {rc['max_R_over_supq1']:.4f}); word {WORDS[key]}  [{time.time()-t1:.0f} s]")
RES["nucleation"] = NUC; RES["nucleation_words"] = WORDS

def foot_word(ft):
    ws = [WORDS[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"]["word"] for lM in CELLS]
    if any(w == "NO VERDICT" for w in ws): return "NO VERDICT"
    if all(w == "DEADLOCK" for w in ws): return "DEADLOCK"
    return "CLEARS (" + ", ".join(f"{lM:g}" for lM, w in zip(CELLS, ws) if w == "CLEARS") + ")"
FW = {ft: foot_word(ft) for ft in FOOTS}
RES["nucleation_footing_words"] = FW
out(f"NUCLEATION footing words: {FW}")
# fragility over baryon brackets
frag = {}
for ft in FOOTS:
    for lM in CELLS:
        ws = {bn: WORDS[f"{ft}|{lM}|{bn}"]["word"] for bn, _ in (baryon_models(lM) if MODE == "main" else baryon_models(lM)[:1])}
        frag[f"{ft}|{lM}"] = dict(words=ws, fragile=len(set(ws.values())) > 1)
RES["baryon_bracket_words"] = frag

if MODE != "main":
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    (HERE / f"neon06_numbers_{MODE}.out").write_text("\n".join(LOG) + "\nAdopts nothing. kappa = 1/2 and 5.41 FITTED.\n")
    (HERE / f"neon06_numbers_{MODE}.json").write_text(json.dumps(dict(mode=MODE, words=WORDS, footing=FW, criteria_sha256=RES["criteria_sha256"],
        maxN={k: dict(dust=float(np.max(np.array(v["N"])[np.array(v["dust_dom"])])) if any(v["dust_dom"]) else None,
                      all=float(np.max(v["N"]))) for k, v in NUC.items()}, solver_bad={k: [v["solver_bad"], v["solver_total"]] for k, v in NUC.items()},
        seconds=RES["seconds"]), indent=1))
    sys.exit(0)

# ---------------------------------------------------------------- health word
HW = {}
for ft in FOOTS:
    rel = []; healthy_rel = []
    for Bd in FAM:
        ok_all = None; mr_any = None
        for lM in CELLS:
            h = NUC[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"]["health"][Bd["name"]]
            ok = np.array(h["okA"]) & np.array(h["okB"]) & np.array(h["okC"]); mr = np.array(h["maxR"]) >= 0.1
            ok_all = ok if ok_all is None else ok_all & ok; mr_any = mr if mr_any is None else mr_any | mr
        rel.append(int(mr_any.sum())); healthy_rel.append(int((mr_any & ok_all).sum()))
    HW[ft] = dict(word="HEALTHY" if sum(healthy_rel) > 0 else "HEALTH FAILS (ghost: clock-frame mixing (mu_K v*^2 B'/a0)^2 > F'(s) + Sigma B''(s))",
                  configs_with_maxR_ge_0p1=int(sum(rel)), of_which_healthy=int(sum(healthy_rel)))
    vg = {Bd["name"]: [NUC[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"]["health"][Bd["name"]]["v_ghost_kms"] for lM in CELLS] for Bd in FAM}
    mrg = {Bd["name"]: [NUC[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"]["health"][Bd["name"]]["maxR_at_v_ghost"] for lM in CELLS] for Bd in FAM}
    HW[ft]["v_ghost_kms_per_B_cells"] = vg; HW[ft]["maxR_at_v_ghost"] = mrg
    out(f"[{ft}] HEALTH: {HW[ft]['word']}; configs with max R >= 0.1 in some cell: {HW[ft]['configs_with_maxR_ge_0p1']}, healthy in all cells: {HW[ft]['of_which_healthy']}")
    for nm in vg:
        out(f"[{ft}]   {nm:8s} v*_ghost (cells {CELLS}) = " + " / ".join(f"{v:.3g}" for v in vg[nm]) + " km/s; max R there "
            + " / ".join(f"{v:.2e}" for v in mrg[nm]))
RES["health"] = HW

# ---------------------------------------------------------------- Phase 2 endpoint (static)
RG = None
def esd_ratio_setup(C, b):
    r = np.geomspace(1e-3 * C["rM"], 30 * MPC, 6000)
    return r
def project(r, M, R_list):
    """ESD(R) from the enclosed 3D mass M(r) (any sign of dM/dr), r = R cosh u; constant dM/dr tail beyond r[-1]."""
    lr = np.log(r); dM = np.gradient(M, r); rmax = r[-1]; C_t = dM[-1]; outv = []
    u = np.linspace(0, 1, 3001)
    for R in R_list:
        umax = math.acosh(rmax / R); uu = u * umax; ru = R * np.cosh(uu)
        dMu = np.interp(np.log(ru), lr, dM)
        Sig = np.trapz(dMu / (2 * math.pi * ru), uu) + C_t / (2 * math.pi * R) * math.asin(R / rmax)
        Min = np.interp(math.log(R), lr, M)
        Mcyl = Min + np.trapz(dMu * (1 - np.tanh(uu)) * R * np.sinh(uu), uu) + C_t * (R * math.asin(R / rmax) - rmax + math.sqrt(rmax ** 2 - R ** 2))
        outv.append(Mcyl / (math.pi * R * R) - Sig)
    return np.array(outv)
# KA-proj (implementation check): point mass and SIS
rr_ = np.geomspace(1e16, 30 * MPC, 6000); Mpt = 1e41 * np.ones_like(rr_)
e1 = project(rr_, Mpt, [100 * KPC])[0] / (1e41 / (math.pi * (100 * KPC) ** 2)) - 1
sig_ = 1e5; Msis = 2 * sig_ ** 2 * rr_ / G
e2 = project(rr_, Msis, [100 * KPC, 1 * MPC])[1] / (sig_ ** 2 / (2 * G * 1 * MPC)) - 1
KA["KA_proj"] = dict(point_rel=float(e1), sis_rel=float(e2), ok=bool(abs(e1) < 1e-3 and abs(e2) < 1e-3))
out(f"KA-proj (implementation): point mass ESD rel {e1:.1e}, SIS ESD rel {e2:.1e}")

R_EVAL = {"30": [30 * KPC], "100": [100 * KPC], "200": [200 * KPC], "300": [300 * KPC], "1000": [1000 * KPC],
          "G1M": list(np.geomspace(500, 1000, 5) * KPC), "G3M": list(np.geomspace(1400, 2600, 5) * KPC)}
R_ALL = [x for v in R_EVAL.values() for x in v]
def rho0_profile(C, b, Bd, r):
    """dust-free law on the baryons: R_0(r) = v*^2 x shape(r)"""
    a0 = A0[C["ft"]]; gb, rhob, _ = baryons(C, b, r); gam = gb / a0; gp = (4 * math.pi * G * rhob - 2 * gb / r) / a0
    s = s_law(gam); dsdr = gp / Fp(s)
    return -Bd["B1"](s) * dsdr / (a0 * (gam + s))
def r_eq_of(C, b, Bd, vs, r, shp):
    ok = shp * vs ** 2 >= 1
    return float(r[np.nonzero(ok)[0][-1]]) if ok.any() else 0.0
def S_step(lnr, ln0, w=0.01): return 1 / (1 + np.exp(-(lnr - ln0) / w))
def phase2(C, b, Bd, vs, req, shell=2.0, floor=False):
    a0 = A0[C["ft"]]; r = np.geomspace(1e-3 * C["rM"], 30 * MPC, 6000); lnr = np.log(r)
    gb, rhob, Mbr = baryons(C, b, r); rhod, _, _ = dust_ref(C, r)
    if req > 0:
        keep = S_step(lnr, math.log(req)); cut = rhod * (1 - keep)
        Mcl = np.trapz(4 * math.pi * r ** 3 * cut, lnr)
        shp = S_step(lnr, math.log(req)) * (1 - S_step(lnr, math.log(shell * req)))
        rsh = Mcl / np.trapz(4 * math.pi * r ** 3 * shp, lnr)
        rho2 = rhod * keep + rsh * shp
    else:
        rho2 = rhod.copy()
    Md2 = np.concatenate([[0.0], np.cumsum(0.5 * np.diff(lnr) * (4 * math.pi * r[1:] ** 3 * rho2[1:] + 4 * math.pi * r[:-1] ** 3 * rho2[:-1]))])
    Md2 += 4 * math.pi * r[0] ** 3 * rho2[0] / 2                       # inner cusp piece (rho ~ 1/r below the grid)
    rhoS = np.where((r > C["rta"]) & floor, np.maximum(rho2, RHO_D_MEAN), rho2)
    gam = G * (Mbr + Md2) / r ** 2 / a0
    Sig = vs ** 2 * 4 * math.pi * G * rhoS / a0 ** 2
    s = solve_s(gam, Sig, Bd)
    Mtot = r ** 2 * a0 * (gam + s) / G
    gl = gb / a0; Mlaw = r ** 2 * a0 * (gl + s_law(gl)) / G
    ratio = project(r, Mtot, R_ALL) / project(r, Mlaw, R_ALL)
    rk = {}; i = 0
    for kk, v in R_EVAL.items():
        n = len(v); rk[kk] = float(np.exp(np.mean(np.log(np.maximum(ratio[i:i + n], 1e-30))))) if np.all(ratio[i:i + n] > 0) else float(np.mean(ratio[i:i + n])); i += n
    Min3 = float(np.interp(math.log(C["R3"]), lnr, Md2)) / C["Mb"]
    # Sigma at the Phase 1 reference density at 10 kpc and at R_3
    rho10 = dust_ref(C, np.array([10 * KPC]))[0][0]; rho3 = dust_ref(C, np.array([C["R3"]]))[0][0]
    return dict(ratio=rk, Mcold_in_R3_over_demand=Min3 / C["dem3"],
                Sigma10=float(vs ** 2 * 4 * math.pi * G * rho10 / a0 ** 2), SigmaR3=float(vs ** 2 * 4 * math.pi * G * rho3 / a0 ** 2))
def grade_shell(ft, lM, rk):
    L, sg = H9L[ft]
    h9a = all(rk[k] <= H9A for k in ("100", "200", "300"))
    h9b = all(L - 2 * sg <= rk[k] <= L + 2 * sg for k in ("30", "100", "300", "1000"))
    res = dict(H9a=h9a, H9b=h9b)
    if lM == 10.9:
        A = KR[f"A|{ft}"]["c only"]["grade"]; kr = {}
        for gname, kk in (("G100", "100"), ("G200", "200"), ("G300", "300"), ("G1M", "G1M"), ("G3M", "G3M")):
            kr[gname] = bool(abs(A[gname]["A"] - rk[kk]) <= 2 * A[gname]["sigma"])
        res["KRR1"] = kr; res["KRR1_all"] = all(kr.values())
    return res

VS2 = 10 ** np.arange(0.0, math.log10(3e5) + 1e-9, 0.1) * KMS
KIDS = [9.4, 10.45, 10.9]
P2 = {}; KA4 = {}
for ft in FOOTS:
    # KA4: Neon's r_eq for a point mass in deep MOND
    Ck = CELLDEF[(ft, 10.45)]; rr = np.geomspace(0.01 * Ck["rM"], 30 * MPC, 20000)
    k4 = {}
    for Bd in (FAM[0], FAM[4]) if not QUICK else (FAM[0], FAM[1]):
        q = Bd["q"]; shp = rho0_profile(Ck, 0.0, Bd, rr)
        target = 500 * Ck["rM"]; vs = math.sqrt(A0[ft] * target ** q / Ck["rM"] ** (q - 1))
        req = r_eq_of(Ck, 0.0, Bd, vs, rr, shp)
        k4[Bd["name"]] = dict(neon=target / KPC, numeric=req / KPC, rel=req / target - 1)
    KA4[ft] = k4
    out(f"[{ft}] KA4 Neon r_eq (point mass, target 500 r_M): " + "; ".join(f"{k} numeric/neon - 1 = {v['rel']:+.4f}" for k, v in k4.items()))
KA["KA4"] = dict(rows=KA4, ok=bool(all(abs(v["rel"]) < 0.01 for f in KA4 for v in KA4[f].values())))

for ft in FOOTS:
    for lM in CELLS:
        C = CELLDEF[(ft, lM)]; bname, b = baryon_models(lM)[0]
        rr = np.geomspace(0.01 * C["rM"], 30 * MPC, 20000)
        for Bd in FAM:
            shp = rho0_profile(C, b, Bd, rr)
            reqs = [r_eq_of(C, b, Bd, v, rr, shp) for v in VS2]
            # v* for r_eq >= R_3 and >= 300 kpc
            vR3 = next((float(v) for v, q_ in zip(VS2, reqs) if q_ >= C["R3"]), float("nan"))
            v300 = next((float(v) for v, q_ in zip(VS2, reqs) if q_ >= 300 * KPC), float("nan"))
            ent = dict(v_req_R3_kms=vR3 / KMS, v_req_300kpc_kms=v300 / KMS, scan=[])
            if lM in KIDS:
                for v, q_ in zip(VS2, reqs):
                    for shell, floor in ((2.0, False), (1.2, False), (4.0, False), (2.0, True)):
                            if (shell != 2.0 or floor) and QUICK: continue
                            p2 = phase2(C, b, Bd, float(v), q_, shell, floor); gr = grade_shell(ft, lM, p2["ratio"])
                            ent["scan"].append(dict(v_kms=float(v / KMS), r_eq_kpc=q_ / KPC, shell=shell, floor=floor, **p2, grade=gr))
            for tag, vv in (("R3", vR3), ("300", v300)):
                if np.isfinite(vv):
                    p2 = phase2(C, b, Bd, vv, r_eq_of(C, b, Bd, vv, rr, shp)); ent[f"at_v_{tag}"] = p2
            P2[f"{ft}|{lM}|{Bd['name']}"] = ent
        out(f"[{ft}] {lM:5.2f} Phase 2: v* for r_eq >= R_3 (q1 / q2) = {P2[f'{ft}|{lM}|q1']['v_req_R3_kms']:.4g} / "
            f"{P2[f'{ft}|{lM}|q2']['v_req_R3_kms'] if 'q2' in [B['name'] for B in FAM] else float('nan'):.4g} km/s; "
            f"r_eq >= 300 kpc: {P2[f'{ft}|{lM}|q1']['v_req_300kpc_kms']:.4g} / "
            f"{P2[f'{ft}|{lM}|q2']['v_req_300kpc_kms'] if 'q2' in [B['name'] for B in FAM] else float('nan'):.4g} km/s  [{time.time()-T0:.0f} s]")

# shell word (frozen rule) and the conditional reading
SW = {}
for ft in FOOTS:
    passing = []; best = None
    for Bd in FAM:
        for j in range(len(VS2)):
            for shell, floor in ((2.0, False), (1.2, False), (4.0, False), (2.0, True)):
                if True:
                    oks = []; worst = 0.0
                    for lM in KIDS:
                        ent = [e for e in P2[f"{ft}|{lM}|{Bd['name']}"]["scan"] if abs(e["v_kms"] - VS2[j] / KMS) < 1e-9 * VS2[j] / KMS + 1e-12 and e["shell"] == shell and e["floor"] == floor]
                        if not ent: oks.append(False); worst = 9.9; continue
                        e = ent[0]; g_ = e["grade"]
                        ok = g_["H9a"] and g_["H9b"] and g_.get("KRR1_all", True); oks.append(ok)
                        L, sg = H9L[ft]
                        dev = max([max(0.0, math.log10(max(e["ratio"][k], 1e-30)) - 0.05) for k in ("100", "200", "300")] +
                                  [max(0.0, abs(e["ratio"][k] - L) - 2 * sg) / sg for k in ("30", "100", "300", "1000")])
                        if lM == 10.9:
                            A = KR[f"A|{ft}"]["c only"]["grade"]
                            dev = max([dev] + [max(0.0, abs(A[gn]["A"] - e["ratio"][kk]) / A[gn]["sigma"] - 2) for gn, kk in
                                               (("G100", "100"), ("G200", "200"), ("G300", "300"), ("G1M", "G1M"), ("G3M", "G3M"))])
                        worst = max(worst, dev)
                    if all(oks): passing.append((Bd["name"], float(VS2[j] / KMS), shell, floor))
                    if best is None or worst < best[0]: best = (worst, Bd["name"], float(VS2[j] / KMS), shell, floor)
    cond = "SHELL PASSES" if passing else "SHELL FAILS KiDS"
    win = {}
    for Bd in FAM:
        h9v, krv = [], []
        for j in range(len(VS2)):
            es = [[e for e in P2[f"{ft}|{lM}|{Bd['name']}"]["scan"] if abs(e["v_kms"] - VS2[j] / KMS) < 1e-9 * VS2[j] / KMS and e["shell"] == 2.0 and not e["floor"]][0] for lM in KIDS]
            if all(e["grade"]["H9a"] and e["grade"]["H9b"] for e in es): h9v.append((float(VS2[j] / KMS), es[1]["r_eq_kpc"], es[1]["Sigma10"], es[1]["SigmaR3"]))
            if es[2]["grade"]["KRR1_all"]: krv.append(float(VS2[j] / KMS))
        win[Bd["name"]] = dict(H9_window=h9v, KRR1_pass_v=krv)
        if h9v: out(f"[{ft}]   {Bd['name']:8s}: H9 (a and b) passes in all KiDS cells for v* = {h9v[0][0]:.4g}-{h9v[-1][0]:.4g} km/s ({len(h9v)} grid values); "
                    f"at its lowest v*: r_eq(10.45) {h9v[0][1]:.0f} kpc, Sigma(10 kpc) {h9v[0][2]:.3g}, Sigma(R_3) {h9v[0][3]:.3g}; KRR1 passes at {len(krv)} v*")
        else: out(f"[{ft}]   {Bd['name']:8s}: H9 window empty; KRR1 passes at {len(krv)} v*")
    lb = None
    if best:
        lb = dict(worst=best[0], B=best[1], v_kms=best[2], shell=best[3], floor=best[4], cells={})
        for lM in KIDS:
            e = [e for e in P2[f"{ft}|{lM}|{best[1]}"]["scan"] if abs(e["v_kms"] - best[2]) < 1e-9 * best[2] and e["shell"] == best[3] and e["floor"] == best[4]][0]
            lb["cells"][f"{lM}"] = dict(r_eq_kpc=e["r_eq_kpc"], ratio=e["ratio"], grade=e["grade"], Mcold_in_R3_over_demand=e["Mcold_in_R3_over_demand"],
                                       Sigma10=e["Sigma10"], SigmaR3=e["SigmaR3"])
            out(f"[{ft}]   least-bad config {best[1]} v* {best[2]:.4g} km/s shell {best[3]} floor {best[4]} | {lM}: r_eq {e['r_eq_kpc']:.0f} kpc; ESD ratio "
                + ", ".join(f"{k} {v:.3f}" for k, v in e["ratio"].items()) + f"; grade {e['grade']}; cold in R_3 / demand {e['Mcold_in_R3_over_demand']:.3f}; "
                f"Sigma(10 kpc) {e['Sigma10']:.3g}, Sigma(R_3) {e['SigmaR3']:.3g}")
    SW[ft] = dict(word="NOT REACHED" if FW[ft] == "DEADLOCK" else cond, conditional_reading=cond, passing=passing[:50], n_passing=len(passing),
                  least_bad=lb, windows=win)
    out(f"[{ft}] ENDPOINT word {SW[ft]['word']}; conditional reading {cond}; passing configs {len(passing)}; least bad {SW[ft]['least_bad']}")
RES["phase2"] = P2; RES["endpoint"] = SW

# ---------------------------------------------------------------- cosmology (reported)
COS = {}; VL = {}
for ft in FOOTS:
    vlist = {"1 km/s": 1e3, "100 km/s": 1e5, "1000 km/s": 1e6}
    for nm in ("q1", "q2"):
        if f"{ft}|10.45|{nm}" in P2:
            for tag in ("v_req_R3_kms", "v_req_300kpc_kms"):
                v = P2[f"{ft}|10.45|{nm}"][tag]
                if np.isfinite(v): vlist[f"{nm} {tag} (10.45)"] = v * KMS
        w = SW[ft]["windows"].get(nm, {}).get("H9_window", [])
        if w: vlist[f"{nm} lowest H9-window v*"] = w[0][0] * KMS
    vg = max(max(v) for v in HW[ft]["v_ghost_kms_per_B_cells"].values())
    vlist["largest v*_ghost"] = vg * KMS
    VL[ft] = vlist
for ft in FOOTS:
    a0 = A0[ft]; rows = {}; vlist = VL[ft]
    for nm, v in vlist.items():
        d = {}
        d["Sigma_recombination_mean"] = v ** 2 * 4 * math.pi * G * RHO_D_MEAN * 1091 ** 3 / a0 ** 2
        for z in (2, 3):
            for dl in (0, 1, 10):
                d[f"Sigma_forest_z{z}_1+delta{1+dl}"] = v ** 2 * 4 * math.pi * G * RHO_D_MEAN * (1 + z) ** 3 * (1 + dl) / a0 ** 2
        web = {}
        for z in (2, 3):
            for kh in (1.5, 1.9):
                kph = kh * hh / MPC * (1 + z); g = 1.5 * Om * H0 ** 2 * (1 + z) ** 3 * 1.0 / kph
                for br, sv in (("AEK1_web_line", 0.03677 * g / a0), ("law_on", (g / a0) / (1 + g / a0))):
                    for q in (1.0, 2.0):
                        web[f"z{z}|k{kh}|{br}|q{q:g}"] = v ** 2 * sv ** q * kph / g
        d["web_barrier_over_gravity"] = web
        rows[nm] = d
    COS[ft] = rows
    for nm, d in rows.items():
        out(f"[{ft}] v* {nm} = {vlist[nm]/KMS:.4g} km/s: Sigma(z 1090) {d['Sigma_recombination_mean']:.3g}; Sigma forest z2 mean {d['Sigma_forest_z2_1+delta1']:.3g}; "
            f"web barrier/gravity z2 k1.5 (AEK1 line q1 / law on q1 / law on q2) {d['web_barrier_over_gravity']['z2|k1.5|AEK1_web_line|q1']:.3g} / "
            f"{d['web_barrier_over_gravity']['z2|k1.5|law_on|q1']:.3g} / {d['web_barrier_over_gravity']['z2|k1.5|law_on|q2']:.3g}")
RES["cosmology"] = dict(v_list_kms={ft: {k: v / KMS for k, v in VL[ft].items()} for ft in FOOTS}, rows=COS)

# ---------------------------------------------------------------- lane word
KA_OK = all(v["ok"] for v in KA.values())
RES["KA"] = KA; RES["KA_all_ok"] = bool(KA_OK)
LW = {}
for ft in FOOTS:
    lsb = WORDS[f"{ft}|9.0|plummer1.5"]["word"]
    if not KA_OK: LW[ft] = "NO VERDICT (known answer failed)"
    elif HW[ft]["word"].startswith("HEALTH FAILS") or lsb == "DEADLOCK" or SW[ft]["word"] == "SHELL FAILS KiDS":
        why = [w for w, c in (("HEALTH FAILS", HW[ft]["word"].startswith("HEALTH FAILS")), ("LSB dwarf DEADLOCK", lsb == "DEADLOCK"),
                              ("SHELL FAILS KiDS", SW[ft]["word"] == "SHELL FAILS KiDS")) if c]
        LW[ft] = "DEAD ON PAPER (" + "; ".join(why) + ")"
    elif HW[ft]["word"] == "HEALTHY" and all(WORDS[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"]["word"] == "CLEARS" and WORDS[f"{ft}|{lM}|{baryon_models(lM)[0][0]}"].get("inside_R3") for lM in CELLS) and SW[ft]["word"] == "SHELL PASSES":
        LW[ft] = "CANDIDATE SURVIVES TRIAGE"
    else:
        LW[ft] = "NO VERDICT"
    out(f"[{ft}] LANE WORD: {LW[ft]}")
RES["lane_words"] = LW
out(f"known answers all pass: {KA_OK}; KA: " + "; ".join(f"{k} {'PASS' if v.get('ok') else 'FAIL'}" for k, v in KA.items()))
RES["seconds"] = round(time.time() - T0, 1)
out(f"seconds {RES['seconds']}")
RES["log"] = LOG
(HERE / "neon06_numbers.out").write_text("\n".join(LOG) + "\nAdopts nothing. kappa = 1/2 and 5.41 FITTED.\n")
for k_, v_ in RES["nucleation"].items():
    for nm in v_["health"]:
        for kk in ("okA", "okB", "okC", "maxR"): v_["health"][nm].pop(kk, None)
    for kk in ("r_kpc", "dust_dom", "N", "N_healthy", "bound", "sup_q1", "argmax", "local"): v_[kk] = v_[kk][::4]
    for kk in ("start", "hill_over_sigma2"): v_[kk] = v_[kk][::4]
for k_, v_ in RES["phase2"].items():
    comp = []
    for e in v_.get("scan", []):
        if e["shell"] == 2.0 and not e["floor"]:
            comp.append(dict(v_kms=e["v_kms"], r_eq_kpc=e["r_eq_kpc"], ratio={kk: float(f"{vv:.6g}") for kk, vv in e["ratio"].items()},
                             grade=e["grade"], Mcold_in_R3_over_demand=e["Mcold_in_R3_over_demand"], Sigma10=e["Sigma10"], SigmaR3=e["SigmaR3"]))
        else:
            comp.append(dict(v_kms=e["v_kms"], shell=e["shell"], floor=e["floor"], H9a=e["grade"]["H9a"], H9b=e["grade"]["H9b"],
                             KRR1_all=e["grade"].get("KRR1_all")))
    v_["scan"] = comp
def _dflt(o):
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, (np.integer,)): return int(o)
    return float(o)
(HERE / "neon06_numbers.json").write_text(json.dumps(RES, separators=(",", ":"), default=_dflt))
