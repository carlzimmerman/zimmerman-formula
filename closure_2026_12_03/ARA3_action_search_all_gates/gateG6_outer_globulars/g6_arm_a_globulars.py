#!/usr/bin/env python3
"""ARA3 gate G6 (outer globular clusters) for Arm A's kernel nu_RAR = 1/(1 - exp(-sqrt y)), both footings.

Rule: G6_CRITERIA.md (this folder; written before any Arm A number). The record's row is D10_native_Lstar
(doors_push_2026_10_22/D10_native_Lstar/, frozen e3333cb274, A1 ecec1ce9e7, result 3ac0573063): same data, Plummer
model, MW field, Upsilon priors, binary-aware likelihood and 18 cells; only the law changes (one-field AQUAL with
Arm A's kernel, no screening length). D10 is reproduced first with its own law (checks A1-A3).

Run:   OMP_NUM_THREADS=1 nice -n 10 python3 g6_arm_a_globulars.py          (~15-25 min, single thread)
Twin:  OMP_NUM_THREADS=1 nice -n 10 python3 g6_arm_a_globulars.py --twin   (kernel checks only; must FAIL, exit 1)

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Never "confirmed"."""
import hashlib
import json
import math
import os
import resource
import sys
import time

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g6_solver as S  # noqa: E402

TWIN = "--twin" in sys.argv
TAG = "_TWIN" if TWIN else ""
REPO = S.REPO
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


CHK = {}


def check(cid, ok, val, thr, label):
    CHK[cid] = dict(ok=bool(ok), value=val, threshold=thr, label=label)
    P(f"{cid} {'PASS' if ok else 'FAIL'} {val} {thr} :: {label}")


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]


def rel(path):
    return os.path.relpath(path, REPO)


T0 = time.time()
G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
UPS_V, WID = 1.6, 0.15
A_H = 3.0 * kpc
GE2_8KPC = 2.0592e-10
D10J = os.path.join(S.D10DIR, "d10_native_lstar_results.json")
CFG332 = os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes", "cfg332_globulars_results.json")
GCDIR = os.path.join(REPO, "real_research", "data", "globular_clusters")
INPUTS = [D10J, os.path.join(S.D10DIR, "d10_solver.py"), os.path.join(S.D10DIR, "d10_native_lstar.py"), CFG332,
          os.path.join(GCDIR, "baumgardt_gc_parameters.tsv"), os.path.join(GCDIR, "baumgardt_gc_veldisp_profiles.tsv"),
          os.path.join(HERE, "G6_CRITERIA.md"), os.path.join(HERE, "g6_solver.py")]

P("=" * 110)
P("ARA3 G6 outer globular clusters: Arm A kernel nu_RAR in the record's D10 row" + ("   *** PLANTED TWIN: mu(x) = 1 - exp(-sqrt x) in the solver ***" if TWIN else ""))
P("=" * 110)
for f in INPUTS:
    P(f"  input {rel(f)}  sha256[:16] {sha(f)}")

# ------------------------------------------------------------------ data, exactly as D10
CL = json.load(open(CFG332))
GC = CL["clusters"]; UMF = CL["route2"]["ups_mf"]


def rows(fn):
    out = {}
    for line in open(fn, encoding="utf-8"):
        if line.startswith("#") or line.startswith("ClusterName"):
            continue
        f = line.rstrip("\n").split("\t"); out.setdefault(f[0], []).append(f)
    return out


par = rows(os.path.join(GCDIR, "baumgardt_gc_parameters.tsv"))
prof = rows(os.path.join(GCDIR, "baumgardt_gc_veldisp_profiles.tsv"))
for g in GC:
    D = float(par[g["name"]][0][3].split("+-")[0]); g["D"] = D
    pr = [p for p in prof[g["name"]] if p[6] == "RV"]
    g["Rbin_pc"] = float(pr[0][1]) / 206265.0 * D * 1e3 if len(pr) == 1 else g["rhl"]
    g["Rbin"] = g["Rbin_pc"] / g["rhl"]
    g["MLdyn_N"] = float(par[g["name"]][0][9].split("+-")[0])     # Baumgardt N-body (Newtonian) M/L_V, quoted only
NAMES = [g["name"] for g in GC]; PRIMARY = ["NGC 2419", "Pal 4", "Pal 14"]
GCD = {g["name"]: g for g in GC}
for g in GC:
    P(f"  {g['name']:9s} sigma_obs {g['so']:.3f}+-{g['eso']:.3f} N {g['N']}  L_V {g['LV']:.4e}  r_h,l {g['rhl']:.2f} pc  "
      f"R_GC {g['RGC']:.2f} kpc  R_bin {g['Rbin_pc']:.2f} pc  (Baumgardt N-body Newtonian M/L_V {g['MLdyn_N']:.2f}, quoted only)")


def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0)
    return gN * (8 * kpc + A_H) ** 2 / G / Msun


EBR = {foot: {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)} for foot, a0 in A0.items()}
EKS = ("E_lo", "E_mid", "E_hi"); PKS = ("P1", "P2", "P3")


def g_mw(K, R_kpc, Mb, a0):
    """MW field at R_GC: Hernquist baryons (a_H = 3 kpc) through the kernel's algebraic law."""
    gN = G * Mb * Msun / (R_kpc * kpc + A_H) ** 2
    return float(S.law_v(K, gN / a0)) * a0


KS = S.Simple(); KR = S.TwinRAR() if TWIN else S.RAR(); KRtrue = S.RAR(); K2 = S.MuN(2); K10 = S.MuN(10)
P(f"  solver kernel for Arm A: {KR.name}")
GR = S.Grid2D(nper=24, Nt=16)
R = dict(lane="ARA3 G6 outer globulars (Arm A kernel)", twin=TWIN, inputs={rel(f): sha(f) for f in INPUTS},
         clusters={g["name"]: {k: g[k] for k in ("so", "eso", "N", "LV", "rhl", "RGC", "D", "Rbin_pc", "Rbin", "MLdyn_N")} for g in GC},
         MW_Mb=EBR)
for foot, a0 in A0.items():
    P(f"  x_e [{foot}] (E_lo/E_mid/E_hi)  D10 simple law | Arm A law: " + "; ".join(
        f"{g['name']} " + "/".join(f"{g_mw(KS, g['RGC'], v, a0) / a0:.4f}" for v in EBR[foot].values()) + " | "
        + "/".join(f"{g_mw(KRtrue, g['RGC'], v, a0) / a0:.4f}" for v in EBR[foot].values()) for g in GC))

# ------------------------------------------------------------------ B: kernel checks (Arm A; the twin must fail here)
P("\n--- B: Arm A kernel and solver checks ---")
xx = np.geomspace(1e-6, 1e4, 4001)
yy = xx * KR.mu(xx)
inv = float(np.max(np.abs(KRtrue.nu(yy) * yy / xx - 1)))
qmu = float(np.max(np.abs(KR.q(xx) + KRtrue.mu(xx) - 1)))
check("B1", inv < 1e-12 and qmu < 1e-12, f"inv {inv:.1e} q+mu-1 {qmu:.1e}", "< 1e-12 each",
      "x mu(x) = y inverts nu_RAR (independent closed form); the solver's q equals 1 - mu of the closed-form inversion")
xd = np.geomspace(1e-4, 1e3, 1001); h = 1e-5
fd = (KR.q(xd * (1 + h)) - KR.q(xd * (1 - h))) / (2 * h * xd)
b2 = float(np.max(np.abs(fd / KR.dq(xd) - 1)))
check("B2", b2 < 1e-6, f"{b2:.1e}", "< 1e-6", "solver's dq/dx against a central finite difference (Jacobian consistency)")


def iso_check(K, Ktrue, ys=(0.04, 0.3, 3.0)):
    worst = 0.0
    for y in ys:
        sv = S.GSolver(GR, y, 0.0, K, isolated=True); sv.solve(); rf, gr = sv.field_monopole()
        gl = S.law_v(Ktrue, S.plummer_gN(rf, y))
        s2a = S.jeans(rf, gr, [0.83, 1.0])[0]; s2b = S.jeans(rf, gl, [0.83, 1.0])[0]
        d = float(np.max(np.abs(np.sqrt(s2a / s2b) - 1))); worst = max(worst, d)
        P(f"   iso {K.name[:28]:28s} y {y}: |d sigma_p / sigma_p| vs algebraic law {d:.2e} (res {sv.res:.1e}, it {sv.it})")
    return worst


b3 = iso_check(KR, KRtrue)
check("B3", b3 < 2e-3, f"{b3:.2e}", "< 2e-3", "isolated 2D Arm A solve vs the algebraic nu_RAR law (exact for spherical AQUAL)")
b4 = []
for xe in (0.1, 1.0):
    y = 1e-4 * xe
    sv = S.GSolver(GR, y, xe, KR); sv.solve(tol=1e-14); rf, gr = sv.field_monopole()
    F = S.routeF_monopole(KRtrue, y, xe, 1.0)
    v2 = float(np.interp(0.0, np.log(rf), gr)); d = abs(v2 / F - 1); b4.append(d)
    P(f"   linear EFE x_e {xe}: 2D {v2:.6e}  Route F (closed-form nu_RAR derivatives) {F:.6e}  rel {d:.2e}")
check("B4", max(b4) < 2e-2, f"{max(b4):.2e}", "< 2e-2", "linear EFE (y = 1e-4 x_e): 2D monopole field at r = a vs the Fourier route")
b5 = []
for nm in ("NGC 2419", "Pal 14"):
    g = GCD[nm]; a0 = A0["canonical"]; a = g["rhl"] * PC; y = G * UPS_V * g["LV"] * Msun / (a * a * a0)
    xe = g_mw(KRtrue, g["RGC"], 6e10, a0) / a0

    def sg(grid):
        sv = S.GSolver(grid, y, xe, KR); sv.solve(); rf, gr = sv.field_monopole()
        return math.sqrt(S.jeans(rf, gr, [g["Rbin"]])[0][0])
    base, fine, far = sg(GR), sg(S.Grid2D(nper=48, Nt=32)), sg(S.Grid2D(nper=24, Nt=16, rout=1e5))
    d = max(abs(fine / base - 1), abs(far / base - 1)); b5.append(d)
    P(f"   convergence {nm}: base {base:.6f} fine {fine:.6f} far {far:.6f} (dimensionless sigma)")
check("B5", max(b5) < 5e-3, f"{max(b5):.2e}", "< 5e-3", "Arm A: doubling N_r, N_theta and r_out x 10 (E_mid, canonical)")

if TWIN:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
    npass = sum(CHK[k]["ok"] for k in CHK)
    P(f"\nTWIN RUN: {npass}/{len(CHK)} checks PASS. The planted argument slip must fail B1 and/or B3; "
      f"{'CAUGHT' if npass < len(CHK) else 'NOT CAUGHT'}.  {time.time() - T0:.0f} s, peak RSS {rss:.3f} GB")
    R["checks"] = CHK
    json.dump(R, open(os.path.join(HERE, f"g6_arm_a_globulars_results{TAG}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"g6_arm_a_globulars{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if npass == len(CHK) else 1)

b6 = max(iso_check(K2, K2, (0.04, 3.0)), iso_check(K10, K10, (0.04, 3.0)))
check("B6", b6 < 2e-3, f"{b6:.2e}", "< 2e-3", "reported kernels mu_2 and mu_10: isolated 2D vs their algebraic laws")

# ------------------------------------------------------------------ A1: D10's own law reproduced (all 24 tables)
P("\n--- A1: the generalized solver with D10's kernel reproduces D10's stored AQUAL and Newton columns ---")
D10 = json.load(open(D10J))
UPSG = np.array(D10["Ups_grid"]); LG = np.array(D10["L_grid"])
STORED = {tuple(k.split("|")): np.array(v) for k, v in D10["sigma_tables"].items()}   # [est 3, Ups 15, L 26]
RB = 0.8                                                                           # segregated tracer scale (variant)


def tables(K, mwK, foot, ek, g, upsg):
    """[E-P, E-V, E-W, E-P with tracer b = 0.8] x upsg, km/s. K None = Newton."""
    a0 = A0[foot]; a = g["rhl"] * PC; unit = math.sqrt(a0 * a) / 1e3
    xe = g_mw(mwK, g["RGC"], EBR[foot][ek], a0) / a0
    tab = np.zeros((4, len(upsg))); worst = 0.0
    for iu, ups in enumerate(upsg):
        y = G * ups * g["LV"] * Msun / (a * a * a0)
        if K is None:
            rf = GR.re[1:-1]; gr = S.plummer_gN(rf, y)
        else:
            sv = S.GSolver(GR, y, xe, K); sv.solve(); worst = max(worst, sv.res); rf, gr = sv.field_monopole()
        s2, vir, wo = S.jeans(rf, gr, [g["Rbin"]])
        tab[:, iu] = [s2[0], vir, wo, S.jeans_tracer(rf, gr, [g["Rbin"]], RB)[0]]
    return np.sqrt(np.maximum(tab, 0)) * unit, worst


TAB = {}       # (law, foot, ek, name) -> [4, 15]
a1 = 0.0; a1n = 0.0; worst_all = 0.0
for foot in A0:
    for ek in EKS:
        for g in GC:
            t, w = tables(KS, KS, foot, ek, g, UPSG); TAB[("simple", foot, ek, g["name"])] = t; worst_all = max(worst_all, w)
            tn, _ = tables(None, KS, foot, ek, g, UPSG); TAB[("newton", foot, ek, g["name"])] = tn
            st = STORED[(foot, ek, g["name"])]
            a1 = max(a1, float(np.max(np.abs(t[:3] / st[:, :, 0] - 1))))
            a1n = max(a1n, float(np.max(np.abs(tn[:3] / st[:, :, -1] - 1))))
check("A1", a1 < 1e-6 and a1n < 1e-6, f"AQUAL {a1:.1e} Newton {a1n:.1e}", "< 1e-6",
      "D10's kernel through the generalized solver = D10's stored sigma tables (24 tables x 15 Ups x E-P/E-V/E-W)")
P(f"   worst scaled residual {worst_all:.1e}; {time.time() - T0:.0f} s")

# ------------------------------------------------------------------ A2: binary-aware likelihood tables (D10 verbatim)
M1, RSUN, DAY = 0.8, 6.957e8, 86400.0


def ml_sigma(vv, e):
    s2 = np.maximum(vv.var(axis=1) - (e ** 2).mean(axis=1), 1e-4)
    for _ in range(200):
        w = 1.0 / (s2[:, None] + e ** 2)
        mu = (w * vv).sum(1) / w.sum(1)
        s2 = np.maximum(((w ** 2) * ((vv - mu[:, None]) ** 2 - e ** 2)).sum(1) / (w ** 2).sum(1), 1e-4)
    return np.sqrt(s2)


def kepler_E(Mn, ecc):
    E = Mn.copy()
    for _ in range(40):
        E = E - (E - ecc * np.sin(E) - Mn) / (1 - ecc * np.cos(E))
    return E


def binary_vlos(n, rng):
    out = np.empty(n); filled = 0
    while filled < n:
        mm = 4 * (n - filled) + 100
        Pd = 10 ** rng.normal(4.8, 2.3, mm); q = rng.uniform(0.1, 1.0, mm); ecc = np.sqrt(rng.uniform(0, 1, mm))
        Mt = M1 * (1 + q) * Msun; a = (G * Mt * (Pd * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3)
        ok = (a * (1 - ecc) >= 3 * 10 * RSUN) & (a < 0.1 * PC)
        Pd, q, ecc, a = Pd[ok], q[ok], ecc[ok], a[ok]; k = len(Pd)
        inc = np.arccos(rng.uniform(-1, 1, k)); om = rng.uniform(0, 2 * math.pi, k); Mn = rng.uniform(0, 2 * math.pi, k)
        E = kepler_E(Mn, ecc); nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
        K = (2 * math.pi * a / (Pd * DAY)) * (q / (1 + q)) * np.sin(inc) / np.sqrt(1 - ecc ** 2)
        vv = K * (np.cos(nu + om) + ecc * np.cos(om)) / 1e3
        t = min(k, n - filled); out[filled:filled + t] = vv[:t]; filled += t
    return out


class Draws:
    def __init__(s, N, nd, seed):
        rng = np.random.default_rng(seed)
        s.Z = rng.standard_normal((nd, N)); s.U = rng.uniform(0, 1, (nd, N)); s.Eps = rng.standard_normal((nd, N))
        s.B = binary_vlos(nd * N, rng).reshape(nd, N); s.N = N

    def sim(s, sint, e, f):
        vv = sint * s.Z + np.where(s.U < f, s.B, 0.0)
        if e > 0:
            vv = vv + e * s.Eps; return ml_sigma(vv, np.full(vv.shape, e))
        return vv.std(axis=1, ddof=1)


SIGI = np.array(D10["sigma_int_grid"]); FB = (0.0, 0.1, 0.3, 0.5)


def lik_tables(so, eso, N, seed, fbs):
    drc = Draws(N, 8000, seed)
    target = eso / so
    spread = lambda e: float(np.std(np.log(drc.sim(so, e, 0.0))))  # noqa: E731
    ec = 0.0 if spread(0.0) >= target else brentq(lambda e: spread(e) - target, 0.0, 5 * so, xtol=1e-4)
    out = {}
    for f in fbs:
        lp = np.zeros(len(SIGI)); x0 = math.log(so)
        for i, si in enumerate(SIGI):
            ls = np.log(drc.sim(si, ec, f)); sd = ls.std(); iqr = np.subtract(*np.percentile(ls, [75, 25]))
            h = 0.9 * min(sd, iqr / 1.34) * len(ls) ** -0.2
            lp[i] = math.log(max(np.mean(np.exp(-0.5 * ((x0 - ls) / h) ** 2)) / (h * math.sqrt(2 * math.pi)), 1e-300))
        out[f] = lp
    return ec, out


P("\n--- A2: binary-aware likelihood tables recomputed with D10's seeds ---")
LIK = {}; EC = {}; a2 = 0.0; a2e = 0.0
for ic, g in enumerate(GC):
    ec, tb = lik_tables(g["so"], g["eso"], g["N"], 1000 + ic, FB); EC[g["name"]] = ec
    for f in FB:
        LIK[(g["name"], f)] = tb[f]
        a2 = max(a2, float(np.max(np.abs(tb[f] - np.array(D10["lik_tables"][f"{g['name']}|{f}"])))))
    a2e = max(a2e, abs(ec - D10["e_c"][g["name"]]))
    P(f"   {g['name']:9s} e_c {ec:.4f} km/s (D10 {D10['e_c'][g['name']]:.4f})  ({time.time() - T0:.0f} s)")
check("A2", a2 < 1e-9 and a2e < 1e-9, f"max|d lnL| {a2:.1e}, max|d e_c| {a2e:.1e}", "< 1e-9", "likelihood tables and e_c = D10's stored values")
# Pal 14 with the originally published dispersion (Jordi et al. 2009, AJ 137, 4586: 0.38 +- 0.12 km/s, 16 definite members)
ecJ, tbJ = lik_tables(0.38, 0.12, 16, 2014, (0.0, 0.3))
LIKJ = dict(LIK); LIKJ[("Pal 14", 0.0)] = tbJ[0.0]; LIKJ[("Pal 14", 0.3)] = tbJ[0.3]
P(f"   Pal 14 (Jordi+2009 value 0.38+-0.12, N 16) e_c {ecJ:.4f} km/s (reported variant only)")

# ------------------------------------------------------------------ likelihood machinery (D10's functions)
LU = np.linspace(math.log(UPSG[0]), math.log(UPSG[-1]), 600)


def prior_of(pk, name):
    if pk == "P1":
        return UPS_V, WID
    br = "K" if pk == "P2" else "S"; return UMF[br][name][0], UMF[br][name][1]


def lnL_sig(sig, name, pk, f, lik=LIK):
    lsig = np.interp(LU, np.log(UPSG), np.log(sig))
    lp = np.interp(lsig, np.log(SIGI), lik[(name, f)], left=-690.0, right=-690.0)
    c, w = prior_of(pk, name); z = (LU / math.log(10) - math.log10(c)) / w; pr = np.exp(-0.5 * z * z); pr /= np.trapz(pr, LU)
    mx = lp.max(); return mx + math.log(max(np.trapz(pr * np.exp(lp - mx), LU), 1e-300))


def chi2_law(sigd, pk, f, names, lik=LIK):
    """sigd: name -> sigma(Ups) array.  chi2 = -2 sum ln L."""
    return -2 * sum(lnL_sig(sigd[n], n, pk, f, lik) for n in names)


def d10_curve(foot, ek, pk, f, est, names, lik=LIK):
    return np.array([chi2_law({n: STORED[(foot, ek, n)][est, :, il] for n in names}, pk, f, names, lik) for il in range(len(LG) + 2)])


def L95(c):
    cmin = c.min(); d = c - cmin
    if d[0] <= 3.84:
        return 0.0, d
    inner = d[1:-1]; ok = np.where(inner <= 3.84)[0]
    if len(ok) == 0:
        return (float("inf") if d[-1] <= 3.84 else float("nan")), d
    i = ok[0]
    if i == 0:
        return float(LG[0]), d
    x1, x2 = math.log(LG[i - 1]), math.log(LG[i]); y1, y2 = inner[i - 1] - 3.84, inner[i] - 3.84
    return float(math.exp(x1 + (x2 - x1) * y1 / (y1 - y2))), d


P("\n--- A3: D10's 18-cell table from its stored sigma tables and the recomputed likelihood ---")
a3 = 0.0; D10CURVE = {}
for foot in A0:
    for pk in PKS:
        for ek in EKS:
            c = d10_curve(foot, ek, pk, 0.3, 0, PRIMARY); D10CURVE[(foot, pk, ek)] = c
            l, d = L95(c); ref = D10["band_cells"][f"{foot}|{pk}|{ek}"]
            dd = max(abs(l - ref["L95"]), abs(d[0] - ref["dchi2_AQUAL"]), abs(d[-1] - ref["dchi2_Newton"]), abs(c.min() - ref["chi2_min"]))
            a3 = max(a3, dd)
            P(f"   [{foot:9s} {pk} {ek:5s}] L*_95 {l:6.2f} pc (D10 {ref['L95']:6.2f}) | dchi2 AQUAL {d[0]:6.2f} (D10 {ref['dchi2_AQUAL']:6.2f})"
              f" | Newton {d[-1]:5.2f} (D10 {ref['dchi2_Newton']:5.2f}) | AQUAL - Newton {d[0] - d[-1]:6.2f}")
check("A3", a3 < 1e-6, f"{a3:.1e}", "< 1e-6", "D10's L*_95, dchi2_AQUAL, dchi2_Newton, chi2_min reproduced in all 18 cells")

# ------------------------------------------------------------------ production: Arm A (own-law MW field and D10's), mu_2, mu_10
P("\n--- production: Arm A and the reported kernels, all footings x MW brackets x clusters x 15 Ups ---")
LAWS = {"armA": (KR, KR), "armA_mwsimple": (KR, KS), "mu2": (K2, K2), "mu10": (K10, K10)}
for law, (K, mwK) in LAWS.items():
    w_ = 0.0
    for foot in A0:
        for ek in EKS:
            for g in GC:
                t, w = tables(K, mwK, foot, ek, g, UPSG); TAB[(law, foot, ek, g["name"])] = t; w_ = max(w_, w)
    P(f"   {law:14s} done, worst scaled residual {w_:.1e} ({time.time() - T0:.0f} s)")
    R.setdefault("worst_residual", {})[law] = w_


def sig_of(law, foot, ek, est):
    return {n: TAB[(law, foot, ek, n)][est] for n in NAMES}


def law_chi2(law, foot, ek, pk, f=0.3, est=0, names=PRIMARY, lik=LIK):
    return chi2_law(sig_of(law, foot, ek, est), pk, f, names, lik)


# ------------------------------------------------------------------ predicted vs observed dispersions
P("\n--- predicted line-of-sight dispersion at R_bin (E-P, E_mid) vs observed, km/s ---")
iu16 = int(np.argmin(np.abs(np.log(UPSG / 1.6))))
PRED = {}
for foot in A0:
    for n in NAMES:
        g = GCD[n]
        sA = TAB[("armA", foot, "E_mid", n)][0]; sN = TAB[("newton", foot, "E_mid", n)][0]; sS = TAB[("simple", foot, "E_mid", n)][0]
        cK = UMF["K"][n][0]
        pA = float(np.exp(np.interp(math.log(cK), np.log(UPSG), np.log(sA)))); pN = float(np.exp(np.interp(math.log(cK), np.log(UPSG), np.log(sN))))
        PRED[f"{foot}|{n}"] = dict(Ups_SPS=float(UPSG[iu16]), armA_SPS=float(sA[iu16]), simple_SPS=float(sS[iu16]), newton_SPS=float(sN[iu16]),
                                   Ups_MF_K=cK, armA_MF_K=pA, newton_MF_K=pN, obs=g["so"], eobs=g["eso"])
        P(f"   [{foot:9s}] {n:9s} Ups {UPSG[iu16]:.2f}: Arm A {sA[iu16]:.3f} | D10 AQUAL {sS[iu16]:.3f} | Newton {sN[iu16]:.3f}"
          f"   Ups {cK:.2f} (MF-slope K): Arm A {pA:.3f} | Newton {pN:.3f}   obs {g['so']:.3f}+-{g['eso']:.3f}"
          f"   Arm A/Newton {sA[iu16] / sN[iu16]:.2f}")
R["predicted_sigma"] = PRED

# ------------------------------------------------------------------ the record's row for Arm A (18 cells) and the word
P("\n--- G6 row: Arm A, primary set, f_b 0.3, E-P; dchi2_rec vs min(D10 grid incl. Newton, Arm A); dchi2 vs Newton ---")
ROW = {}
for law in ("armA", "armA_mwsimple", "mu2", "mu10"):
    for foot in A0:
        for pk in PKS:
            for ek in EKS:
                cA = law_chi2(law, foot, ek, pk); c10 = D10CURVE[(foot, pk, ek)]
                cmin = min(c10.min(), cA)
                ROW[(law, foot, pk, ek)] = dict(chi2=cA, dchi2_rec=cA - cmin, dchi2_newton=cA - c10[-1], dchi2_vs_D10AQUAL=cA - c10[0],
                                                D10_chi2_min=float(c10.min()))
for foot in A0:
    for pk in PKS:
        for ek in EKS:
            r = ROW[("armA", foot, pk, ek)]
            P(f"   [{foot:9s} {pk} {ek:5s}] Arm A dchi2_rec {r['dchi2_rec']:6.2f} | vs Newton {r['dchi2_newton']:6.2f} | vs D10 AQUAL {r['dchi2_vs_D10AQUAL']:+6.2f}"
              f" | mu_2 {ROW[('mu2', foot, pk, ek)]['dchi2_rec']:6.2f} | mu_10 {ROW[('mu10', foot, pk, ek)]['dchi2_rec']:6.2f} | Arm A (D10 MW field) {ROW[('armA_mwsimple', foot, pk, ek)]['dchi2_rec']:6.2f}")
R["row"] = {"|".join(k): v for k, v in ROW.items()}


def variants_at(foot, pk, ek):
    """robustness variants at one cell: dchi2_rec under f_b 0, E-V, D10's MW field, segregated tracer."""
    out = {}
    c10 = d10_curve(foot, ek, pk, 0.0, 0, PRIMARY); cA = law_chi2("armA", foot, ek, pk, f=0.0)
    out["f_b=0"] = cA - min(c10.min(), cA)
    c10 = d10_curve(foot, ek, pk, 0.3, 1, PRIMARY); cA = law_chi2("armA", foot, ek, pk, est=1)
    out["E-V"] = cA - min(c10.min(), cA)
    out["MW field from D10's simple law"] = ROW[("armA_mwsimple", foot, pk, ek)]["dchi2_rec"]
    cA = law_chi2("armA", foot, ek, pk, est=3); cN = law_chi2("newton", foot, ek, pk, est=3); cS = law_chi2("simple", foot, ek, pk, est=3)
    out["segregated tracer b = 0.8 a (ref: min of Newton, D10 AQUAL, Arm A; no L* grid)"] = cA - min(cA, cN, cS)
    c10 = d10_curve(foot, ek, pk, 0.0, 1, PRIMARY); cA = law_chi2("armA", foot, ek, pk, f=0.0, est=1)
    out["f_b=0 and E-V together"] = cA - min(c10.min(), cA)
    return out


P("\n--- the word (rule of G6_CRITERIA.md) ---")
WORD = {}
for foot in A0:
    cells = {(pk, ek): ROW[("armA", foot, pk, ek)]["dchi2_rec"] for pk in PKS for ek in EKS}
    nexc = sum(v > 3.84 for v in cells.values())
    word = "FAILS" if nexc == 9 else ("PASSES" if nexc == 0 else f"NOT DECIDED (Upsilon-prior-limited; excluded in {nexc} of 9 cells)")
    least = min(cells, key=cells.get)
    var = variants_at(foot, *least)
    flips = [k for k, v in var.items() if v <= 3.84]
    label = word
    if word == "FAILS" and flips:
        label = f"FAILS (not robust to {', '.join(flips)} in the {least[0]} {least[1]} cell)"
    WORD[foot] = dict(word=word, label=label, n_excluded=nexc, dchi2_range=[min(cells.values()), max(cells.values())],
                      least_cell=list(least), variants_at_least=var,
                      newton_range=[min(ROW[("armA", foot, pk, ek)]["dchi2_newton"] for pk in PKS for ek in EKS),
                                    max(ROW[("armA", foot, pk, ek)]["dchi2_newton"] for pk in PKS for ek in EKS)])
    P(f"   G6 [{foot}] Arm A: {label}")
    P(f"      excluded in {nexc}/9 cells; dchi2_rec {min(cells.values()):.2f} - {max(cells.values()):.2f}; vs Newton "
      f"{WORD[foot]['newton_range'][0]:.2f} - {WORD[foot]['newton_range'][1]:.2f}; least-excluded cell {least[0]} {least[1]}")
    for k, v in var.items():
        P(f"      variant at {least[0]} {least[1]}: {k}: dchi2 {v:.2f}")
R["word"] = WORD

# ------------------------------------------------------------------ reported only
P("\n--- reported only (central cell P1 E_mid unless stated) ---")
REP = {}
for foot in A0:
    rr = {}
    for f in FB:
        c10 = d10_curve(foot, "E_mid", "P1", f, 0, PRIMARY); cA = law_chi2("armA", foot, "E_mid", "P1", f=f)
        rr[f"f_b={f}"] = (cA - min(c10.min(), cA), cA - c10[-1])
    for est, ie in (("E-V", 1), ("E-W", 2)):
        c10 = d10_curve(foot, "E_mid", "P1", 0.3, ie, PRIMARY); cA = law_chi2("armA", foot, "E_mid", "P1", est=ie)
        rr[est] = (cA - min(c10.min(), cA), cA - c10[-1])
    c10 = d10_curve(foot, "E_mid", "P1", 0.3, 0, NAMES); cA = law_chi2("armA", foot, "E_mid", "P1", names=NAMES)
    rr["all four (with Pal 3)"] = (cA - min(c10.min(), cA), cA - c10[-1])
    for pk in PKS:
        c10 = d10_curve(foot, "E_mid", pk, 0.3, 0, PRIMARY, LIKJ); cA = law_chi2("armA", foot, "E_mid", pk, lik=LIKJ)
        rr[f"Pal 14 = Jordi+2009 0.38+-0.12 ({pk})"] = (cA - min(c10.min(), cA), cA - c10[-1])
    P(f"   [{foot}] (dchi2_rec, dchi2 vs Newton): " + "; ".join(f"{k} ({v[0]:.2f}, {v[1]:.2f})" for k, v in rr.items()))
    for pk in PKS:
        per = {}
        for n in NAMES:
            sA = TAB[("armA", foot, "E_mid", n)][0]; sN = TAB[("newton", foot, "E_mid", n)][0]
            per[n] = -2 * lnL_sig(sA, n, pk, 0.3) - (-2 * lnL_sig(sN, n, pk, 0.3))
        rr[f"per-cluster dchi2 Arm A - Newton ({pk}, E_mid)"] = per
        P(f"   [{foot}] per-cluster chi2(Arm A) - chi2(Newton), {pk} E_mid: " + ", ".join(f"{n} {v:+.2f}" for n, v in per.items()))
    REP[foot] = rr
R["reported"] = REP

# ------------------------------------------------------------------ Upsilon_V each cluster needs (profile likelihood, no prior)
P("\n--- Upsilon_V needed at the observed sigma (profile likelihood over Ups, f_b 0.3, E-P, E_mid; no prior) ---")
UX = np.geomspace(0.02, 8.0, 25); LUX = np.linspace(math.log(UX[0]), math.log(UX[-1]), 2000)
PROF = {}


def prof_range(sig_ux, name, lik=LIK):
    lsig = np.interp(LUX, np.log(UX), np.log(sig_ux))
    lp = np.interp(lsig, np.log(SIGI), lik[(name, 0.3)], left=-690.0, right=-690.0)
    m2 = -2 * (lp - lp.max()); ib = int(np.argmin(m2))
    def rng(th):
        ok = np.where(m2 <= th)[0]; return [float(np.exp(LUX[ok[0]])), float(np.exp(LUX[ok[-1]]))]
    return dict(best=float(np.exp(LUX[ib])), r1=rng(1.0), r2=rng(4.0), edge_lo=bool(m2[0] <= 4.0))


for foot in A0:
    for n in NAMES:
        g = GCD[n]
        tA, _ = tables(KR, KR, foot, "E_mid", g, UX); tN, _ = tables(None, KR, foot, "E_mid", g, UX)
        pa = prof_range(tA[0], n); pn = prof_range(tN[0], n)
        PROF[f"{foot}|{n}"] = dict(armA=pa, newton=pn)
        P(f"   [{foot:9s}] {n:9s} Arm A Ups {pa['best']:.3f} (1s {pa['r1'][0]:.3f}-{pa['r1'][1]:.3f}; 2s {pa['r2'][0]:.3f}-{pa['r2'][1]:.3f}"
          f"{'; 2s reaches the 0.02 grid edge' if pa['edge_lo'] else ''})  |  Newton Ups {pn['best']:.3f} (1s {pn['r1'][0]:.3f}-{pn['r1'][1]:.3f};"
          f" 2s {pn['r2'][0]:.3f}-{pn['r2'][1]:.3f})  | SPS 1.6; MF-slope K/S {UMF['K'][n][0]:.2f}/{UMF['S'][n][0]:.2f}")
        if n == "Pal 14":
            pj = prof_range(tA[0], n, LIKJ); pjn = prof_range(tN[0], n, LIKJ)
            PROF[f"{foot}|Pal 14 Jordi"] = dict(armA=pj, newton=pjn)
            P(f"   [{foot:9s}] Pal 14 (Jordi+2009 0.38) Arm A Ups {pj['best']:.3f} (2s {pj['r2'][0]:.3f}-{pj['r2'][1]:.3f}) | Newton Ups {pjn['best']:.3f} (2s {pjn['r2'][0]:.3f}-{pjn['r2'][1]:.3f})")
R["upsilon_needed"] = PROF

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
check("K-RSS", rss < 1.5, f"{rss:.3f} GB", "< 1.5 GB", "peak RSS")
npass = sum(CHK[k]["ok"] for k in CHK); ntot = len(CHK)
valid = all(CHK[k]["ok"] for k in ("A1", "A2", "A3", "B1", "B2", "B3", "B4", "B5"))
if not valid:
    P("VALIDATION FAILED: the G6 word is NOT EVALUATED (a reproduction or kernel check failed).")
    for foot in A0:
        WORD[foot]["label"] = "NOT EVALUATED (validation failed)"
R["checks"] = CHK; R["valid"] = valid; R["runtime_s"] = time.time() - T0
P(f"\nG6 COMPLETE: {npass}/{ntot} checks PASS.  " + "  ".join(f"[{f}] {WORD[f]['label']}" for f in A0) + f"  {time.time() - T0:.0f} s")
json.dump(R, open(os.path.join(HERE, f"g6_arm_a_globulars_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"g6_arm_a_globulars{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if npass == ntot else 1)
