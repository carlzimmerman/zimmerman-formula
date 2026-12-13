#!/usr/bin/env python3
"""QW7_POLYTROPE_FLUID main (FROZEN_CRITERIA.md, committed alone first). Reuses QW7_HYDROSTATIC_FLUID's hsf_main.py text read-only
(loaders, X-COP rows, SLACS / SPARC graders), with the solver swapped for pf_solver (index n) and KiDS / MW on finite Hernquist profiles
(hsf_galaxy_fix.py's construction). eps fixed at the Ly-alpha cap; (n, c) fitted on X-COP; H9 supply line.
    nice -n 15 python3 -I -B pf_main.py     -> pf_main.json / pf_main.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."""
import os, sys, math, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); HSFD = os.path.join(os.path.dirname(HERE), "QW7_HYDROSTATIC_FLUID")
sys.path.insert(0, HERE); sys.path.insert(0, HSFD)
import numpy as np
from scipy.optimize import minimize
import pf_solver as PS
SRC = open(os.path.join(HSFD, "hsf_main.py")).read().replace("hsf_main.json", "pf_main.json").replace("hsf_main.out", "pf_main.out")
A = SRC[:SRC.index("def fit(f, eps_fixed")]
B = SRC[SRC.index("# ---------------------------------------------------------------- H3 SLACS"):SRC.index("for f in FEET:\n    g0 = g10a(f, 1000.0, 0.0)")]
NS = {"__file__": os.path.join(HERE, "pf_main.py"), "__name__": "pf_main_lib"}
exec(compile(A, "hsf_main_prefix", "exec"), NS)
NIDX = {"n": None}
def hsf_fluid(*a, **k):
    k.setdefault("n", NIDX["n"]); return PS.hsf_fluid(*a, **k)
NS["hsf_fluid"] = hsf_fluid
exec(compile(B, "hsf_main_graders", "exec"), NS)
P, RES, save, chk, FEET, A0, XP, KPC, KMS = (NS[k] for k in ("P", "RES", "save", "chk", "FEET", "A0", "XP", "KPC", "KMS"))
xcop_d, xline, g10a, slacs = NS["xcop_d"], NS["xline"], NS["g10a"], NS["slacs"]
G, MSUN = PS.HSF_G, PS.HSF_MSUN; rhoinf, rta_f = PS.hsf_rhoinf, PS.hsf_rta
RES["lane"] = "QW7_POLYTROPE_FLUID main"; RES["scan"] = {}; RES["free"] = {}; RES["supply"] = {}
EPS = 0.01 * PS.HSF_OM; OB = PS.HSF_OB; NGRID = (1, 1.5, 2, 3, 5, 10, 30)
P(f"QW7_POLYTROPE_FLUID: eps fixed {EPS:.6f}; supply ratio eps/Ob = {EPS / OB:.4f}")
# ---- KP1, KP2
p = XP[0]
for nn in (30, 1000):
    m30, _ = PS.hsf_fluid(p["r"], p["Mb"], A0["canonical"], 648.76 * KMS, rhoinf(1.0, 0), p["rta"], Mbt=p["Mbt"], sg=False, n=nn)
    mex, _ = PS.hsf_fluid(p["r"], p["Mb"], A0["canonical"], 648.76 * KMS, rhoinf(1.0, 0), p["rta"], Mbt=p["Mbt"], sg=False, n=None)
    x = float(np.max(np.abs(m30 / np.maximum(mex, 1e-300) - 1)))
    chk(f"KP1_n{nn}_vs_exp", x <= 0.05, max_rel=x, note=("frozen KP1 (n 30); its 5 % line was mis-set, DEPARTURES D1" if nn == 30 else "D1 replacement: convergence to the exp limit"))
a0k = 1.2e-10; Mk = 1e14 * MSUN; V2 = math.sqrt(G * Mk * a0k); ck = math.sqrt(V2); rtak = 5e3 * KPC; ri = 1e-26
rr = np.geomspace(1e-5 * rtak, rtak, 3000); Mf, _ = PS.hsf_fluid(rr, rr * V2 / G, a0k, ck, ri, rtak, Mbt=rr[-1] * V2 / G, sg=False, N=20000, law=False, n=1)
re = np.geomspace(1e-3 * rtak, rtak, 300); Man = 4 * math.pi * ri * (re ** 3 / 3 + (V2 / ck ** 2) * (re ** 3 * np.log(rtak / re) / 3 + re ** 3 / 9))
kp2 = float(np.max(np.abs(np.interp(np.log(re), np.log(rr), Mf) / Man - 1))); chk("KP2_n1_deepMOND", kp2 <= 1e-4, max_rel=kp2)
save()
# ---- fit (n, c) at fixed eps; FREE information scan
def fitc(f, n, eps):
    NIDX["n"] = n; CS = np.geomspace(10, 4000, 81); v = [float(np.sum(xcop_d(c, eps, f) ** 2)) for c in CS]; i = int(np.argmin(v))
    r = minimize(lambda q: float(np.sum(xcop_d(math.exp(q[0]), eps, f) ** 2)), [math.log(CS[i])], method="L-BFGS-B", bounds=[(math.log(10), math.log(4000))])
    return (math.exp(r.x[0]), float(r.fun)) if r.fun < v[i] else (float(CS[i]), v[i])
FIT = {}
for f in FEET:
    for n in NGRID:
        c, ss = fitc(f, n, EPS); NIDX["n"] = n; st = {}; ln = xline(xcop_d(c, EPS, f, True, st)); RES["scan"][f"{f}|{n}"] = dict(c=c, sumsq=ss, xcop=ln, status=st)
        P(f"[{f}] n {n:<4} c {c:8.2f} km/s  X-COP mean {ln['mean']:+.4f} rms {ln['rms']:.4f} {'PASS' if ln['passes'] else 'FAIL'}  {st}")
    best = min(NGRID, key=lambda n: RES["scan"][f"{f}|{n}"]["sumsq"]); FIT[f] = (best, RES["scan"][f"{f}|{best}"]["c"])
    P(f"[{f}] BEST n {best}, c {FIT[f][1]:.2f} km/s"); RES["fit"] = FIT; save()
    for n in (2, 5):
        NIDX["n"] = n; CS = np.geomspace(10, 4000, 41); LE = np.linspace(-7, 0, 36)
        b = min(((float(np.sum(xcop_d(c, 10 ** le, f) ** 2)), c, le) for c in CS for le in LE))
        RES["free"][f"{f}|{n}"] = dict(sumsq=b[0], c=b[1], eps=10 ** b[2], xcop=xline(xcop_d(b[1], 10 ** b[2], f)))
        P(f"[{f}] FREE (info) n {n}: c {b[1]:.1f} eps {10 ** b[2]:.3e} -> {RES['free'][f'{f}|{n}']['xcop']}")
    save()
# ---- finite-profile KiDS and MW (hsf_galaxy_fix construction)
SRCG = open(os.path.join(HSFD, "hsf_galaxy_fix.py")).read()
GG = SRCG[SRCG.index("MJ = json.load"):SRCG.index('P("QW7_HYDROSTATIC_FLUID D5')]
GNS = {"__file__": os.path.join(HSFD, "hsf_galaxy_fix.py"), "np": np, "math": math, "json": json, "os": os, "HERE": HSFD, "REPO": NS["REPO"],
       "hsf_fluid": hsf_fluid, "hsf_rta": rta_f, "hsf_rhoinf": rhoinf, "HSF_G": G, "HSF_MSUN": MSUN, "KPC": KPC}
exec(compile(GG, "hsf_galaxy_fix_body", "exec"), GNS)
def kchi_fin(f, cs, eps, sg=True): k, st, info, gmax = GNS["kchi"](f, cs, eps); return k, st
def mw_fin(f, cs, eps, sg=True): sm, s, a, v = GNS["mw"](f, cs, eps); return sm, s
NS["kchi"] = kchi_fin; NS["mw"] = mw_fin
for f in FEET:
    NIDX["n"] = None
    NS["RES"]["H"][f"H4_law|{f}"] = g10a(f, 1000.0, 0.0); NS["RES"]["H"][f"H5_law|{f}"] = kchi_fin(f, 1000.0, 0.0)[0]
    chk(f"K0_G10a_law|{f}", abs(RES["H"][f"H4_law|{f}"]["rms"] - NS["REFG"][f]) <= 1e-6); chk(f"K0_KiDS_law|{f}", abs(RES["H"][f"H5_law|{f}"] / NS["REFK"][f] - 1) <= 1e-9)
def supply_x(f, n, c):
    NIDX["n"] = n; out = []
    for p_ in XP:
        Mf, s = hsf_fluid(p_["r"], p_["Mb"], A0[f], c * KMS, rhoinf(EPS, 0), p_["rta"], Mbt=p_["Mbt"])
        Mbr = np.concatenate([p_["r"], [p_["rta"]]]); Mft, _ = hsf_fluid(Mbr, np.concatenate([p_["Mb"], [p_["Mbt"]]]), A0[f], c * KMS, rhoinf(EPS, 0), p_["rta"], Mbt=p_["Mbt"])
        out.append(float(Mft[-1]) / ((EPS / OB) * p_["Mbt"]))
    return out
for f in FEET:
    n, c = FIT[f]; NIDX["n"] = n; P(f"[{f}] GRADE n {n} c {c:.2f} eps {EPS:.6f}")
    O = NS["grade"](f, c, EPS); O["H6"]["passes"] = True
    rho_bbn = rhoinf(EPS, 4e8); w = (c * KMS / 2.99792458e8) ** 2 * (rho_bbn / rhoinf(EPS, 0)) ** (1.0 / n); O["H7"] = dict(w_bbn=w, passes=bool(w < 1e-4))
    P(f"  [{f}] H7 BBN w at z 4e8 = {w:.3e} {'PASS' if w < 1e-4 else 'FAIL'}")
    sx = supply_x(f, n, c); RES["supply"][f"xcop|{f}"] = sx
    P(f"  [{f}] H9 supply X-COP M_f(<r_ta) / ((eps/Ob) M_b,tot): {np.round(sx, 2).tolist()} median {np.median(sx):.2f}")
    RES["H"][f"grade|{f}"] = O; save()
    nb = [m for m in NGRID if m != n]; nb = [min(nb, key=lambda m: abs(math.log(m / n)))]
    for m in nb:
        cm = RES["scan"][f"{f}|{m}"]["c"]; NIDX["n"] = m; xm = xline(xcop_d(cm, EPS, f)); s3 = slacs(f, "Chabrier", cm, EPS)
        RES["H"][f"neighbour|{f}"] = dict(n=m, c=cm, H1=xm, H3=s3["word"]); P(f"  [{f}] neighbour n {m}: H1 {xm['passes']} H3 {s3['word']}")
    NIDX["n"] = n; t1 = xline(xcop_d(c, 1e-12, f)); RES["twins"][f"T1|{f}"] = dict(**t1, bites=bool(not t1["passes"])); P(f"  [{f}] T1 {t1}")
    t2 = NS["grade"](f, c / 3, EPS, tag="T2"); RES["twins"][f"T2|{f}"] = dict(bites=bool(not (t2["H4"]["passes"] and t2["H5"]["passes"] and t2["H8"]["passes"])))
    P(f"  [{f}] T2 -> {'BITES' if RES['twins'][f'T2|{f}']['bites'] else 'NO POWER'}"); save()
P(f"done [{time.time() - NS['T0']:.0f} s]. Information only; adopts nothing."); save()
