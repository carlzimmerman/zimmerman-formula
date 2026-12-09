#!/usr/bin/env python3
"""TIDAL_REGRADE stage 5: the edge's shape parameter as the first kill.

Both screens have the two-parameter form S(u), u = (T/T*)^n, with n = 0.7 adopted (A4) and T* fitted.
This stage asks whether *any* (n, T*) on a coarse grid satisfies the two requirement at once:
    (i)  all seven DR4 bins inside their 95 % CIs;
    (ii) G1's solar quadrupole total (template + S' term, RGT1's integrals) <= 1 x Park.
It is a diagnostic on the shape family, not a refit of the record: nothing here is adopted.

    OMP_NUM_THREADS=1 nice -n 15 python3 -B tr_nscan.py     -> tr_nscan.json / tr_nscan.out
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, time, resource
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2DIST
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K
sys.path.insert(0, os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade"))
import rgt1_tss1 as R

T0 = time.time()
OUT, FAILS = [], []
RES = dict(lane="TIDAL_REGRADE", stage="nscan", checks={}, grid={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)

P("TIDAL_REGRADE stage 5: the shape parameter (n, T*) against the bins and G1 together")
K.check_pins()

# ---------------------------------------------------------------- ARA6 harness
ARA6 = open(os.path.join(K.REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
TWR1 = open(os.path.join(K.REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a
    return src[i:j]
NS = dict(np=np, re=re, os=os, math=math, ROOT=K.REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
exec(compile(sl(ARA6, 'FOOT = ("canonical", "alt")\nSEPBINS', "CI = C.chain_inputs()"), "ara6.py:data", "exec"), NS)
SEPBINS, RBD, SBD = NS["SEPBINS"], NS["RB"], np.asarray(NS["SB"], float)
ns = dict(np=np, RB=np.asarray(RBD, float), SB=SBD)
exec(compile(sl(ARA6, "def chi2(T):", "\n\n\n# "), "ara6.py:chi2", "exec"), ns); chi2 = ns["chi2"]
sys.path.insert(0, os.path.join(K.REPO, "real_research/cross_thread_review_2026_09_26"))
import XR22_common as C
sys.path.pop(0)
NS["C"] = C; NS["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
exec(compile(sl(ARA6, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):"), "ara6.py:population", "exec"), NS)
PL, popF = NS["PL"], NS["popF"]
exec(compile(sl(ARA6, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):"), "ara6.py:sepbins", "exec"), NS)
sepbins = NS["sepbins"]
NT = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=K.REPO, sys=sys,
          RB=os.path.join(K.REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check)
exec(compile(sl(TWR1, "G, MS, AU, CL = 6.6743e-11", "PLAN = {"), "twr1.py:constants", "exec"), NT)
exec(compile(sl(TWR1, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):"), "twr1.py:build", "exec"), NT)
G, MS, AU, A0, GPRI = NT["G"], NT["MS"], NT["AU"], NT["A0"], NT["GPRI"]
SPQ = {f: NT["Screened"](NT["eta_newton"](GPRI, a0), "PQ") for f, a0 in A0.items()}
GPQ = {f: SPQ[f].gamma_avg((popF["g_true"] / K.A0[f]) ** -0.5) for f in K.FOOT}
TAU0 = 2 * PL["G"] * popF["Mt"] * PL["MSUN"] / popF["r3d"] ** 3 + K.T_HOST
P(f"ARA6 population {len(popF['s_obs'])} pairs")

def template(B, f):
    return np.array([r["ratio"] for r in sepbins(B, f, boot=4)])

def bins_pt(f, n, T):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.power(np.maximum(TAU0 / T, 1e-300), n)
        S = np.exp(-np.minimum(u, 700.0))
    gam = np.where(S == 1.0, GPQ[f], np.where(S == 0.0, 1.0, 1 + S * (GPQ[f] - 1)))
    t = template(gam, f); z = (np.asarray(RBD) - t) / SBD; c = float(chi2(t))
    return dict(T=T, n=n, chi2=c, p=float(CHI2DIST.sf(c, 7)), z=[float(x) for x in z], template=[float(x) for x in t],
                all_ci=bool(np.all(np.abs(z) <= 1.96)), bins_ok=bool(c <= float(CHI2DIST.isf(0.05, 7))))

# ---------------------------------------------------------------- G1 integrals
TH = np.linspace(0, np.pi, 1441); C_, S_ = np.cos(TH), np.sin(TH)
TR = getattr(np, "trapezoid", None) or np.trapz
def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(R.nu(y)) - gobs / a0, 1e-9, gobs / a0)
def Sf(T_, Ts, n):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.exp(np.minimum(n * np.log(np.maximum(np.asarray(T_, float) / Ts, 1e-300)), 700.0))
        return np.exp(-u)
def Spf(T_, Ts, n):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.exp(np.minimum(n * np.log(np.maximum(np.asarray(T_, float) / Ts, 1e-300)), 700.0))
        return -n * u * np.exp(-u) / np.asarray(T_, float)
def tzz(f, Ts, n, which, nr=1601):
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0); rs = (2 * K.G * K.MSUN / Ts) ** (1 / 3)
    rg = np.geomspace(rs / 300, rs * 300, nr); v = []; nue = float(R.nu(ge / a0))
    for r in rg:
        gs = K.G * K.MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_)
        if which == "template":
            m1 = R.nu(gm / a0) - 1
            Vr = m1 * gs - (m1 - (nue - 1)) * ge * C_; Vt = (m1 - (nue - 1)) * ge * S_
            dk_r = -3 * (3 * C_ ** 2 - 1) / r ** 4; dk_t = -6 * C_ * S_ / r ** 4
            v.append(Sf(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Ts, n) * TR((Vr * dk_r + Vt * dk_t) * 2 * np.pi * S_, TH) * r ** 2)
        else:
            v.append(Spf(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Ts, n) * TR((36 * S_ ** 2 - 24) * R.WQ(gm, a0) * 2 * np.pi * S_, TH) / r ** 3)
    return TR(np.array(v), rg) / (4 * np.pi if which == "template" else 8 * np.pi)
def g1(f, Ts, n):
    a = tzz(f, Ts, n, "template"); b = tzz(f, Ts, n, "sp")
    return dict(template_park=1.5 * abs(a) / K.PARK, sp_park=1.5 * abs(b) / K.PARK, total_park=1.5 * abs(a + b) / K.PARK,
                total_hees=1.5 * abs(a + b) / K.HEES)

NS_ = [0.5, 0.6, 0.7, 0.8, 1.0, 1.5, 2.0]
TG = [10 ** (k / 4) for k in range(-108, -91)]      # 1e-27 .. 1e-22.75, 0.25 dex
P(f"\n== grid: {len(NS_)} n x {len(TG)} T* x 2 footings")
for f in K.FOOT:
    GR = {}
    for n in NS_:
        rows = []
        for T in TG:
            r = bins_pt(f, n, T); r.update(g1(f, T, n)); rows.append(r)
            GR[f"{f}|{n}|{T!r}"] = r
        ci = [r["T"] for r in rows if r["all_ci"]]
        gp = [r["T"] for r in rows if r["total_park"] <= 1.0]
        best = min(rows, key=lambda r: r["chi2"])
        lo_ci = min(ci) if ci else None; hi_ci = max(ci) if ci else None
        hi_g1 = max(gp) if gp else None
        # the exact G1 crossing, bisected between the last passing and the first failing grid point
        T_cross = None
        if hi_g1 is not None:
            nxt = [r["T"] for r in rows if r["T"] > hi_g1]
            if nxt:
                T_cross = math.exp(brentq(lambda lt: g1(f, math.exp(lt), n)["total_park"] - 1.0,
                                          math.log(hi_g1), math.log(min(nxt)), xtol=1e-12))
            else:
                T_cross = hi_g1
        joint = [max(lo_ci, -math.inf), min(hi_ci, T_cross)] if (ci and T_cross) else None
        if joint and joint[0] > joint[1]: joint = None
        RES["grid"][f"{f}|{n!r}"] = dict(n=n, f=f, best=best, ci=ci, g1_ok=gp, hi_g1=hi_g1, T_g1_cross=T_cross, joint=joint,
                                         gap=(lo_ci / T_cross) if (lo_ci and T_cross) else None)
        P(f"  [{f}] n {n}: bins best T* {best['T']:.4g} chi2 {best['chi2']:.2f} (p {best['p']:.3f}); all-CI [{lo_ci and f'{lo_ci:.4g}'}, {hi_ci and f'{hi_ci:.4g}'}]; G1 crossing {T_cross and f'{T_cross:.4g}'}; "
          + (f"JOINT [{joint[0]:.4g}, {joint[1]:.4g}]" if joint else f"JOINT EMPTY (gap {RES['grid'][f'{f}|{n!r}']['gap']:.2f}x)" if RES['grid'][f'{f}|{n!r}']['gap'] else "JOINT EMPTY"))
    P(f"  [{f}] done; wall {time.time() - T0:.0f} s")
JOINT_ANY = [k for k, v in RES["grid"].items() if v["joint"]]
P(f"\n(n, T*) with both the seven bins in their 95 % CIs and G1 <= Park: {len(JOINT_ANY)}")
for k in JOINT_ANY: P(f"   {k}: T* [{RES['grid'][k]['joint'][0]:.4g}, {RES['grid'][k]['joint'][1]:.4g}]")
check("N_JOINT", True, f"{len(JOINT_ANY)} joint cells on the coarse (n, T*) grid (listed above); zero means the shape parameter does not save the edge")
P("\n== control: the same n 0.7, T* = 10^(-203/8) cell against tr_g1's 2401-point integrals")
CG1 = json.load(open(os.path.join(HERE, "tr_g1.json")))
for f in K.FOOT:
    c = g1(f, K.TS_A4, 0.7); ref = CG1["rows"][f"{f}|{K.TS_A4!r}"]
    P(f"  [{f}] 1601-point total {c['total_park']:.4f} x Park vs tr_g1 {ref['total_park']:.4f} (template {c['template_park']:.4f} vs {ref['template_park']:.4f})")
    check(f"C_grid_{f}", abs(c["total_park"] / ref["total_park"] - 1) <= 0.01, f"total {c['total_park']:.4f} vs {ref['total_park']:.4f} (line 1 %)")
P(f"\nfailed checks: {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb(), n_list=NS_, T_list=TG)
K.dump(os.path.join(HERE, "tr_nscan.json"), RES)
open(os.path.join(HERE, "tr_nscan.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
