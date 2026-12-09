#!/usr/bin/env python3
"""TIDAL_REGRADE stage 1: the seven DR4 bins under the compact-support edge.

Same harness as TSS1's `bins` mode (ARA6's committed population, sepbins and no-offset chi2, exec'd from source
after the SHA-256 pins): the per-pair screen is S(T_pair/T*) with T_pair = 2 G Mt / r3d^3 + T_host, and the template
is the median sky-velocity ratio in the seven registered separation bins.

Graded screen: S_exp = exp(-(T/T*)^n), n = 0.7 (A4).  Control: S_pow = 1/(1+(T/T*)^n) at TSS1 addendum 1's point
n 0.7, T* = 10^(-203/8) = 4.216965e-26 s^-2, which must reproduce TSS1's chi2 8.1869 (canonical) to its stored digits.

    OMP_NUM_THREADS=1 nice -n 15 python3 -B tr_bins.py            -> tr_bins.json / tr_bins.out

No network; inputs read-only; kappa = 1/2 and 5.41 FITTED; n and T* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, time, resource, signal
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2DIST

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K

T0 = time.time()
OUT, FAILS = [], []
RES = dict(lane="TIDAL_REGRADE", stage="bins", checks={}, footing={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)

P("TIDAL_REGRADE stage 1 (bins): compact-support edge exp(-(T/T*)^n) against DR4's seven bins")
RES["pins"] = K.check_pins()
CQ1 = K.load_json("cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")
TWR1J = K.load_json("closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")
TWS1J = K.load_json("closure_2026_12_08/TWS1_tidal_step_on_dr4_bins/tws1_stage2.json")

# ---------------------------------------------------------------- ARA6 harness, exec'd from source
ARA6 = open(os.path.join(K.REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
TWR1 = open(os.path.join(K.REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a
    return src[i:j]
SRC_DATA = sl(ARA6, 'FOOT = ("canonical", "alt")\nSEPBINS', "CI = C.chain_inputs()")
SRC_POP = sl(ARA6, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):")
SRC_SB = sl(ARA6, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
SRC_CHI2 = sl(ARA6, "def chi2(T):", "\n\n\n# ")
SRC_TG = sl(TWR1, "SPQ = {foot: Screened(", "def vt_custom(pop, gv):")
SRC_TB = sl(TWR1, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):")
SRC_TC = sl(TWR1, "G, MS, AU, CL = 6.6743e-11", "PLAN = {")
NS = dict(np=np, re=re, os=os, math=math, ROOT=K.REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
exec(compile(SRC_DATA, "ara6.py:data", "exec"), NS)
SEPBINS, RBD, SBD = NS["SEPBINS"], NS["RB"], np.asarray(NS["SB"], float)
ns = dict(np=np, RB=np.asarray(RBD, float), SB=SBD)
exec(compile(SRC_CHI2, "ara6.py:chi2", "exec"), ns); chi2 = ns["chi2"]
sys.path.insert(0, os.path.join(K.REPO, "real_research/cross_thread_review_2026_09_26"))
import XR22_common as C
sys.path.pop(0)
NS["C"] = C; NS["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
exec(compile(SRC_POP, "ara6.py:population", "exec"), NS)
PL, popF = NS["PL"], NS["popF"]
exec(compile(SRC_SB, "ara6.py:sepbins", "exec"), NS)
sepbins = NS["sepbins"]
P(f"ARA6 population {len(popF['s_obs'])} pairs; peak RSS {peak_gb():.3f} GB")
NT = dict(np=np, G=K.G, MS=K.MSUN, AU=K.AU, GCAS=2.32e-10, GPRI=1.9e-10, HEES=K.HEES, PARK=K.PARK,
          T_HOST=K.T_HOST, A0=K.A0, BAND=K.BAND, GP=PL["G"], MSP=PL["MSUN"], REPO=K.REPO, sys=sys,
          os=os, math=math, json=json, brentq=__import__("scipy.optimize", fromlist=["brentq"]).brentq,
          erf=__import__("scipy.special", fromlist=["erf"]).erf,
          CubicSpline=__import__("scipy.interpolate", fromlist=["CubicSpline"]).CubicSpline, RB=os.path.join(K.REPO, "rebuild_2026_10_22"), MUT=False,
          P=P, check=check)
exec(compile(SRC_TC, "twr1.py:constants", "exec"), NT)
exec(compile(SRC_TB, "twr1.py:build", "exec"), NT)
G, MS, AU = NT["G"], NT["MS"], NT["AU"]
A0, GPRI = NT["A0"], NT["GPRI"]
SPQ = {f: NT["Screened"](NT["eta_newton"](GPRI, a0), "PQ") for f, a0 in A0.items()}

GPQ = {f: SPQ[f].gamma_avg((popF["g_true"] / K.A0[f]) ** -0.5) for f in K.FOOT}
TAU0 = 2 * PL["G"] * popF["Mt"] * PL["MSUN"] / popF["r3d"] ** 3 + K.T_HOST

def template(B, f):
    return np.array([r["ratio"] for r in sepbins(B, f, boot=4)])

def gam_S(f, T, shape):
    tau = TAU0 / T
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        if shape == "exp":
            S = np.exp(-np.power(np.maximum(tau, 0.0), K.N))
        elif shape == "pow":
            S = 1.0 / (1.0 + np.power(np.maximum(tau, 0.0), K.N))
        else:  # step
            S = np.where(tau > 1.0, 0.0, 1.0)
    S = np.where(tau == 0.0, 1.0, S)
    return np.where(S == 1.0, GPQ[f], np.where(S == 0.0, 1.0, 1 + S * (GPQ[f] - 1)))

def point(f, T, shape, tag):
    t = template(gam_S(f, T, shape), f)
    z = (np.asarray(RBD) - t) / SBD
    c = float(chi2(t))
    return dict(f=f, T=float(T), shape=shape, tag=tag, template=[float(x) for x in t], z=[float(x) for x in z],
                chi2=c, p=float(CHI2DIST.sf(c, 7)), inner4=float(np.sum(z[:4] ** 2)), outer3=float(np.sum(z[4:] ** 2)),
                all_within_1sigma=bool(np.all(np.abs(z) <= 1.0)), all_within_1p96=bool(np.all(np.abs(z) <= 1.96)),
                all_within_2p58=bool(np.all(np.abs(z) <= 2.58)), bins_ok=bool(c <= float(CHI2DIST.isf(0.05, 7))))

# ---------------------------------------------------------------- controls
P("\n== controls")
c1 = point("canonical", K.TS_A4, "pow", "control_pow_A4")
c1a = point("alt", K.TS_A4, "pow", "control_pow_A4")
st_c = point("canonical", TWR1J["G2"]["canonical"]["rows"][0]["T"] if False else 3.651741272548382e-26, "step", "control_step_TWS1")
st_a = point("alt", 2.981698996229883e-26, "step", "control_step_TWS1")
check("K_pow_A4_canonical", abs(c1["chi2"] - 8.186895552153587) <= 1e-4,
      f"S_pow n 0.7 T* 4.216965e-26 canonical chi2 {c1['chi2']:.6f} vs TSS1 addendum 8.186896 (line 1e-4)")
check("K_pow_A4_alt", abs(c1a["chi2"] - 9.117) <= 0.01, f"S_pow n 0.7 T* 4.216965e-26 alt chi2 {c1a['chi2']:.4f} (TSS1 addendum 9.12, line 0.01)")
check("K_step_canonical", abs(st_c["chi2"] - TWS1J["graded"]["canonical"]["F1"]["chi2"]) <= 1e-3,
      f"step at 3.651741e-26 canonical chi2 {st_c['chi2']:.4f} vs TWS1 F1 {TWS1J['graded']['canonical']['F1']['chi2']:.4f}")
check("K_step_alt", abs(st_a["chi2"] - TWS1J["graded"]["alt"]["F1"]["chi2"]) <= 1e-3,
      f"step at 2.981699e-26 alt chi2 {st_a['chi2']:.4f} vs TWS1 F1 {TWS1J['graded']['alt']['F1']['chi2']:.4f}")
# S = 1 and S = 0
for f in K.FOOT:
    t1, t0 = template(GPQ[f], f), template(np.ones_like(GPQ[f]), f)
    RES[f"ctrl_S1_{f}"] = dict(template=[float(x) for x in t1], chi2=float(chi2(t1)))
    RES[f"ctrl_S0_{f}"] = dict(template=[float(x) for x in t0], chi2=float(chi2(t0)))
    P(f"  [{f}] S=1 (bare law) template {np.round(t1, 4).tolist()} chi2 {chi2(t1):.3f}; S=0 chi2 {chi2(t0):.3f}")
RES["ctrl_pow_A4"] = {"canonical": c1, "alt": c1a}
RES["ctrl_step_TWS1"] = {"canonical": st_c, "alt": st_a}
check("K_S1", abs(RES["ctrl_S1_canonical"]["chi2"] - 48.83) <= 0.01 and abs(RES["ctrl_S1_alt"]["chi2"] - 84.54) <= 0.01,
      f"S=1 reproduces the bare law 48.83 / 84.54 ({RES['ctrl_S1_canonical']['chi2']:.3f} / {RES['ctrl_S1_alt']['chi2']:.3f})")
check("K_S0", abs(RES["ctrl_S0_canonical"]["chi2"] - 27.67) <= 0.01, f"S=0 (Newton) gives {RES['ctrl_S0_canonical']['chi2']:.4f} (27.67)")

# ---------------------------------------------------------------- the exp scan
P("\n== the scan: S_exp = exp(-(T/T*)^n), n = 0.7")
TGRID = sorted(set([K.TS_A4] + [10 ** (k / 12) for k in range(-324, -275)]))   # 3.2e-28 .. 5.6e-24
PTS = {}
for f in K.FOOT:
    for T in TGRID:
        r = point(f, T, "exp", "grid"); PTS[f"{f}|{T!r}"] = r
    # the S at the middle of each separation bin (Mt = 1.5 Msun is the population's median; computed per bin below)
    best = min([v for v in PTS.values() if v["f"] == f], key=lambda v: v["chi2"])
    ok = [v for v in PTS.values() if v["f"] == f and v["all_within_1p96"]]
    p05 = [v for v in PTS.values() if v["f"] == f and v["bins_ok"]]
    P(f"\n[{f}] best chi2 {best['chi2']:.3f} (p {best['p']:.3f}) at T* {best['T']:.4g}, all |z| <= 1.96: {best['all_within_1p96']}")
    if ok:
        lo, hi = min(v["T"] for v in ok), max(v["T"] for v in ok)
        P(f"   T* range with all seven bins inside their 95 % CIs: [{lo:.4g}, {hi:.4g}] ({len(ok)} grid points)")
    else:
        P("   NO grid T* puts all seven bins inside their 95 % CIs")
    if p05:
        P(f"   chi2 <= 14.067 (p >= 0.05): [{min(v['T'] for v in p05):.4g}, {max(v['T'] for v in p05):.4g}]")
    P("   T*        chi2    p      template")
    for v in sorted([v for v in PTS.values() if v["f"] == f], key=lambda v: v["T"]):
        P(f"   {v['T']:.4g}  {v['chi2']:7.3f} {v['p']:6.3f}  " + " ".join(f"{x:.3f}" for x in v["template"]))
    RES["footing"][f] = dict(best=best, range_1p96=[min(v["T"] for v in ok), max(v["T"] for v in ok)] if ok else None,
                             range_p05=[min(v["T"] for v in p05), max(v["T"] for v in p05)] if p05 else None)
RES["points"] = PTS
RES["RB"], RES["SB"] = [float(x) for x in RBD], SBD.tolist()
RES["TGRID"] = TGRID
# the screen at the geometric middle of each separation bin (Mt = 1.5 Msun, the pair convention), at each point's T*
MID = [0.5 * (lo + hi) for lo, hi in zip(SEPBINS[:-1], SEPBINS[1:])]
KMID = [2 * K.G * 1.5 * K.MSUN / (m * 1e3 * K.AU) ** 3 + K.T_HOST for m in MID]
for v in PTS.values():
    tau = [k / v["T"] for k in KMID]
    v["S_mid"] = [float(K.S_exp(t, K.N)) if v["shape"] == "exp" else float(K.S_pow(t, K.N)) for t in tau]
RES["bin_mid_kAU"] = MID
P(f"\nfailed checks: {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
K.dump(os.path.join(HERE, "tr_bins.json"), RES)
open(os.path.join(HERE, "tr_bins.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
