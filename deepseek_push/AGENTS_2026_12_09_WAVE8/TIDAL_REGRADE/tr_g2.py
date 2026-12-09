#!/usr/bin/env python3
"""TIDAL_REGRADE stage 3: G2's pooled gamma (Arm A's band) under the compact-support edge.

TWR1/TSS1's registered pipeline block, exec'd from source after the pins: CW1's four 30,000-pair PQ populations
(common random numbers, the same seeds), the registered fit, and the same controls (K0: n = infinity at TWS1's
point 1.17875/1.22625; K1: S = 1 bare 1.146875/1.206875; K2: S = 0 0.9925/1.013125).

Two rows per point:
  template  gam = 1 + S(T_pair)(gamma_PQ - 1)                     -- the row TSS1/TWR1 grade;
  carrier   gam += (dC/dr + 3C/r)/g_N   (RGT1's local S' push)     -- the row RGT1 grades.
The compact edge zeroes the local push where u >> 1 (inside ~10 kAU) but not at 20-30 kAU, where u ~ 0.15-0.4.

    OMP_NUM_THREADS=1 nice -n 15 python3 -B tr_g2.py     -> tr_g2.json / tr_g2.out
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, resource, inspect, contextlib, io
sys.dont_write_bytecode = True
import numpy as np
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
RES = dict(lane="TIDAL_REGRADE", stage="g2", checks={}, points={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)

P("TIDAL_REGRADE stage 3 (G2): pooled gamma, power law / compact-support edge / compact + S' carrier")
K.check_pins()
TWR1J = K.load_json("closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")
CW1J = K.load_json("cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")
TWR1 = open(os.path.join(K.REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a
    return src[i:j]
NT = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=K.REPO, sys=sys,
          RB=os.path.join(K.REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check, inspect=inspect,
          contextlib=contextlib, io=io, CW1J=CW1J, FAILS=FAILS, RES=RES)
exec(compile(sl(TWR1, "G, MS, AU, CL = 6.6743e-11", "PLAN = {"), "twr1.py:constants", "exec"), NT)
exec(compile(sl(TWR1, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):"), "twr1.py:build", "exec"), NT)
exec(compile(sl(TWR1, "# ---------------- the pipeline (read only)", "# ---------------- grid ----------------"), "twr1.py:pipeline", "exec"), NT)
SAVED, fit, vt_custom, draw, GP, MSP = (NT[k] for k in ("SAVED", "fit", "vt_custom", "draw", "GP", "MSP"))
A0, GPRI, eta_newton, Screened = NT["A0"], NT["GPRI"], NT["eta_newton"], NT["Screened"]
SPQ = {f: Screened(eta_newton(GPRI, a0), "PQ") for f, a0 in A0.items()}

def Sarr(tau, shape, n=K.N):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        lt = np.minimum(n * np.log(np.maximum(tau, 1e-300)), 700.0)
        u = np.exp(lt)
        if shape == "pow":
            return 1.0 / (1.0 + u)
        if shape == "exp":
            return np.exp(-u)
        return np.where(tau > 1.0, 0.0, 1.0)      # step

def mix(S, g):
    return np.where(S == 1.0, g, np.where(S == 0.0, 1.0, 1 + S * (g - 1)))

def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(R.nu(y)) - gobs / a0, 1e-9, gobs / a0)

def sp_push(M, r, a0, ge, Tstar, shape, n=K.N):
    M = np.asarray(M, float)[:, None]; r = np.asarray(r, float)[:, None]; mu = R.MU[None, :]
    gs = K.G * M / r ** 2; gm = np.sqrt(np.maximum(gs ** 2 + ge ** 2 - 2 * gs * ge * mu, 1e-300))
    W = np.sum(R.WMU * R.WQ(gm, a0), 1) / 2
    dW = np.sum(R.WMU * (2 * gm * (R.nu(gm / a0) - 1)) * (-2 * gs * (gs - ge * mu) / (r * gm)), 1) / 2
    M, r = M[:, 0], r[:, 0]; Kk = 2 * K.G * M / r ** 3 + K.T_HOST; dK = -6 * K.G * M / r ** 4
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        u = np.exp(np.minimum(n * np.log(np.maximum(Kk / Tstar, 1e-300)), 700.0))
        if shape == "pow":
            uK = n * u / Kk; uKK = n * (n - 1) * u / Kk ** 2
            S1 = -uK / (1.0 + u) ** 2; S2 = -uKK / (1.0 + u) ** 2 + 2 * uK ** 2 / (1.0 + u) ** 3
        else:
            S1 = -n * u * np.exp(-u) / Kk
            S2 = (n * u * np.exp(-u) / Kk ** 2) * (1.0 - n * (1.0 - u))
    C = S1 * W / 3; dC = (S2 * dK * W + S1 * dW) / 3
    return dC + 3 * C / r

def gpool(f, T, shape, carrier=False, set_="S4"):
    pops = SAVED[f] if set_ == "S4" else EXT
    out = []
    a0 = A0[f]; ge = ge_of(2.32e-10, a0)
    for k_, pop in enumerate(pops):
        tau = (2 * GP * pop["Mt"] * MSP / pop["r3d"] ** 3 + K.T_HOST) / T
        gam = mix(Sarr(tau, shape), SPQ[f].gamma_avg((pop["g_true"] / a0) ** -0.5))
        if carrier:
            dg = np.empty_like(gam)
            M = pop["Mt"] * MSP; rr = pop["r3d"]
            for i in range(0, rr.size, 20000):
                dg[i:i + 20000] = sp_push(M[i:i + 20000], rr[i:i + 20000], a0, ge, T, shape)
            gam = gam + dg / (K.G * M / rr ** 2)
        out.append(fit(f, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop,
                       np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0 if set_ == "S4" else 1])))
    return float(np.mean(out)), float(np.std(out)), out

EXT = [draw(np.random.default_rng(20261209)) for _ in range(16)]

P("\n== controls (TWR1's own rows)")
CTRL = {}
for f in K.FOOT:
    g1 = float(np.mean([
        fit(f, vt_custom(pop, np.sqrt(np.maximum(SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5), 0))), pop,
            np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0])) for k_, pop in enumerate(SAVED[f])]))
    g0 = float(np.mean([fit(f, vt_custom(pop, np.ones_like(pop["g_true"])), pop,
                              np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0])) for k_, pop in enumerate(SAVED[f])]))
    TST = {"canonical": 3.651741272548382e-26, "alt": 2.981698996229883e-26}[f]
    gs = gpool(f, TST, "step")[0]
    ref = TWR1J["G2"][f]["rows"]
    CTRL[f] = dict(S1=g1, S0=g0, step=gs, ref_S1=ref[0]["mean"], ref_S0=ref[-1]["mean"], ref_step=1.17875 if f == "canonical" else 1.22625)
    P(f"  [{f}] S=1 {g1:.5f} (TWR1 {ref[0]['mean']:.5f}); S=0 {g0:.5f} ({ref[-1]['mean']:.5f}); step at {TST:.4g} {gs:.5f} ({CTRL[f]['ref_step']})")
    check(f"K0_step_{f}", abs(gs - CTRL[f]["ref_step"]) <= 1e-4, f"step at TWS1's point {gs:.5f} vs TWR1 {CTRL[f]['ref_step']} (line 1e-4)")
    check(f"K1_S1_{f}", abs(g1 - ref[0]["mean"]) <= 1e-4, f"S=1 {g1:.5f} vs TWR1 {ref[0]['mean']:.6f} (line 1e-4)")
    check(f"K2_S0_{f}", abs(g0 - ref[-1]["mean"]) <= 1e-4, f"S=0 {g0:.5f} vs TWR1 {ref[-1]['mean']:.6f} (line 1e-4)")
RES["controls"] = CTRL

FIT = json.load(open(os.path.join(HERE, "tr_fit.json"))) if os.path.exists(os.path.join(HERE, "tr_fit.json")) else None
TLIST = FIT["T_g2"] if FIT else [4.216965034285822e-26, 5.623413251903491e-26, 7.498942093324559e-26,
                                 1e-25, 1.211527658628585e-25, 2.154434690031878e-25, 4.641588833612792e-25]
P(f"\n== graded points: {[f'{t:.4g}' for t in TLIST]}")
for f in K.FOOT:
    for shape in ("pow", "exp"):
        for T in ([K.TS_A4] if shape == "pow" else TLIST):
            m, s, each = gpool(f, T, shape)
            RES["points"][f"{f}|{shape}|{T!r}"] = dict(f=f, shape=shape, T=T, mean=m, spread=s, each=each,
                                                      in_band=bool(K.BAND[f][0] <= m <= K.BAND[f][1]), carrier=False)
            P(f"  [{f}] {shape} T* {T:.4g}: template gamma {m:.4f} +- {s:.4f} -> {'IN' if K.BAND[f][0] <= m <= K.BAND[f][1] else 'OUT OF'} band {K.BAND[f]}")
for f in K.FOOT:
    for T in TLIST:
        m, s, each = gpool(f, T, "exp", carrier=True)
        RES["points"][f"{f}|exp+sp|{T!r}"] = dict(f=f, shape="exp+sp", T=T, mean=m, spread=s, each=each,
                                                 in_band=bool(K.BAND[f][0] <= m <= K.BAND[f][1]), carrier=True)
        P(f"  [{f}] exp+S' carrier T* {T:.4g}: gamma {m:.4f} +- {s:.4f} -> {'IN' if K.BAND[f][0] <= m <= K.BAND[f][1] else 'OUT OF'} band")

P(f"\nfailed checks: {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
K.dump(os.path.join(HERE, "tr_g2.json"), RES)
open(os.path.join(HERE, "tr_g2.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
