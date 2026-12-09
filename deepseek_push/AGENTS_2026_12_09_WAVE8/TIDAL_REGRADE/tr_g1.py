#!/usr/bin/env python3
"""TIDAL_REGRADE stage 2: G1 (Cassini + the solar quadrupole) under the compact-support edge.

Three independent objects, per footing and per T*:
  (a) the template quadrupole from CW1/CQ1's solver with F multiplied by S at every node (TSS1's S-patched solver);
  (b) RGT1's direct l = 2 integrals: tzz_template and the key-variation tzz_sp, with the screen shape swapped;
  (c) the local l = 0 S' push at 1 AU and at 5/12/20/30 kAU (RGT1's / TWA1 A1's formula), and the planets.

The S-prime residual at 1 AU is reported twice: as S'(T(1 AU)) itself (s^2) and as the local push
(dC/dr + 3C/r)/g_N from RGT1's sp_terms.  For the compact edge the local push is exactly zero because
S' = -n u exp(-u)/T underflows at u = (7.93e-14/T*)^0.7; the quadrupole integral is a different object,
sourced where T ~ T* (the shell at r_s = (2 G Msun / T*)^(1/3)), and it is NOT zero.  Both are printed.

    OMP_NUM_THREADS=1 nice -n 15 python3 -B tr_g1.py     -> tr_g1.json / tr_g1.out

Controls: RGT1's stored n 0.7, T* = 10^(-203/8) power-law template 0.657/0.745 x Park, S' 0.772/0.857 x Park,
total 1.4286/1.6023 (line 2 %); TSS1's stored template 0.657/0.745; cq1.json's plain Cassini 6.063/6.601.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, resource
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K
sys.path.insert(0, os.path.join(HERE))
sys.path.insert(0, os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade"))
import rgt1_tss1 as R          # W_Q, nu, sp_terms (module level only; its __main__ block is guarded)

T0 = time.time()
OUT, FAILS = [], []
RES = dict(lane="TIDAL_REGRADE", stage="g1", checks={}, footing={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)

P("TIDAL_REGRADE stage 2 (G1): Cassini and the solar quadrupole, power law vs compact-support edge")
K.check_pins()
CQ1 = K.load_json("cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")
RGT = json.load(open(os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade/rgt1_local.json")))
TSSJ = json.load(open(os.path.join(K.REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1_sun_add1.json")))
TS_A4 = K.TS_A4
NU, WQ, nu = R.nu, R.WQ, R.nu
TH = np.linspace(0, np.pi, 1441); C_, S_ = np.cos(TH), np.sin(TH)
TR = getattr(np, "trapezoid", None) or np.trapz

def Sfun(T_, Tstars, n, shape):
    """Screen value at tide T_ for a scalar T* (numpy-safe, no overflow)."""
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        tau = np.asarray(T_, float) / Tstars
        lt = n * np.log(np.maximum(tau, 1e-300))
        lt = np.minimum(lt, 700.0)
        u = np.exp(lt)
        if shape == "pow":
            return 1.0 / (1.0 + u)
        return np.exp(-u)

def Sp_fun(T_, Tstars, n, shape):
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        tau = np.asarray(T_, float) / Tstars
        lt = np.minimum(n * np.log(np.maximum(tau, 1e-300)), 700.0)
        u = np.exp(lt)
        if shape == "pow":
            return -n * u / np.asarray(T_, float) / (1.0 + u) ** 2
        return -n * u * np.exp(-u) / np.asarray(T_, float)

def Spp_fun(T_, Tstars, n, shape):
    T_ = np.asarray(T_, float)
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        lt = np.minimum(n * np.log(np.maximum(T_ / Tstars, 1e-300)), 700.0)
        u = np.exp(lt)
        if shape == "pow":
            uK = n * u / T_; uKK = n * (n - 1) * u / T_ ** 2
            return -uKK / (1.0 + u) ** 2 + 2 * uK ** 2 / (1.0 + u) ** 3
        return (n * u * np.exp(-u) / T_ ** 2) * (1.0 - n * (1.0 - u))

def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(nu(y)) - gobs / a0, 1e-9, gobs / a0)

def tzz_template(f, Tstars, n, shape, lo=300.0, hi=300.0, nr=2401):
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0); rs = (2 * K.G * K.MSUN / Tstars) ** (1 / 3)
    rg = np.geomspace(rs / lo, rs * hi, nr); v = []
    nue = float(nu(ge / a0))
    for r in rg:
        gs = K.G * K.MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_); m1 = nu(gm / a0) - 1
        Vr = m1 * gs - (m1 - (nue - 1)) * ge * C_; Vt = (m1 - (nue - 1)) * ge * S_
        dk_r = -3 * (3 * C_ ** 2 - 1) / r ** 4; dk_t = -6 * C_ * S_ / r ** 4
        v.append(Sfun(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Tstars, n, shape) * TR((Vr * dk_r + Vt * dk_t) * 2 * np.pi * S_, TH) * r ** 2)
    return TR(np.array(v), rg) / (4 * np.pi)

def tzz_sp(f, Tstars, n, shape, lo=300.0, hi=300.0, nr=2401):
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0); rs = (2 * K.G * K.MSUN / Tstars) ** (1 / 3)
    rg = np.geomspace(rs / lo, rs * hi, nr); v = []
    for r in rg:
        gs = K.G * K.MSUN / r ** 2; gm = np.sqrt(gs ** 2 + ge ** 2 - 2 * gs * ge * C_)
        v.append(Sp_fun(2 * K.G * K.MSUN / r ** 3 + K.T_HOST, Tstars, n, shape) * TR((36 * S_ ** 2 - 24) * WQ(gm, a0) * 2 * np.pi * S_, TH) / r ** 3)
    return TR(np.array(v), rg) / (8 * np.pi)

def sp_push(M, r, a0, ge, Tstars, n, shape):
    """RGT1's local l = 0 S' acceleration dC/dr + 3C/r, SI, for the given shape."""
    M = np.asarray(M, float)[:, None]; r = np.asarray(r, float)[:, None]; mu = R.MU[None, :]
    gs = K.G * M / r ** 2; gm = np.sqrt(np.maximum(gs ** 2 + ge ** 2 - 2 * gs * ge * mu, 1e-300))
    W = np.sum(R.WMU * WQ(gm, a0), 1) / 2
    dW = np.sum(R.WMU * (2 * gm * (nu(gm / a0) - 1)) * (-2 * gs * (gs - ge * mu) / (r * gm)), 1) / 2
    M, r = M[:, 0], r[:, 0]; Kk = 2 * K.G * M / r ** 3 + K.T_HOST; dK = -6 * K.G * M / r ** 4
    S1 = Sp_fun(Kk, Tstars, n, shape); S2 = Spp_fun(Kk, Tstars, n, shape)
    C = S1 * W / 3; dC = (S2 * dK * W + S1 * dW) / 3
    return dC + 3 * C / r

# ---------------------------------------------------------------- control: RGT1's own point
P("\n== control: RGT1's n 0.7, T* = 10^(-203/8) power law")
CTRL = {}
for f in K.FOOT:
    tA = tzz_template(f, TS_A4, 0.7, "pow"); tB = tzz_sp(f, TS_A4, 0.7, "pow")
    qa, qb = 1.5 * abs(tA) / K.PARK, 1.5 * abs(tB) / K.PARK; tot = 1.5 * abs(tA + tB) / K.PARK
    st = RGT["G1"][f]
    CTRL[f] = dict(template_park=qa, sp_park=qb, total_park=tot, Tzz_template=tA, Tzz_sp=tB,
                   stored_template=st["template_park"], stored_sp=st["Sp_park"], stored_total=st["total_park"])
    P(f"  [{f}] template {qa:.4f} x Park (RGT1 {st['template_park']:.4f}); S' {qb:.4f} (RGT1 {st['Sp_park']:.4f}); total {tot:.4f} (RGT1 {st['total_park']:.4f}); sign {np.sign(tA) * np.sign(tB):+.0f}")
    check(f"C_RGT1_{f}", abs(qa / st["template_park"] - 1) <= 0.02 and abs(qb / st["Sp_park"] - 1) <= 0.02,
          f"template {qa:.4f} vs {st['template_park']:.4f}, S' {qb:.4f} vs {st['Sp_park']:.4f} (line 2 %)")
RES["control"] = CTRL
# convergence check on one point
for f in ("canonical",):
    a1 = tzz_sp(f, TS_A4, 0.7, "pow"); a2 = tzz_sp(f, TS_A4, 0.7, "pow", lo=1000.0, hi=1000.0, nr=4001)
    check("C_range", abs(a2 / a1 - 1) <= 1e-3, f"S' integral range check {a2 / a1 - 1:+.1e} (line 1e-3)")

# ---------------------------------------------------------------- the S-prime residual at 1 AU
P("\n== the S-prime residual at 1 AU")
T1 = K.T_1au()
P(f"  T(1 AU) = 2 G Msun / (1 AU)^3 = {T1:.6e} s^-2")
ONE = {}
for f in K.FOOT:
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0)
    row = {}
    for shape in ("pow", "exp"):
        u = (T1 / TS_A4) ** K.N
        row[shape] = dict(S=float(Sfun(T1, TS_A4, K.N, shape)), Sp=float(Sp_fun(T1, TS_A4, K.N, shape)),
                          push=float(sp_push(np.array([K.MSUN]), np.array([K.AU]), a0, ge, TS_A4, K.N, shape)[0]),
                          gN=K.G * K.MSUN / K.AU ** 2, u=float(u))
        row[shape]["push_over_gN"] = row[shape]["push"] / row[shape]["gN"]
    ONE[f] = row
    P(f"  [{f}] at T* = {TS_A4:.6g}: power S {row['pow']['S']:.3e}, S' {row['pow']['Sp']:+.4e} s^2, push/g_N {row['pow']['push_over_gN']:+.3e}")
    P(f"        compact S {row['exp']['S']:.3e}, S' {row['exp']['Sp']:+.4e} s^2, push/g_N {row['exp']['push_over_gN']:+.3e}")
RES["one_au"] = ONE
check("C_exp_Sp_zero", all(ONE[f]["exp"]["Sp"] == 0.0 for f in K.FOOT),
      "compact edge: S'(T(1 AU)) underflows to exactly 0 on both footings (the local residual is zero)")

# ---------------------------------------------------------------- the scan
FIT = json.load(open(os.path.join(HERE, "tr_fit.json"))) if os.path.exists(os.path.join(HERE, "tr_fit.json")) else None
TSCAN = sorted(set([TS_A4] + [10 ** (k / 8) for k in range(-210, -186)] + (FIT["T_scan"] if FIT else [])))
P(f"\n== scan {len(TSCAN)} T* values: {TSCAN[0]:.3g} .. {TSCAN[-1]:.3g}")

# (a) RGT1's integrals at every T*
INT = {}
for f in K.FOOT:
    for Ts in TSCAN:
        tA = tzz_template(f, Ts, K.N, "exp"); tB = tzz_sp(f, Ts, K.N, "exp")
        qa, qb = 1.5 * abs(tA) / K.PARK, 1.5 * abs(tB) / K.PARK
        INT[f"{f}|{Ts!r}"] = dict(T=Ts, f=f, template_park=qa, sp_park=qb, total_park=1.5 * abs(tA + tB) / K.PARK,
                                  Tzz_template=tA, Tzz_sp=tB, aligned=bool(np.sign(tA) == np.sign(tB)),
                                  total_hees=1.5 * abs(tA + tB) / K.HEES)
    P(f"  [{f}] integrals done ({sum(1 for k in INT if k.startswith(f + '|'))} points)")

# (b) the S-patched solver: template Q2, planets, and the Pal 4 / planets tides
P("\n== the S-patched solver (CW1/CQ1), compact edge")
NT = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=K.REPO, sys=sys,
          RB=os.path.join(K.REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check)
TWR1 = open(os.path.join(K.REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a
    return src[i:j]
exec(compile(sl(TWR1, "G, MS, AU, CL = 6.6743e-11", "PLAN = {"), "twr1.py:constants", "exec"), NT)
exec(compile(sl(TWR1, 'SRC = open(os.path.join(REPO, "cw_lanes_2026_11_04', "def qcurve(sv):"), "twr1.py:build", "exec"), NT)
G, MS, AU = NT["G"], NT["MS"], NT["AU"]; A0 = NT["A0"]; GPRI = NT["GPRI"]; eta_newton = NT["eta_newton"]
ADD_S = "        if getattr(s, 'Sfn', None) is not None: _S = s.Sfn(X); Fr = Fr * _S; Ft = Ft * _S   # TIDAL_REGRADE\n"
NSS = NT["build"](NT["SOL_SRC"].replace(NT["ANCHOR"], NT["ANCHOR"] + ADD_S))
class SolverS(NSS["Solver"]):
    def __init__(s, eta, form="PQ", Sfn=None, **k):
        s.Sfn = Sfn; super().__init__(eta, form, **k)
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
ES = {}
for f, a0 in K.A0.items():
    rM = math.sqrt(G * MS / a0); eta = eta_newton(2.32e-10, a0)
    def tide(X, rM=rM):
        return 2 * G * MS / (X * rM) ** 3 + K.T_HOST
    for Ts in TSCAN:
        sv = SolverS(eta, "PQ", Sfn=(lambda X, Ts=Ts: Sfun(tide(X), Ts, K.N, "exp")))
        Q2 = sv.q() * 1.5 * a0 / rM
        an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS / (r * AU) ** 2 / PLAN[nm][1]
              for nm, (r, _) in PLAN.items()}
        ES[f"{f}|{Ts!r}"] = dict(T=Ts, f=f, Q2=Q2, park=Q2 / K.PARK, hees=Q2 / K.HEES, planets=an, worst_planet=max(an.values()))
    P(f"  [{f}] solver done")
RES["solver"] = ES

# merge and summarize per T*
ROWS = {}
for f in K.FOOT:
    for Ts in TSCAN:
        a = INT[f"{f}|{Ts!r}"]; b = ES[f"{f}|{Ts!r}"]
        ROWS[f"{f}|{Ts!r}"] = dict(a, solver_park=b["park"], solver_hees=b["hees"], planets=b["planets"], worst_planet=b["worst_planet"],
                                   total_Q2_s2=b["Q2"])
P("\n== G1 per T*: total = template (RGT1 integral) + S' quadrupole (RGT1 integral); solver template beside")
for f in K.FOOT:
    P(f"\n[{f}]  (Park 5.2e-27 s^-2, Hees 9.0e-27)")
    P("   T*        template   S'      total   xPark  xHees   solver  worst planet  word")
    for Ts in TSCAN:
        r = ROWS[f"{f}|{Ts!r}"]
        word = "PASSES" if r["total_park"] <= 1.0 else "FAILS"
        P(f"   {Ts:.4g}  {r['template_park']:8.4f} {r['sp_park']:7.4f} {r['total_park']:8.4f} {r['total_park']:6.3f} {r['total_hees']:6.3f}   {r['solver_park']:6.4f}  {r['worst_planet']:.2e}      {word}")
    RES["footing"][f] = dict(rows=[ROWS[f"{f}|{Ts!r}"] for Ts in TSCAN])
    okT = [Ts for Ts in TSCAN if ROWS[f"{f}|{Ts!r}"]["total_park"] <= 1.0]
    P(f"   G1 <= Park for T* <= {max(okT):.4g}" if okT else "   G1 > Park at every scanned T*")
RES["rows"] = ROWS
RES["TSCAN"] = TSCAN

# ---------------------------------------------------------------- Pal 4 and the planets' tides
P("\n== Pal 4 and the planets: the screen values")
T_PAL = (2.512e-29, 1.660e-28)
RES["pal4"] = {}
for f in K.FOOT:
    for Ts in (TS_A4,) + tuple(TSCAN[::max(1, len(TSCAN) // 4)]):
        s_lo, s_hi = float(Sfun(T_PAL[0], Ts, K.N, "exp")), float(Sfun(T_PAL[1], Ts, K.N, "exp"))
        s_lo_p, s_hi_p = float(Sfun(T_PAL[0], Ts, K.N, "pow")), float(Sfun(T_PAL[1], Ts, K.N, "pow"))
        RES["pal4"][f"{f}|{Ts!r}"] = dict(T=Ts, f=f, S_exp=[s_lo, s_hi], S_pow=[s_lo_p, s_hi_p],
                                          u=[float((T_PAL[0] / Ts) ** K.N), float((T_PAL[1] / Ts) ** K.N)])
        P(f"  [{f}] T* {Ts:.4g}: S_exp {s_lo:.6f}-{s_hi:.6f}; S_pow {s_lo_p:.6f}-{s_hi_p:.6f}; u {RES['pal4'][f'{f}|{Ts!r}']['u'][0]:.2e}-{RES['pal4'][f'{f}|{Ts!r}']['u'][1]:.2e}")
RES["T_pal4"] = T_PAL

# ---------------------------------------------------------------- G6 word from P4R1's cells (read, not recomputed)
P4 = K.load_json("closure_2026_12_08/P4R1_pal4_robustness/p4r1.json")
RES["g6"] = {}
for f in K.FOOT:
    c = P4["results"][f]["cells"]
    RES["g6"][f] = dict(central=dict(Delta=c["central"]["Delta"], p_R=c["central"]["p_R"], word=c["central"]["word"]),
                        corner=dict(Delta=c["corner"]["Delta"], p_R=c["corner"]["p_R"], word=c["corner"]["word"]),
                        lane_word=P4["words"][f] if isinstance(P4.get("words"), dict) else P4.get("words"))
    P(f"  [{f}] G6 Pal 4: central {c['central']['Delta']:+.2f} p {c['central']['p_R']:.3f} {c['central']['word']}; corner {c['corner']['Delta']:+.2f} p {c['corner']['p_R']:.3f} {c['corner']['word']}")
# the field-change bound (RGT1's construction) at each scanned T*
P("\n== Pal 4 field-change bound (RGT1's delta) under the compact edge")
PAL = {"canonical": dict(xe=0.092, D_aq=15.09, s_aq=2.131, D20=2.57, s20=1.329),
       "alt": dict(xe=0.084, D_aq=17.08, s_aq=2.222, D20=2.65, s20=1.338)}
RES["g6_carrier"] = {}
for f in K.FOOT:
    a0 = K.A0[f]; p = PAL[f]; M = 2 * 29800 * K.MSUN; a = 23 * K.PC / 1.305; ge = p["xe"] * a0
    r = np.geomspace(0.01 * a, 20 * a, 4001)
    gin = K.G * M * r / (r ** 2 + a ** 2) ** 1.5
    Hrr = K.G * M * (a ** 2 - 2 * r ** 2) / (r ** 2 + a ** 2) ** 2.5; Htt = K.G * M / (r ** 2 + a ** 2) ** 1.5
    THh = np.sqrt(2 / 3 * (Hrr ** 2 + 2 * Htt ** 2)); Kk = THh + K.T_HOST
    mu = np.polynomial.legendre.leggauss(48); gm = np.sqrt(gin[:, None] ** 2 + ge ** 2 - 2 * gin[:, None] * ge * mu[0][None, :])
    Wv = np.sum(mu[1] * WQ(gm, a0), 1) / 2
    xtra = (nu(np.sqrt(gin ** 2 + ge ** 2) / a0) - 1) * gin
    for Ts in TSCAN:
        Av = Sp_fun(Kk, Ts, K.N, "exp") * Wv * (2 / 3) * Htt / THh
        Bv = Sp_fun(Kk, Ts, K.N, "exp") * Wv * (2 / 3) * (Hrr - Htt) / THh
        dsp = -0.5 * (np.gradient(Av, r) + np.gradient(Bv, r) + 2 * Bv / r)
        delta = float(np.max(((1 - Sfun(Kk, Ts, K.N, "exp")) * xtra + np.abs(dsp)) / xtra))
        s_ch = (p["D_aq"] - p["D20"]) / (p["s_aq"] - p["s20"]); dsig = p["s_aq"] * delta / 2
        Dlo = p["D_aq"] - 3 * s_ch * dsig
        RES["g6_carrier"][f"{f}|{Ts!r}"] = dict(T=Ts, f=f, Kmax=float(Kk.max()), Smin=float(np.min(Sfun(Kk, Ts, K.N, "exp"))),
                                                delta=delta, Delta_lower=Dlo, word="NEWTON PREFERRED" if Dlo >= 3.84 else "NOT EVALUABLE")
    vals = [v for k, v in RES["g6_carrier"].items() if v["f"] == f]
    P(f"  [{f}] delta {min(v['delta'] for v in vals):.4f}-{max(v['delta'] for v in vals):.4f}; Delta_lower {min(v['Delta_lower'] for v in vals):+.2f} to {max(v['Delta_lower'] for v in vals):+.2f} (line +3.84)")

P(f"\nfailed checks: {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
K.dump(os.path.join(HERE, "tr_g1.json"), RES)
open(os.path.join(HERE, "tr_g1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
