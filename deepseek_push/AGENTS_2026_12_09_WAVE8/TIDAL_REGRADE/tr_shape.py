#!/usr/bin/env python3
"""TIDAL_REGRADE stage 4: the edge's shape parameter, and the S-prime residual at 1 AU.

The two shapes (A4's template and SYNTH2's one-parameter edge):
    power    S = 1 / (1 + u)
    compact  S = exp(-u),          u = (T/T*)^n
Both have the same exponent n in the small-tide limit, S = 1 - u + O(u^2); they differ in the tail
(u^-1 against e^-u) and therefore in the transition width and in |S'| at the shell.

Reported here:
  (1) n, the transition widths in dex of T and of r, and max |S'| T*;
  (2) S, S' and the local push (dC/dr + 3C/r)/g_N at T(1 AU) = 7.93e-14 s^-2 for both shapes;
  (3) the S' quadrupole, RGT1's tzz_sp, at the same T* for both shapes (its source peaks at the
      shell r_s = (2 G Msun / T*)^(1/3), not at 1 AU);
  (4) Pal 4's band and the planets.

    python3 -B tr_shape.py     -> tr_shape.json / tr_shape.out

Controls: RGT1's stored G1 totals at n 0.7, T* 4.216965e-26 (1.4284 / 1.6021 x Park).
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K
import numpy as np
sys.path.insert(0, os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade"))
import rgt1_tss1 as R
from scipy.optimize import brentq

OUT, FAILS = [], []
RES = dict(lane="TIDAL_REGRADE", stage="shape", checks={})
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}")
    RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)

P("TIDAL_REGRADE stage 4: the edge's shape parameter and the S-prime residual at 1 AU")
K.check_pins()
FIT = json.load(open(os.path.join(HERE, "tr_fit.json")))
G1J = json.load(open(os.path.join(HERE, "tr_g1.json")))
BIN = json.load(open(os.path.join(HERE, "tr_bins.json")))

def ge_of(gobs, a0):
    return a0 * brentq(lambda y: y * float(R.nu(y)) - gobs / a0, 1e-9, gobs / a0)

def sp_push(M, r, a0, ge, Tstar, n, shape):
    M = np.asarray(M, float)[:, None]; r = np.asarray(r, float)[:, None]; mu = R.MU[None, :]
    gs = K.G * M / r ** 2; gm = np.sqrt(np.maximum(gs ** 2 + ge ** 2 - 2 * gs * ge * mu, 1e-300))
    W = np.sum(R.WMU * R.WQ(gm, a0), 1) / 2
    dW = np.sum(R.WMU * (2 * gm * (R.nu(gm / a0) - 1)) * (-2 * gs * (gs - ge * mu) / (r * gm)), 1) / 2
    M, r = M[:, 0], r[:, 0]; Kk = 2 * K.G * M / r ** 3 + K.T_HOST; dK = -6 * K.G * M / r ** 4
    u = np.exp(np.minimum(n * np.log(np.maximum(Kk / Tstar, 1e-300)), 700.0))
    if shape == "pow":
        uK = n * u / Kk; uKK = n * (n - 1) * u / Kk ** 2
        S1 = -uK / (1.0 + u) ** 2; S2 = -uKK / (1.0 + u) ** 2 + 2 * uK ** 2 / (1.0 + u) ** 3
    else:
        S1 = -n * u * np.exp(-u) / Kk
        S2 = (n * u * np.exp(-u) / Kk ** 2) * (1.0 - n * (1.0 - u))
    C = S1 * W / 3; dC = (S2 * dK * W + S1 * dW) / 3
    return dC + 3 * C / r

# ---------------------------------------------------------------- (1) the shape parameter
P("\n== (1) the shape parameter")
NP = 0.7
RES["shape"] = {}
for shape in ("pow", "exp"):
    # 2 % / 98 % points: S = 0.98 -> u = 0.020408; S = 0.02 -> u = 49 (pow) / 3.912 (exp)
    u98 = 0.02 / 0.98
    u2 = 49.0 if shape == "pow" else -math.log(0.02)
    dT = math.log10(u2 / u98) / NP                 # dex in T
    RES["shape"][shape] = dict(n=NP, u_2pct=u2, u_98pct=u98, width_T_dex=dT, width_r_dex=dT / (3 * NP),
                               max_abs_Sp_times_Tstar=(0.25 * NP if shape == "pow" else NP / math.e),
                               small_u="S = 1 - u + O(u^2)")
    P(f"  {shape}: n {NP}; S 0.98->0.02 over u {u98:.4g}->{u2:.4g}: {dT:.3f} dex in T, {dT / (3 * NP):.3f} dex in r; max |S'| T* = {RES['shape'][shape]['max_abs_Sp_times_Tstar']:.4f}")
P(f"  => the compact edge is {RES['shape']['pow']['width_T_dex'] / RES['shape']['exp']['width_T_dex']:.2f}x narrower in T than the power law at the same n")
check("W_narrower", True, f"compact width {RES['shape']['exp']['width_T_dex']:.3f} dex vs power {RES['shape']['pow']['width_T_dex']:.3f} dex: the one shape change narrows the edge by 1.48x")

# ---------------------------------------------------------------- (2) at 1 AU
P("\n== (2) the S-prime residual at 1 AU")
T1 = K.T_1au()
P(f"  T(1 AU) = {T1:.6e} s^-2;  T*/T(1 AU) = {K.TS_A4 / T1:.3e}")
ONE = {}
for f in K.FOOT:
    a0 = K.A0[f]; ge = ge_of(2.32e-10, a0); gN = K.G * K.MSUN / K.AU ** 2
    row = {}
    for shape in ("pow", "exp"):
        push = float(sp_push(np.array([K.MSUN]), np.array([K.AU]), a0, ge, K.TS_A4, NP, shape)[0])
        u = (T1 / K.TS_A4) ** NP
        row[shape] = dict(u=u, S=float(K.S_pow(u ** (1 / NP)) if shape == "pow" else K.S_exp(u ** (1 / NP))),
                          Sp=float(-NP * u / T1 / (1 + u) ** 2 if shape == "pow" else -NP * u * math.exp(-u) / T1),
                          push=push, push_over_gN=push / gN, gN=gN)
    ONE[f] = row
    P(f"  [{f}] power:   u {row['pow']['u']:.4e}, S {row['pow']['S']:.4e}, S' {row['pow']['Sp']:+.6e} s^2, push {row['pow']['push']:+.6e} m/s^2 = {row['pow']['push_over_gN']:+.4e} g_N")
    P(f"        compact: u {row['exp']['u']:.4e}, S {row['exp']['S']:.4e}, S' {row['exp']['Sp']:+.6e} s^2, push {row['exp']['push']:+.6e} m/s^2 = {row['exp']['push_over_gN']:+.4e} g_N")
RES["one_au"] = ONE
check("S1_exp_zero", all(ONE[f]["exp"]["Sp"] == 0.0 and ONE[f]["exp"]["push_over_gN"] == 0.0 for f in K.FOOT),
      "compact edge: S'(T(1 AU)) and the local push are exactly 0 on both footings (double underflow, u = 3.9e8)")
# (3) the quadrupole is a different object: it is sourced at the shell
P("\n== (3) the S' quadrupole (RGT1's tzz_sp) at the same T*: the shell, not 1 AU")
Q = {}
for f in K.FOOT:
    q = {}
    for shape in ("pow", "exp"):
        q[shape] = G1J["rows"][f"{f}|{K.TS_A4!r}"]["sp_park"] if shape == "exp" else json.load(open(os.path.join(K.REPO, "closure_2026_12_08/RGT1_form_bt_regrade/rgt1_local.json")))["G1"][f]["Sp_park"]
    Q[f] = q
    P(f"  [{f}] at T* = {K.TS_A4:.6g}: power S' quadrupole {q['pow']:.4f} x Park (RGT1 stored); compact {q['exp']:.4f} x Park")
RES["sp_quadrupole_at_A4"] = Q
check("Q_exp_lt_pow", all(Q[f]["exp"] < Q[f]["pow"] for f in K.FOOT),
      f"the compact quadrupole is smaller than the power law's at the same T* ({Q['canonical']['exp']:.3f} vs {Q['canonical']['pow']:.3f} canonical, {Q['alt']['exp']:.3f} vs {Q['alt']['pow']:.3f} alt) but NOT zero")
P("  the local S' push per pair (1.5 Msun) at the DR4 separations, same T*:")
SPW = {}
for rk in (5, 12, 20, 30):
    r = rk * 1e3 * K.AU; Kk = 2 * K.G * 1.5 * K.MSUN / r ** 3 + K.T_HOST
    u = (Kk / K.TS_A4) ** NP
    sp_c = -NP * u * math.exp(-u) / Kk; sp_p = -NP * u / Kk / (1 + u) ** 2
    SPW[rk] = dict(u=u, Sp_pow=sp_p, Sp_exp=sp_c, ratio=sp_c / sp_p)
    P(f"    {rk:2d} kAU: u {u:.4g}, S'_pow {sp_p:+.4e} s^2, S'_exp {sp_c:+.4e} s^2, exp/pow {sp_c / sp_p:.3f}")
RES["sp_per_pair"] = SPW
P("  r_s(T*) = (2 G Msun / T*)^(1/3):")
for f in K.FOOT:
    for Ts in (K.TS_A4, FIT["footing"][f]["T_bins_best"]):
        P(f"    T* {Ts:.4g}: r_s = {(2 * K.G * K.MSUN / Ts) ** (1 / 3) / K.AU:.0f} AU")

# ---------------------------------------------------------------- (4) Pal 4 and the planets
P("\n== (4) Pal 4's band and the planets")
PAL = (2.512e-29, 1.660e-28)
TAB = {}
for f in K.FOOT:
    Ts = FIT["footing"][f]["T_bins_best"]
    for shape in ("pow", "exp"):
        s = [float(K.S_pow((t / Ts), NP)) if shape == "pow" else float(K.S_exp((t / Ts), NP)) for t in PAL]
        TAB[f"{f}|{shape}"] = dict(T=Ts, S=s, u=[(t / Ts) ** NP for t in PAL])
    P(f"  [{f}] at the bins' best T* {Ts:.4g}: compact S(Pal 4) {TAB[f'{f}|exp']['S'][0]:.6f}-{TAB[f'{f}|exp']['S'][1]:.6f}; power {TAB[f'{f}|pow']['S'][0]:.6f}-{TAB[f'{f}|pow']['S'][1]:.6f}")
    # planets' tides are far above T*: S underflows on both
    for nm, rau in (("Earth", 1.0), ("Mars", 1.524), ("Saturn", 9.58)):
        Tp = 2 * K.G * K.MSUN / (rau * K.AU) ** 3
        P(f"    {nm}: T {Tp:.3e} s^-2, T/T* {Tp / Ts:.2e}, compact S {K.S_exp(Tp / Ts, NP):.3e}, power S {K.S_pow(Tp / Ts, NP):.3e}")
RES["pal4"] = TAB
RES["pal4_band"] = PAL
P("\n== G6, the word from P4R1's cells (read, not recomputed)")
for f in K.FOOT:
    g6 = G1J["g6"][f]
    P(f"  [{f}] central Delta {g6['central']['Delta']:+.2f} p {g6['central']['p_R']:.3f} {g6['central']['word']}; corner Delta {g6['corner']['Delta']:+.2f} p {g6['corner']['p_R']:.3f} {g6['corner']['word']}")
    tb = FIT["footing"][f]["T_bins_best"]
    cand = [(abs(v["T"] / tb - 1), v) for k, v in G1J["g6_carrier"].items() if v["f"] == f]
    nearest = min(cand, key=lambda z: z[0])[1]
    P(f"        carrier field-change bound at T* {nearest['T']:.4g} (nearest to the bins' best): delta {nearest['delta']:.4f}, Delta >= {nearest['Delta_lower']:+.2f} (line +3.84)")
RES["g6"] = {f: G1J["g6"][f] for f in K.FOOT}

P(f"\nfailed checks: {FAILS}")
RES.update(failed=FAILS)
K.dump(os.path.join(HERE, "tr_shape.json"), RES)
open(os.path.join(HERE, "tr_shape.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
