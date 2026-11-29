#!/usr/bin/env python3
"""EFD1 design (FROZEN_CRITERIA.md section 1 and the draw rules of section 2): the break k_b by the giants' rule, the sigma
ratios per amplitude (CLASS spectrum of the N-body; EH spectrum of the forest halo model), B - 1 at the CMB's smallest
scale, sigma_8 ratios, KA-D; then CLA3's linear pre-screen with the boosted field for the 9.4 seeds (reported), the 9.0
draw order and the 10.45 draw.  nice -n 19 python3 -s -E -B efd1_design.py -> efd1_design.json / .out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
S = json.load(open(os.path.join(HERE, "cla4_setup.json"))); C = S["cosmo"]
h, rho_m0 = C["h"], C["Om"] * C["rhoc0"]; FB, XS = S["FB_ref"], S["XS"]
QS = (1.09, 2.12, 3.55); AS = [q * q - 1 for q in QS]; A3 = AS[-1]; PEXP = 4.0
kP = np.array(S["pk"]["k_per_Mpc"]); PP = np.array(S["pk"]["P_Mpc3"])
slope_hi = (math.log(PP[-1]) - math.log(PP[-20])) / (math.log(kP[-1]) - math.log(kP[-20]))
KI = np.geomspace(1e-4, 1e4, 200000)
lk = np.log(KI); PI = np.exp(np.interp(lk, np.log(kP), np.log(PP))); hi = lk > math.log(kP[-1])
PI[hi] = np.exp(math.log(PP[-1]) + slope_hi * (lk[hi] - math.log(kP[-1])))
def f_of(k, kb): return np.ones_like(k) if kb <= 0 else (k / kb) ** PEXP / (1 + (k / kb) ** PEXP)
def W(x): x = np.maximum(x, 1e-6); return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
def sig(R_Mpc, A=0.0, kb=1.0, P=PI, K=KI):
    B = 1 + A * f_of(K, kb) if A > 0 else 1.0
    return math.sqrt(np.trapz(P * B * W(K * R_Mpc) ** 2 * K ** 2, K) / (2 * math.pi ** 2))
def RL_Mpc(T): return (3 * XS / (1 - FB) * 10 ** T / (4 * math.pi * rho_m0)) ** (1 / 3) / 1000.0
TS = (9.0, 9.4, 10.45); TIN = (8.824, 9.224, 10.274)
R = {T: RL_Mpc(T) for T in TS + TIN}; R8 = 8.0 / h
s0 = {T: sig(R[T]) for T in R}; s80 = sig(R8)
P(f"R_L (comoving Mpc): " + ", ".join(f"{T}: {R[T]:.4f}" for T in TS + TIN) + f"; sigma at A = 0: " + ", ".join(f"{T}: {s0[T]:.4f}" for T in TS) + f"; sigma_8 {s80:.4f} (setup {C['sigma8']:.4f})")
GRID = np.geomspace(0.1, 100, 601)
rat = np.array([sig(R[10.45], A3, kb) / s0[10.45] for kb in GRID])
ok = np.where(rat <= 1.02)[0]; KB = float(GRID[ok.min()])
P(f"k_b rule: smallest k_b on geomspace(0.1, 100, 601) with sigma(R_L(10.45)) ratio <= 1.02 at A3 = {A3:.4f}: k_b = {KB:.5f} / Mpc "
  f"(ratio {rat[ok.min()]:.5f}; previous grid point {GRID[ok.min() - 1]:.5f} gives {rat[ok.min() - 1]:.5f}); monotone in k_b: {bool(np.all(np.diff(rat) <= 1e-12))}")
# EH spectrum of the forest halo model (CFG556 through FWN1R's library, read-only)
sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_11_14", "FWN1R_blind_split_f_ceiling")); import fwn1r_lib as X; sys.path.pop(0)
L = X.rec()["L"]; hE = L["h"]; KG, PK = L["_KG"], L["_PK"]
def sigE(R_Mpch, A=0.0):
    B = 1 + A * f_of(KG * hE, KB) if A > 0 else 1.0
    return math.sqrt(np.trapz(PK * B * W(KG * R_Mpch) ** 2 * KG ** 2, KG) / (2 * math.pi ** 2))
des = dict(lane="EFD1", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], f="y^4 / (1 + y^4)",
           p=PEXP, k_b=KB, A=dict(zip(("A1", "A2", "A3"), AS)), q=dict(zip(("A1", "A2", "A3"), QS)), R_L_Mpc={str(k): v for k, v in R.items()}, amps={})
P("\nper amplitude: sigma ratios at R_L(9.0), R_L(9.4), R_L(10.45) [input masses 8.824 / 9.224 / 10.274], sigma_8 ratio, B - 1 at 0.2 / Mpc; EH (forest) sigma ratios at the same R (Mpc/h)")
kad = True
for nm, A in zip(("A1", "A2", "A3"), AS):
    r = {T: sig(R[T], A, KB) / s0[T] for T in TS + TIN}; r8 = sig(R8, A, KB) / s80; bc = A * float(f_of(np.array([0.2]), KB)[0])
    rE = {T: sigE(R[T] * hE, A) / sigE(R[T] * hE) for T in TS}; r8E = sigE(8.0, A) / sigE(8.0)
    kad &= r[10.45] <= 1.02 + 1e-12 and r[9.4] >= 1.0
    des["amps"][nm] = dict(A=A, ratio={str(T): v for T, v in r.items()}, sigma8_ratio=r8, B_minus_1_at_0p2=bc, EH_ratio={str(T): v for T, v in rE.items()}, EH_sigma8_ratio=r8E)
    P(f"  {nm} A {A:.4f}: CLASS {r[9.0]:.4f} / {r[9.4]:.4f} / {r[10.45]:.4f} [{r[8.824]:.4f} / {r[9.224]:.4f} / {r[10.274]:.4f}]; sigma_8 x {r8:.5f}; "
      f"B - 1 at 0.2/Mpc {bc:.2e} ({'CMB untouched' if bc <= 1e-3 else 'CMB TOUCHED'}); EH {rE[9.0]:.4f} / {rE[9.4]:.4f} / {rE[10.45]:.4f}, sigma_8 x {r8E:.5f}")
rU = {T: sig(R[T], A3, 0.0) / s0[T] for T in TS}
P(f"  MU-G (f = 1 at all k, A3): sigma ratio {rU[9.0]:.4f} / {rU[9.4]:.4f} / {rU[10.45]:.4f} (= sqrt(1 + A3) = {math.sqrt(1 + A3):.4f})")
des["MU_G_ratio"] = {str(T): v for T, v in rU.items()}
des["KA_D"] = bool(kad); P(f"KA-D (10.45 <= 2 % at every A; 9.4 never falls): {'PASS' if kad else 'FAIL'}")
# frontier (reported, design information): largest sigma(9.4) ratio at 10.45 = 1.02 over the k_b grid
fr = []
for kb in GRID[::10]:
    lo, hi_ = -6.0, 6.0                                   # bisection in log10 A
    if sig(R[10.45], 10 ** hi_, kb) / s0[10.45] < 1.02: fr.append((float(kb), float("inf"), float("nan"))); continue
    for _ in range(50):
        mid = 0.5 * (lo + hi_)
        if sig(R[10.45], 10 ** mid, kb) / s0[10.45] > 1.02: hi_ = mid
        else: lo = mid
    lo = 10 ** lo
    fr.append((float(kb), lo, sig(R[9.4], lo, kb) / s0[9.4]))
best = max((x for x in fr if np.isfinite(x[2])), key=lambda t: t[2])
P(f"frontier (reported): the largest sigma(9.4) ratio at sigma(10.45) ratio 1.02 over k_b in [0.1, 100] (every 10th grid point): {best[2]:.4f} at k_b {best[0]:.3f} (A {best[1]:.3g})")
des["frontier"] = [dict(k_b=a, A=b, ratio_9p4=c) for a, b, c in fr]

# ---------------- pre-screens (CLA3's rule) with the boosted field
_SRC = open(os.path.join(HERE, "efd1_nbody.py")).read(); _IC = _SRC[:_SRC.index('elif kind == "R":')].replace('if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)', "")
PRE_IN = (0.25, 0.35, 0.5, 0.7, 0.85); PRE_OUT = 1.15
def prescreen(T, s, lin, A, kb):
    argv = sys.argv; sys.argv = ["x", "H", str(T), str(s), "44", "1", f"{lin:.3f}", "44", "0", "c3", f"{A:g}", f"{kb:g}", "4"]
    g = {"__file__": os.path.join(HERE, "efd1_nbody.py"), "__name__": "ic"}
    try: exec(_IC + "\n    pass\n", g)
    finally: sys.argv = argv
    Fc, Kk, RLk, Ng, dt = g["Fc"], g["Kk"], g["RL"], g["Ng"], g["dt_"]
    Wf = lambda x: np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-6) ** 3, 1.0)
    prof = {f: float(np.real(np.sum(Fc * Wf(Kk * RLk * f))) / Ng ** 3) / dt for f in PRE_IN + (PRE_OUT,)}
    return bool(all(prof[f] >= 1.0 for f in PRE_IN) and prof[PRE_OUT] < 1.0), prof
# known answer for the pre-screen copy: A = 0 reproduces CLA3's stored pass / fail for 9.0 draws 0-12
c3 = json.load(open(os.path.join(HERE, "..", "CLA3_clumpy_dwarf_delivery", "draws.json")))["9"]
kap = all(prescreen(9.0, s, 8.824, 0.0, KB)[0] == c3[str(s)]["pre_pass"] for s in range(13))
P(f"\nKA-PRE: the copied pre-screen at A = 0 reproduces CLA3's 9.0 pass / fail for draws 0-12: {'PASS' if kap else 'FAIL'}")
des["KA_PRE"] = bool(kap); des["prescreen"] = {}
for nm, A in zip(("A1", "A2", "A3"), AS):
    p94 = {s: prescreen(9.4, s, 9.224, A, KB)[0] for s in (0, 8, 19)}
    order = [1, 3, 6, 8, 2, 5, 9, 12]; d90 = []
    for s in order:
        if len(d90) == 3: break
        if prescreen(9.0, s, 8.824, A, KB)[0]: d90.append(s)
    des["prescreen"][nm] = dict(seeds_9p4_pass=p94, draws_9p0=d90)
    P(f"  {nm}: 9.4 seeds 0 / 8 / 19 pass the boosted pre-screen: {p94}; 9.0 draws (first three passing in the order {order}): {d90}")
s45 = None
for s in range(60):
    if all(prescreen(10.45, s, 10.274, A, KB)[0] for A in [0.0] + AS): s45 = s; break
des["draw_10p45"] = s45; P(f"10.45 draw (first s passing at A = 0 and A1-A3): {s45}")
json.dump(des, open(os.path.join(HERE, "efd1_design.json"), "w"), indent=1)
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "efd1_design.out"), "w").write("\n".join(OUT) + "\n")
