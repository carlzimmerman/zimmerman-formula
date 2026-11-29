"""ACT2 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): KA5, KA6, B2, C4, C6, D1, E2, E3 at the 16 KiDS cells per
footing. Reads RRG1's rrg1_budget.json and executes SRH1's srh1_lens.py prefix read-only (as RRG1 does) for the NFW scale x_s.
Nothing outside this folder changes.   nice -n 19 python3 -I -B act2_numbers.py OUT.json
Units: M_b, r_M = sqrt(G M_b / a0), energies in M_b v_f^2 (v_f^4 = G M_b a0). Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTF = sys.argv[1]
G, MSUN, KPC, MPC = 6.6743e-11, 1.98892e30, 3.0856775814913673e19, 3.0856775814913673e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU_OUT = 8.89e6; MU_IN = {"canonical": 1.00, "alt": 0.765}          # per Mpc
KIDS = (9.4, 10.45, 10.7, 10.9)

SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
halo, m_nfw, Mph, A0_srh = S["halo"], S["m_nfw"], S["Mph"], S["A0"]
P(f"SRH1 prefix executed read-only; its a0 = {A0_srh} [{time.time() - T0:.0f} s]")
rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]

def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def dXlaw(x): return 2 * x / math.sqrt(1 + 4 * x * x)
def xt(X): return math.sqrt(X * (1 + X))
def w(s): return -s - math.log1p(-s)
def wstar(s): return s * s / (1 - s) - w(s)                # A.P - W(P) in units a0^2 / K
def a_of(s): return s / (1 - s)                            # A / a0
def E_H(X): return (2/3) * X**1.5 * math.asinh(1 / math.sqrt(X)) - (2/3) * math.sqrt(X * (1 + X)) - (4/3) * math.asinh(math.sqrt(X))
def D_vir(X): return (2/3) * X**1.5 * math.asinh(1 / math.sqrt(X)) - (1/6) * math.sqrt(X * (1 + X)) - (5/6) * math.asinh(math.sqrt(X))
Q = lambda f, a, b: quad(f, a, b, limit=400, epsabs=1e-12, epsrel=1e-10)[0]
res = {"lane": "ACT2", "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "known_answers": {}, "cells": [], "per_footing": {}}

# ---------------- KA5, KA6
ka5 = (f"{Xlaw(60.0):.2f}" == "59.50") and all(abs(Xlaw(xt(X)) / X - 1) < 1e-12 for X in (0.5, 5.41, 59.5))
dev = 0.0
for fo in A0:
    for z in (0.0, 0.3):
        for k in (2, 3):
            for lM in KIDS:
                r = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
                dev = max(dev, abs(min(Xlaw(r["x_k"]), r["X_s"]) / r["demand"] - 1))
ka5 = ka5 and dev < 1e-9
res["known_answers"]["KA5"] = dict(X60=Xlaw(60.0), rrg1_demand_vs_Xlaw_max_rel=dev, ok=bool(ka5))
P(f"KA5 X_law(60) = {Xlaw(60.0):.4f}; x_t inverts X_law; RRG1 demand = X_law(x_k) to {dev:.1e} -> {'PASS' if ka5 else 'FAIL'}")
def E_func(Xf, dXf, x_edge, tail_Q=None, shell=0.0):
    U = Q(lambda x: x * x * w(Xf(x) / x**2), 0, x_edge)
    Wg = -Q(lambda x: (1 + Xf(x)) * dXf(x) / x, 0, x_edge)
    if shell:
        Xm = Xf(x_edge); Wg -= ((1 + Xm) * shell + shell**2 / 2) / x_edge
    tail = Q(lambda x: x * x * w(tail_Q / x**2), x_edge, math.inf) if tail_Q is not None else 0.0
    return U, Wg, tail
rows6 = []; ok6 = True
for Qv in (2.0, 10.0, 59.5):
    U, Wg, tail = E_func(Xlaw, dXlaw, xt(Qv), tail_Q=Qv)
    e = U + Wg + tail; good = abs(e / E_H(Qv) - 1) < 1e-6; ok6 &= good
    rows6.append(dict(Q=Qv, mine=e, E_H=E_H(Qv), pass_=bool(good)))
    P(f"KA6 Q = {Qv}: E (tail kept) = {e:.10f}, PAY1 E_H = {E_H(Qv):.10f} -> {'PASS' if good else 'FAIL'}")
res["known_answers"]["KA6"] = dict(rows=rows6, ok=bool(ok6))

# ---------------- D1: early universe
d1 = {kk: (kk / MU_OUT) ** 2 for kk in (1.0, 100.0, 1e4)}
res["D1"] = dict(mu_out_per_Mpc=MU_OUT, screening_length_pc=1e6 / MU_OUT, f_P_at_k_per_Mpc=d1,
                 count_on_FRW="J = a^3 > 0: no zero, n = 0 identically; ACT2 = adopted action with mu_K = mu_out")
P(f"D1 n = 0 on FRW; 1/mu_out = {1e6 / MU_OUT:.4f} pc; polarization share f_P = (k/mu_out)^2: " + ", ".join(f"k {kk:g}/Mpc: {v:.2e}" for kk, v in d1.items()))

# ---------------- cells
for fo in ("canonical", "alt"):
    for z in (0.0, 0.3):
        for k in (2, 3):
            for lM in KIDS:
                r = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
                Xs, xs, xta, xf, rM_s = halo(fo, lM, z)
                assert abs(Xs / r["X_s"] - 1) < 1e-9 and abs(xta / r["x_ta"] - 1) < 1e-9
                Mb = 10 ** lM * MSUN; rM = math.sqrt(G * Mb / A0[fo]); vf = (G * Mb * A0[fo]) ** 0.25
                xk = r["x_k"]; mt = float(m_nfw(xta / xs)); Qk = r["C_R_k"]
                X1 = lambda x: Xs * float(m_nfw(min(x, xta) / xs)) / mt
                dX1 = lambda x: Xs * (x / xs) / (1 + x / xs) ** 2 / xs / mt
                assert abs(X1(xk) / Qk - 1) < 1e-9
                X2 = lambda x: min(Xlaw(x), Qk)
                dX2 = lambda x: dXlaw(x) if Xlaw(x) < Qk else 0.0
                xg = np.geomspace(1e-6 * xk, xk, 4000)
                s1max = max(X1(x) / x**2 for x in xg); s1c = Xs / (2 * xs * xs * mt)
                s2max = max(X2(x) / x**2 for x in xg)
                mui = MU_IN[fo] / MPC * rM; muo = MU_OUT / MPC * rM          # dimensionless mu r_M
                out = dict(footing=fo, z=z, k=k, logMb=lM, x_k=xk, R_k_kpc=r["R_k_kpc"], Q_k=Qk, C_law=Xlaw(xk), D=Qk / Xlaw(xk),
                           x_s=xs, s_max_L1=s1max, s_centre_L1=s1c, s_max_L2=s2max, C4_L1=bool(s1max < 1), C4_L2=bool(s2max < 1),
                           mu_in_rM=mui, vf_kms=vf / 1e3)
                for tag, Xf, dXf, ok in (("L1", X1, dX1, s1max < 1), ("L2", X2, dX2, s2max < 1)):
                    if not ok:
                        out[tag] = dict(solvable=False); continue
                    sf = lambda x: Xf(x) / x**2
                    U = Q(lambda x: x * x * w(sf(x)), 0, xk)
                    eta = lambda x: Q(lambda q: a_of(sf(q)), x, xk)
                    xe = np.linspace(0, xk, 801)[1:]; et = np.array([eta(x) for x in xe])
                    dust_in = 0.5 * mui**2 * np.trapz(et**2 * xe**2, xe)
                    f_d = mui**2 * np.trapz(et * xe**2, xe) / Xf(xk)
                    Lp = Q(lambda x: x * x * wstar(sf(x)), 0, xk) + dust_in
                    dust_before = Q(lambda x: dXf(x) ** 2 / x**2, 1e-9 * xk, xk) / (2 * muo**2)
                    skin = a_of(sf(xk)) ** 2 * xk**2 / (2 * muo)
                    Wsw = U + dust_in + skin - dust_before
                    Wg = -Q(lambda x: (1 + Xf(x)) * dXf(x) / x, 0, xk)
                    tail = Q(lambda x: x * x * w(Xf(xk) / x**2), xk, math.inf)
                    out[tag] = dict(solvable=True, U_P=U, dust_in=dust_in, dust_share_after=f_d, skin=skin, dust_before=dust_before,
                                    W_sw=Wsw, L_plus=Lp, L_minus=dust_before, Delta_L=Lp - dust_before, W_g=Wg, E_ACT2=U + Wg,
                                    PAY_tail_cut_by_skin=tail)
                # minimum of the held energy at fixed charge Q_k inside x_k (law to x_t, or law to x_k plus an edge shell)
                if xt(Qk) <= xk:
                    Uq, Wq, _ = E_func(Xlaw, dXlaw, xt(Qk)); Uq += Q(lambda x: x * x * w(Qk / x**2), xt(Qk), xk); shell = 0.0
                else:
                    shell = Qk - Xlaw(xk); Uq, Wq, _ = E_func(Xlaw, dXlaw, xk, shell=shell)
                Emin = Uq + Wq
                out["E_min_fixed_charge"] = Emin; out["edge_shell"] = shell
                if out["L1"].get("solvable"):
                    out["R_relax_L1_to_min"] = out["L1"]["E_ACT2"] - Emin
                    out["net_bill_dust_at_rest_to_held_min"] = Emin - out["L1"]["W_g"]
                out["MBS1_D_vir"] = D_vir(Qk)
                # B2 linear share at k = 2 pi / R_k
                kR = 2 * math.pi / (r["R_k_kpc"] / 1e3)
                out["f_P_before"] = kR**2 / (kR**2 + MU_OUT**2); out["f_P_after"] = kR**2 / (kR**2 + MU_IN[fo] ** 2)
                res["cells"].append(out)
                l1 = out["L1"]
                P(f"[{fo}] z {z} k {k} log M_b {lM:5.2f}: x_k {xk:6.2f} Q_k {Qk:6.2f} D {out['D']:.3f} | C4 s_max L1 {s1max:.3f} (centre {s1c:.3f}) "
                  f"L2 {s2max:.3f} | W_sw L1 {l1.get('W_sw', float('nan')):.3f} L2 {out['L2'].get('W_sw', float('nan')):.3f} | dL L1 "
                  f"{l1.get('Delta_L', float('nan')):.3f} | R {out.get('R_relax_L1_to_min', float('nan')):.3f} | net {out.get('net_bill_dust_at_rest_to_held_min', float('nan')):.3f} "
                  f"(MBS1 D_vir {out['MBS1_D_vir']:.3f}) | dust share after {l1.get('dust_share_after', float('nan')):.2e} | f_P {out['f_P_before']:.1e} -> {out['f_P_after']:.4f}")
for fo in ("canonical", "alt"):
    cs = [c for c in res["cells"] if c["footing"] == fo]
    def rng(key, sub=None):
        v = [(c[sub][key] if sub else c[key]) for c in cs if (sub is None or c[sub].get("solvable"))]
        v = [q for q in v if q is not None]
        return [min(v), max(v)] if v else None
    pf = dict(C4_L1_pass=sum(c["C4_L1"] for c in cs), C4_L2_pass=sum(c["C4_L2"] for c in cs), s_max_L1=rng("s_max_L1"),
              W_sw_L1=rng("W_sw", "L1"), W_sw_L2=rng("W_sw", "L2"), U_P_L1=rng("U_P", "L1"), Delta_L_L1=rng("Delta_L", "L1"),
              Delta_L_L2=rng("Delta_L", "L2"), R=rng("R_relax_L1_to_min"), net=rng("net_bill_dust_at_rest_to_held_min"),
              D_vir=rng("MBS1_D_vir"), dust_share_after=rng("dust_share_after", "L1"), skin=rng("skin", "L1"),
              dust_before=rng("dust_before", "L1"), tail_cut=rng("PAY_tail_cut_by_skin", "L2"), f_P_after=rng("f_P_after"),
              f_P_before=rng("f_P_before"), W_sw_positive=all(c["L1"].get("W_sw", 1) > 0 and c["L2"].get("W_sw", 1) > 0 for c in cs))
    res["per_footing"][fo] = pf
    P(f"[{fo}] SUMMARY: C4 L1 {pf['C4_L1_pass']}/16 (s_max {pf['s_max_L1']}), L2 {pf['C4_L2_pass']}/16; W_sw L1 {pf['W_sw_L1']} L2 {pf['W_sw_L2']}; "
      f"Delta L L1 {pf['Delta_L_L1']} L2 {pf['Delta_L_L2']}; R {pf['R']}; net {pf['net']}; MBS1 D_vir {pf['D_vir']}; dust share after {pf['dust_share_after']}; "
      f"skin {pf['skin']}; dust energy before {pf['dust_before']}; PAY tail cut {pf['tail_cut']}; f_P {pf['f_P_before']} -> {pf['f_P_after']}; W_sw > 0 all: {pf['W_sw_positive']}")
KA_OK = all(v["ok"] for v in res["known_answers"].values()); res["all_known_answers_pass"] = bool(KA_OK)
P(f"known answers KA5, KA6: {'PASS' if KA_OK else 'FAIL -> NO VERDICT'}")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1, default=str)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
