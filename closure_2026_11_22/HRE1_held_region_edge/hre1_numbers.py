"""HRE1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt). Per cell (RRG1 rows, log M_b 9.4 / 10.45 / 11.5,
z 0 / 0.3, k 2 / 3, both footings): skin force table F1-F6 (ratios to W(P_X)), skin fall time, static shooting with A+
(N_dust >= 0) at mu r_M in {10, 100, 1000}, E3 transition fractions, E4 law-tail charge vs CPF1's 1.727 M_b.
Known answers KA1 (Pi_W vs MDF1), KA2 (law-on exterior reproduces X_law), KA3 (skin ODE vs gate closed form),
KA4 (negative layer: dust charge = -M_b by Gauss). MUTATE MT1 (exterior law-on) and MT3 (A+ dropped) run here too.
Usage: nice -n 19 python3 -I -B hre1_numbers.py RRG1_JSON MDF1_JSON DERIVE_JSON OUT.json
Units G = a0 = M_b = 1, K = 4 pi. Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad, solve_ivp

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
RRG, MDF, DER, OUTF = sys.argv[1:5]
HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
YR = GYR / 1e9; PC = KPC / 1e3
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
MU_OUT = 8.89e6 / MPC
GATHER = 1.727   # CPF1 T*: law-on clock gathers N(< R_fold) <= 1.727 M_b
FOURPI = 4 * math.pi
rrg = json.load(open(RRG))["rows"]; mdf = json.load(open(MDF))["cells"]; der = json.load(open(DER))
res = {"lane": "HRE1", "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "cells": [], "per_footing": {}}

def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def dXlaw(x): return 2 * x / math.sqrt(1 + 4 * x * x)
def s_law(x): return 2 / (math.sqrt(1 + 4 * x * x) + 1)
def one_minus_s(x): return 4 * x * x / (math.sqrt(1 + 4 * x * x) + 1) ** 2
def w_s(sv): return -sv - math.log1p(-sv)
def w_of(x): return -s_law(x) - math.log(one_minus_s(x))
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-13, epsrel=1e-11)[0]
def age(z): return qd(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z))

# ---------- static exterior shooting: state (M, psi, D), D = non-polarization (dust) charge accumulated from x_k
def rhs(r, Y, mu):
    M, psi, D = Y
    den = M * (2 * r * r + M) / (r * r + M) ** 2
    src = -mu * mu * psi * r * r                       # K N_dust r^2 (K = 4 pi, G = 1)
    Mp = (src + 2 * M * M * r / (r * r + M) ** 2) / den
    return [Mp, M / (r * r), src]                      # dD/dr = 4 pi r^2 N_dust = K N_dust r^2
def shoot(xk, Mk, hR, mu, rmax):
    """A+ violated when mu^2 psi > 0 (N_dust < 0). Returns the radius where A+ first fails (or rmax)."""
    if mu == 0:
        sol = solve_ivp(rhs, (xk, rmax), [Mk, -hR, 0.0], args=(0.0,), rtol=1e-11, atol=1e-13, method="DOP853")
        return rmax, sol
    if hR <= 0:   # psi(R) >= 0: N_dust <= 0 at once; with psi' = M/r^2 > 0, psi > 0 immediately after R
        return xk, None
    ev = lambda r, Y, mu: Y[1]; ev.terminal = True; ev.direction = 1
    big = lambda r, Y, mu: Y[0] - 1e12; big.terminal = True
    step = min(0.05 / mu, (rmax - xk) / 50)
    sol = solve_ivp(rhs, (xk, rmax), [Mk, -hR, 0.0], args=(mu,), rtol=1e-9, atol=1e-14, method="LSODA", events=[ev, big], max_step=step)
    if sol.t_events[0].size: return float(sol.t_events[0][0]), sol
    if sol.t_events[1].size: return float(sol.t_events[1][0]), sol   # runaway mass: not a solution to 10 R_k either
    return float(sol.t[-1]), sol

def negative_layer(xk, Mk, psiR, mu):
    """MT3 / KA4: A+ dropped. psi(R) > 0 (negative dust); stop where M -> 0 (then a zero-mass law-on vacuum outside)."""
    # A0 (crash fix): integrate u = M^2, regular at M = 0: u' = 2 [src (r^2+M)^2 + 2 M^2 r]/(2 r^2 + M)
    def rhs_u(r, Y, mu):
        u, psi, D = Y; Mv = math.sqrt(max(u, 0.0)); src = -mu * mu * psi * r * r
        return [2 * (src * (r * r + Mv) ** 2 + 2 * Mv * Mv * r) / (2 * r * r + Mv), Mv / (r * r), src]
    ev = lambda r, Y, mu: Y[0]; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs_u, (xk, xk + 50.0 / mu + 10 * xk), [Mk * Mk, psiR, 0.0], args=(mu,), rtol=1e-12, atol=1e-15, method="DOP853",
                    events=[ev], max_step=0.02 / mu)
    if not sol.t_events[0].size: return None
    Re = float(sol.t_events[0][0]); ue, psie, De = sol.y_events[0][0]; Me = math.sqrt(max(ue, 0.0))
    Qpol_e = Me * Re * Re / (Re * Re + Me); Qpol_k = Mk * xk * xk / (xk * xk + Mk)
    return dict(R_e_over_R_k=Re / xk, width_rM=Re - xk, dust_total=De, gauss_expect=(Me - Mk) - (Qpol_e - Qpol_k),
                M_end=Me, exterior_mass=Me)

# ---------- KA3: dust-side skin ODE, integrate inward from the far fixed point (P -> 0, h -> N/m) to P = P_X
def skin_gate(PX, N, mm):
    K = FOURPI
    def f(x, Y):
        Pv, hv = Y; sv = K * Pv
        return [N - mm * hv, -(sv / (1 - sv))]          # P' = N - m h ; h' = -W'(P) = -a0 s/(1-s)
    lam = math.sqrt(mm * K); eps = 1e-12
    Y0 = [eps, N / mm + lam * eps / mm]                 # decaying mode P ~ e^{-lam x}: P' = -lam P = N - m h
    ev = lambda x, Y: Y[0] - PX; ev.terminal = True
    sol = solve_ivp(f, (0, -200 / lam), Y0, rtol=1e-12, atol=1e-18, method="DOP853", events=[ev], max_step=0.05 / lam)
    hR = sol.y_events[0][0][1]
    Wx = w_s(K * PX) / K
    return mm * hR * hR / 2, Wx + N * math.sqrt(2 * Wx / mm) + N * N / (2 * mm)

KEYS = [(fo, z, k, lM) for fo in ("canonical", "alt") for z in (0.0, 0.3) for k in (2, 3) for lM in ("9.4", "10.45", "11.5")]
ages = {z: age(z) for z in (0.0, 0.3)}
HR_SCAN = [0.0] + list(np.logspace(-8, 2, 41)); MU_SCAN = [10.0, 100.0, 1000.0]
for fo, z, k, lM in KEYS:
    r_ = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
    a0 = FOOT[fo]; Mb = 10**float(lM) * MSUN; vf = (G * Mb * a0) ** 0.25; rM = math.sqrt(G * Mb / a0); tunit = rM / vf
    xk = r_["x_k"]; xta = r_["x_ta"]; CRk = r_["C_R_k"]; t = ages[z]
    sk = s_law(xk); yk = 1 / xk**2; Qk = Xlaw(xk); Qp = dXlaw(xk); gR = yk + sk; Wk = w_of(xk) / FOURPI
    delta = 1 / (MU_OUT * rM)
    o = dict(footing=fo, z=z, k=k, logMb=float(lM), x_k=xk, R_k_kpc=xk * rM / KPC, x_ta=xta, Q_k=Qk, s_k=sk, W_k=Wk,
             delta_rM=delta, delta_pc=delta * rM / PC, C_R_k=CRk)
    o["Pi_W"] = w_of(xk) * xk / (Qp * gR)
    o["F1_tension"] = -1.0
    o["F2_gravity_skin_dust"] = -(Qk * gR / (FOURPI * xk**2)) / Wk
    o["F3_dust_stress_net"] = 0.0
    Ns = 3 * CRk / (FOURPI * xk**3)
    o["N_s_ref"] = Ns; o["N_law_R"] = Qp / (FOURPI * xk**2)
    o["F4_streams_coupled"] = Ns * delta * gR / Wk
    vmax2 = 2 * qd(lambda xx: 1 / xx**2 + s_law(xx), xk, xta)
    o["v_max2_vf2"] = vmax2
    o["F4p_streams_reflected_bound"] = 2 * Ns * vmax2 / Wk
    V = (8 / 9) * xk * rM / t / vf
    o["V_vf"] = V
    o["F5_conversion_bound"] = o["N_law_R"] * V * 1.0 / Wk
    o["F6_negative_skin_total_Mb"] = -FOURPI * xk**2 * math.sqrt(2 * Wk / FOURPI)
    o["F6_over_Q_k"] = o["F6_negative_skin_total_Mb"] / Qk
    o["t_ff_skin_yr"] = math.sqrt(2 * delta / gR) * tunit / YR
    # static shooting with A+
    worst = {}
    for mu in MU_SCAN:
        rc = [shoot(xk, 1 + Qk, hR, mu, 10 * xk)[0] for hR in HR_SCAN]
        worst[str(mu)] = max(rc) / xk
    o["shoot_max_rAplus_over_Rk"] = worst
    o["shoot_any_reaches_10Rk"] = any(v_ >= 10 - 1e-9 for v_ in worst.values())
    o["quarter_wave_pc_real_mu"] = (math.pi / 2) / MU_OUT / PC
    # MT1 law-on exterior (mu = 0) and KA2
    rmt1, sol = shoot(xk, 1 + Qk, s_law(xk) * 0 + 1.0, 0.0, 10 * xk)
    o["MT1_reaches_10Rk"] = rmt1 >= 10 * xk - 1e-9
    o["KA2_rel"] = abs(sol.y[0][-1] / (1 + Xlaw(10 * xk)) - 1)
    # MT3 / KA4 negative layer
    nl = negative_layer(xk, 1 + Qk, 1e-3, 100.0)
    o["MT3"] = nl
    o["KA4_abs"] = abs(nl["dust_total"] - nl["gauss_expect"]) if nl else None
    o["KA4_dust_vs_minus1"] = abs(nl["dust_total"] + 1) if nl else None
    # E3 transition fractions
    o["E3_f"] = {"skin": 1 - Xlaw(xk - delta) / Qk, "0.01Rk": 1 - Xlaw(0.99 * xk) / Qk, "0.1Rk": 1 - Xlaw(0.9 * xk) / Qk,
                 "0.5Rk": 1 - Xlaw(0.5 * xk) / Qk}
    # E4 law tail
    o["E4_Xlaw_Rk"] = Qk; o["E4_Xlaw_xta"] = Xlaw(xta); o["E4_over_gather_Rk"] = Qk / GATHER
    res["cells"].append(o)
    P(f"  {fo[:5]} z{z:.1f} k{k} {float(lM):5.2f} | x_k {xk:6.2f} Q_k {Qk:6.2f} Pi_W {o['Pi_W']:.4f} | F2 {o['F2_gravity_skin_dust']:.3f} "
      f"F4 {o['F4_streams_coupled']:.2e} F4' {o['F4p_streams_reflected_bound']:.3f} F5 {o['F5_conversion_bound']:.3f} "
      f"F6/Q {o['F6_over_Q_k']:.4f} t_ff {o['t_ff_skin_yr']:.2e} yr | shoot max r/R_k {max(worst.values()):.5f} | "
      f"MT1 {o['MT1_reaches_10Rk']} KA2 {o['KA2_rel']:.1e} | MT3 dust {nl['dust_total'] if nl else float('nan'):.6f}")

# ---------- KA1: Pi_W vs MDF1
def match(o, arr):
    for a_ in arr:
        if a_["footing"] == o["footing"] and a_["z"] == o["z"] and a_["k"] == o["k"] and abs(a_["logMb"] - o["logMb"]) < 1e-9: return a_
ka1 = [abs(o["Pi_W"] - match(o, mdf)["Pi_W"]) for o in res["cells"] if match(o, mdf)]
KA1 = len(ka1) == len(res["cells"]) and max(ka1) <= 1e-6
KA2 = max(o["KA2_rel"] for o in res["cells"]) <= 1e-6
# KA3 three N values at one representative P_X per footing (s_k of the first cell), m = 1e4
ka3 = []
for fo in ("canonical", "alt"):
    o = [c_ for c_ in res["cells"] if c_["footing"] == fo][0]
    PX = o["s_k"] / FOURPI; mm = 1e4; Wx = w_s(o["s_k"]) / FOURPI; Nst = math.sqrt(2 * mm * Wx)
    for Nv in (0.0, 0.5 * Nst, -0.5 * Nst):
        num, cf = skin_gate(PX, Nv, mm); ka3.append(dict(footing=fo, N=Nv, ode=num, closed=cf, rel=abs(num / cf - 1)))
KA3 = max(d["rel"] for d in ka3) <= 1e-8
KA4 = all(o["KA4_abs"] is not None and o["KA4_abs"] <= 1e-6 for o in res["cells"])
res["known_answers"] = dict(KA1=dict(max_abs=max(ka1), ok=KA1), KA2=dict(max_rel=max(o["KA2_rel"] for o in res["cells"]), ok=KA2),
                            KA3=dict(rows=ka3, ok=KA3), KA4=dict(max_abs=max(o["KA4_abs"] for o in res["cells"]),
                                                                  max_dust_plus_1=max(o["KA4_dust_vs_minus1"] for o in res["cells"]), ok=KA4))
P(f"\nKA1 Pi_W vs MDF1: max |Delta| {max(ka1):.2e} -> {'PASS' if KA1 else 'FAIL'}")
P(f"KA2 law-on exterior vs X_law(10 x_k): max rel {res['known_answers']['KA2']['max_rel']:.2e} -> {'PASS' if KA2 else 'FAIL'}")
P(f"KA3 skin ODE vs gate closed form (N = 0, +-0.5 sqrt(2mW)): max rel {max(d['rel'] for d in ka3):.2e} -> {'PASS' if KA3 else 'FAIL'}")
P(f"KA4 negative layer dust charge vs Gauss: max |Delta| {res['known_answers']['KA4']['max_abs']:.2e}; |dust + M_b| max {res['known_answers']['KA4']['max_dust_plus_1']:.2e} -> {'PASS' if KA4 else 'FAIL'}")

# ---------- words
sym_ok = bool(der["all_sympy_zero"]) and bool(der["TS_implication_holds"])
for fo in ("canonical", "alt"):
    cs = [o for o in res["cells"] if o["footing"] == fo]
    rng = lambda key: (min(o[key] for o in cs), max(o[key] for o in cs))
    e1 = "PROVED (Lean graded in RESULT.md)" if sym_ok else "NOT PROVED"
    coupled = max(o["F4_streams_coupled"] + o["F5_conversion_bound"] for o in cs)
    anyA = any(o["shoot_any_reaches_10Rk"] for o in cs)
    if not (KA1 and KA3):
        e2 = "NO VERDICT"
    elif sym_ok and not anyA and coupled < 1:
        e2 = "DOES NOT EXIST (rule 5's truncated halo is not a static solution of the action)"
    else:
        e2 = "EXISTS (support: %s)" % ("A+ static exterior" if anyA else "coupled stream/conversion support")
    neg = "EXISTS ONLY WITH NEGATIVE CHARGE (ALREADY CLOSED, MBS1 D2)" if KA4 and all(o["MT3"] for o in cs) else "NO VERDICT"
    e3 = "DOES NOT HELP (STATIC)" if sym_ok else "NO VERDICT"
    e4 = ("DILEMMA STANDS" if all(o["E4_Xlaw_Rk"] > GATHER for o in cs) else "ESCAPE") if KA2 else "NO VERDICT"
    mt1 = "BITES (EXISTS (law tail))" if all(o["MT1_reaches_10Rk"] for o in cs) else "DOES NOT BITE"
    mt3 = "BITES (EXISTS ONLY WITH NEGATIVE CHARGE)" if all(o["MT3"] for o in cs) else "DOES NOT BITE"
    pf = dict(E1=e1, E2=e2, E2_negative_branch=neg, E3=e3, E4=e4, MT1=mt1, MT3=mt3,
              Pi_W=rng("Pi_W"), F2=rng("F2_gravity_skin_dust"), F4=rng("F4_streams_coupled"), F4p=rng("F4p_streams_reflected_bound"),
              F5=rng("F5_conversion_bound"), F6_Mb=rng("F6_negative_skin_total_Mb"), F6_over_Q=rng("F6_over_Q_k"),
              t_ff_yr=rng("t_ff_skin_yr"), Q_k=rng("Q_k"), Xlaw_xta=rng("E4_Xlaw_xta"), coupled_max=coupled,
              shoot_max=max(max(o["shoot_max_rAplus_over_Rk"].values()) for o in cs),
              MT3_width_rM=(min(o["MT3"]["width_rM"] for o in cs), max(o["MT3"]["width_rM"] for o in cs)),
              E3_f={kk: (min(o["E3_f"][kk] for o in cs), max(o["E3_f"][kk] for o in cs)) for kk in cs[0]["E3_f"]},
              delta_pc=rng("delta_pc"), R_k_kpc=rng("R_k_kpc"))
    res["per_footing"][fo] = pf
    P(f"\n[{fo}] E1 {e1} | E2 {e2} | negative branch: {neg} | E3 {e3} | E4 {e4} | MT1 {mt1} | MT3 {mt3}")
    P(f"  Pi_W {pf['Pi_W'][0]:.4f}-{pf['Pi_W'][1]:.4f}; F2 {pf['F2'][0]:.3f} to {pf['F2'][1]:.3f}; F4 {pf['F4'][0]:.2e}-{pf['F4'][1]:.2e}; "
      f"F4' {pf['F4p'][0]:.3f}-{pf['F4p'][1]:.3f}; F5 {pf['F5'][0]:.4f}-{pf['F5'][1]:.4f}; F4+F5 max {coupled:.4f}")
    P(f"  F6 negative skin {pf['F6_Mb'][0]:.3f} to {pf['F6_Mb'][1]:.3f} M_b ({pf['F6_over_Q'][0]:.4f} to {pf['F6_over_Q'][1]:.4f} of Q_k); "
      f"skin fall time {pf['t_ff_yr'][0]:.2e}-{pf['t_ff_yr'][1]:.2e} yr; skin {pf['delta_pc'][0]:.3f} pc")
    P(f"  shooting: largest r with A+ / R_k = {pf['shoot_max']:.6f} (mu r_M 10/100/1000, 42 h_R); MT3 layer width {pf['MT3_width_rM'][0]:.4f}-{pf['MT3_width_rM'][1]:.4f} r_M")
    P(f"  E3 fraction of held charge in transition: " + ", ".join(f"{kk} {v_[0]:.2e}-{v_[1]:.2e}" for kk, v_ in pf["E3_f"].items()))
    P(f"  E4 X_law(R_k) {pf['Q_k'][0]:.2f}-{pf['Q_k'][1]:.2f} M_b, X_law(r_ta) {pf['Xlaw_xta'][0]:.1f}-{pf['Xlaw_xta'][1]:.1f} M_b vs law-on gathering <= {GATHER}")
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P(f"[{res['seconds']} s]")
json.dump(res, open(OUTF, "w"), indent=1, default=float)
