"""MDF1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): per cell (RRG1 rows, log M_b 9.4 / 10.45 / 11.5, z 0 / 0.3,
k 2 / 3, both footings) the 1PN size eps_1PN, front speed V/c, edge tension Pi_W (and STP1's Pi_W*), recoil Delta v/v_f,
non-spherical self-displacement d_10, charge violation delta N/N (held, local max, per galaxy, x 3 bracket), cosmic and
cluster brackets, clock jump (M4 b), held-stress trace and lensing-vs-dynamics difference (M5). Known answers KA-W (ACT2 L2
U_P) and KA-PI (STP1 Pi_front). Reads three record JSON files read-only.
Usage: nice -n 19 python3 -I -B mdf1_numbers.py RRG1_JSON ACT2_JSON STP1_JSON DERIVE_JSON OUT.json [MT3]
MT3: superluminal switch surface (V -> 2c in every cell); the momentum word must flip to PAID BY THE DECREMENT.
Units: G = a0 = M_b = 1 (r_M = 1, v_f = 1). Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
RRG, ACT, STP, DER, OUTF = sys.argv[1:6]; MT3 = len(sys.argv) > 6 and sys.argv[6] == "MT3"
HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
rrg = json.load(open(RRG))["rows"]; act = json.load(open(ACT))["cells"]; stp = json.load(open(STP))["cells"]
der = json.load(open(DER))
res = {"lane": "MDF1", "mode": "MT3" if MT3 else "main",
       "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], "cells": [], "per_footing": {}}

# ---- law profile, point-mass baryons: Q(x) = s x^2 = (sqrt(1 + 4x^2) - 1)/2, s from s^2 + s y - y = 0
def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def dXlaw(x): return 2 * x / math.sqrt(1 + 4 * x * x)
def one_minus_s(x): return 4 * x * x / (math.sqrt(1 + 4 * x * x) + 1) ** 2      # 1 - s, exact and stable at every x
def s_law(x): return 2 / (math.sqrt(1 + 4 * x * x) + 1)                           # = Xlaw(x)/x^2
def w_of(x):
    s = s_law(x); return -s - math.log(one_minus_s(x))
def wstar_of(x):
    s = s_law(x); return s * s / one_minus_s(x) - w_of(x)
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-13, epsrel=1e-11)[0]
def age(z):  # cosmic time at redshift z, flat background
    return qd(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z))

def ns_force(xk, eps):
    """F_z = Int_V N g_b mu dV over the law charge inside a sphere of radius xk offset by eps xk (units M_b a0)."""
    d = eps * xk
    def rb(mu): return d * mu + math.sqrt(xk * xk - d * d * (1 - mu * mu))
    inner = lambda mu: qd(lambda r: dXlaw(r) / r**2, xk - d, rb(mu))
    return 0.5 * qd(lambda mu: mu * inner(mu), -1, 1)

KEYS = [(fo, z, k, lM) for fo in ("canonical", "alt") for z in (0.0, 0.3) for k in (2, 3) for lM in ("9.4", "10.45", "11.5")]
ages = {z: age(z) for z in (0.0, 0.3)}
P(f"ages: t(0) = {ages[0.0] / GYR:.3f} Gyr, t(0.3) = {ages[0.3] / GYR:.3f} Gyr (flat, H0 67.4, Om 0.31)")
for fo, z, k, lM in KEYS:
    r = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
    a0 = FOOT[fo]; Mb = 10**float(lM) * MSUN; vf = (G * Mb * a0) ** 0.25; rM = math.sqrt(G * Mb / a0)
    tunit = rM / vf; cv = c / vf; xk = r["x_k"]; xta = r["x_ta"]; t = ages[z]
    sk = s_law(xk); yk = 1 / xk**2; Qk = Xlaw(xk); Qp = dXlaw(xk)
    wk = w_of(xk); wsk = wstar_of(xk)
    o = dict(footing=fo, z=z, k=k, logMb=float(lM), x_k=xk, R_k_kpc=xk * rM / KPC, x_ta=xta, vf_kms=vf / 1e3, c_over_vf=cv,
             tunit_Gyr=tunit / GYR, s_k=sk, Q_k=Qk)
    # M1(d) 1PN size of the term dropped by J = s/c^2: (Phi(x_ta) - Phi(x_k)) / c^2, v = 0 at apocentre
    dPhi = qd(lambda xx: 1 / xx**2 + s_law(xx), xk, xta)
    o["eps_1PN"] = dPhi / cv**2
    # M1(e2) front speed and edge tension
    V = (8 / 9) * xk * rM / t
    o["V_kms"] = V / 1e3; o["V_over_c"] = (2.0 if MT3 else V / c)
    o["Pi_W"] = wk * xk / (Qp * (yk + sk)); o["Pi_Wstar"] = wsk * xk / (Qp * (yk + sk))
    # M1(e3) recoil per unit switched charge
    o["dv_over_vf"] = {f"{gq:.4g}": xk * xk * wk * (t / tunit) / (gq * Qk) for gq in (0.5, 8 / 9, 2.0)}
    o["dN_over_N_recoil"] = 0.5 * (o["dv_over_vf"]["0.8889"] / cv) ** 2
    # M1(e4) non-spherical: offset 0.1 R_k
    F = ns_force(xk, 0.1); asys = F / (1 + Qk)
    o["F_offset"] = F; o["a_sys_over_a0"] = asys; o["d10_Mpc"] = 0.5 * asys * a0 * (10 * GYR) ** 2 / MPC
    # M2
    EW = qd(lambda xx: xx * xx * w_of(xx), 0, xk)
    o["E_W"] = EW
    o["dN_N_held"] = EW / Qk / cv**2
    xs = np.geomspace(1e-3, xk, 4000)
    loc = max(w_of(xx) * xx * xx / dXlaw(xx) for xx in xs)
    o["dN_N_local_max"] = loc / cv**2; o["WN_local_max_vf2"] = loc
    o["dN_N_per_galaxy"] = EW / 59.5 / cv**2
    o["dN_N_held_x3"] = 3 * o["dN_N_held"]
    # M4(b) clock jump: Delta tau = 2 t (delta N/N local max)
    o["clock_jump_yr"] = 2 * t * o["dN_N_local_max"] / (GYR / 1e9)
    # M5 held stress trace (pressure convention T_rr = -W, T_tt = +W*)
    IT = qd(lambda xx: xx * xx * (-w_of(xx) + 2 * wstar_of(xx)), 0, xk)
    Mtot = 1 + Qk
    o["Int_Tkk"] = IT
    o["dMdyn_over_M"] = IT / Mtot / cv**2; o["dMlens_over_M"] = 0.5 * IT / Mtot / cv**2
    o["Delta_LD"] = -0.5 * IT / Mtot / cv**2; o["dM_vs_ACT2O"] = -EW / Mtot / cv**2
    res["cells"].append(o)

# ---- known answers
def match_act(o):
    for a in act:
        if a["footing"] == o["footing"] and a["z"] == o["z"] and a["k"] == o["k"] and abs(a["logMb"] - o["logMb"]) < 1e-9:
            return a
def match_stp(o):
    for a in stp:
        if a["footing"] == o["footing"] and a["z"] == o["z"] and a["k"] == o["k"] and abs(a["logMb"] - o["logMb"]) < 1e-9:
            return a
kaw, kapi = [], []
for o in res["cells"]:
    a = match_act(o)
    if a is not None:
        kaw.append(abs(o["E_W"] / a["L2"]["U_P"] - 1)); assert abs(a["x_k"] - o["x_k"]) < 1e-12
    s_ = match_stp(o)
    if s_ is not None:
        kapi.append(abs(o["Pi_Wstar"] - s_["Pi_front"]))
KA_W = bool(kaw) and max(kaw) <= 1e-6; KA_PI = bool(kapi) and max(kapi) <= 1e-4
KA_SKIN = bool(der["M1b_KA_SKIN"]["passed"])
res["known_answers"] = dict(KA_W=dict(n=len(kaw), max_rel=max(kaw), ok=KA_W), KA_PI=dict(n=len(kapi), max_abs=max(kapi), ok=KA_PI),
                            KA_SKIN=dict(ok=KA_SKIN))
P(f"KA-W   E_W vs ACT2 L2 U_P: {len(kaw)} shared cells, max |rel| {max(kaw):.2e} -> {'PASS' if KA_W else 'FAIL'}")
P(f"KA-PI  Pi_W* vs STP1 Pi_front: {len(kapi)} shared cells, max |Delta| {max(kapi):.2e} -> {'PASS' if KA_PI else 'FAIL'}")
P(f"KA-SKIN (mdf1_derive): {'PASS' if KA_SKIN else 'FAIL'}")

# ---- cosmic and cluster brackets (M2)
Ocold = 5.41 * 0.0493
cos = [ob * Wr * (vk * 1e3 / c) ** 2 / Ocold for ob in (0.003, 0.006) for Wr in (3.1, 26.0) for vk in (50.0, 300.0)]
clus = 1.5 * (1500e3 / c) ** 2
res["cosmic"] = dict(dN_N_min=min(cos), dN_N_max=max(cos), Omega_cold=Ocold)
res["clusters"] = dict(dN_N_max=clus)
P(f"cosmic delta N/N: {min(cos):.2e} to {max(cos):.2e} (Omega_cold {Ocold:.4f}); clusters (sigma 1500 km/s): <= {clus:.2e}")

# ---- per-footing words
sympy_ok = bool(der["all_sympy_zero"]) and all(der["checks"][n]["zero"] for n in ("ledger_exact_J", "ledger_J_rest_only_minus_expected"))
for fo in ("canonical", "alt"):
    cs = [o for o in res["cells"] if o["footing"] == fo]
    rng = lambda key: (min(o[key] for o in cs), max(o[key] for o in cs))
    energy_paid = sympy_ok and all(o["eps_1PN"] <= 1e-4 for o in cs) and all(o["E_W"] > 0 for o in cs)
    if not (KA_SKIN and KA_PI):
        mom = "NO VERDICT"
    elif all(o["V_over_c"] >= 1 for o in cs):
        mom = "PAID BY THE DECREMENT"
    elif all(o["Pi_W"] < 1e-3 for o in cs):
        mom = "NEGLIGIBLE"
    elif all(o["V_over_c"] < 1 and o["Pi_W"] >= 1e-3 for o in cs):
        mom = "MOMENTUM UNPAID"
    else:
        mom = "PARTIAL"
    dv_hi = [o["dv_over_vf"]["2"] for o in cs]; dv_lo = [o["dv_over_vf"]["0.5"] for o in cs]
    recoil = "RECOIL BREAKS THE HELD LAW" if min(dv_hi) >= 1 else ("RECOIL HARMLESS" if max(dv_lo) <= 0.1 else "RECOIL MARGINAL")
    b0net = "SELF-PROPELS" if max(o["d10_Mpc"] for o in cs) > 0.1 else "B0 NET LINE MET"
    gal = [o[kk] for o in cs for kk in ("dN_N_held", "dN_N_local_max", "dN_N_per_galaxy", "dN_N_held_x3")]
    readings = gal + [max(cos), clus]
    if KA_W:
        if max(readings) <= 1.1e-5:
            m2 = "NOT VISIBLE"
        elif max(gal) >= 0.1 * 0.259 or max(cos) >= 0.1 * 0.0011 or clus >= 0.1 * 0.1:
            m2 = "VISIBLE"
        else:
            m2 = "MARGINAL"
    else:
        m2 = "NO VERDICT"
    m5vals = [abs(o[kk]) for o in cs for kk in ("dMdyn_over_M", "dMlens_over_M", "Delta_LD", "dM_vs_ACT2O")]
    m5 = "HARMLESS" if max(m5vals) <= 1e-5 else ("VISIBLE" if max(m5vals) >= 1e-3 else "MARGINAL")
    m4 = "NOT CONSTRUCTIBLE AS AN ACTION TERM" if der["M4"]["ok"] else "CHECK"
    m3 = "NOT ALREADY CLOSED"        # graded in RESULT.md section M3 against the INVENTORY lines (text, frozen rule)
    if not energy_paid:
        lane = "INCONSISTENT"
    elif mom == "MOMENTUM UNPAID" and recoil != "RECOIL HARMLESS":
        lane = "CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID"
    elif (mom in ("NEGLIGIBLE", "PAID BY THE DECREMENT") or recoil == "RECOIL HARMLESS") and m2 == "NOT VISIBLE" and m5 == "HARMLESS":
        lane = "CONSISTENT AND HARMLESS"
    elif mom == "NO VERDICT":
        lane = "NO VERDICT"
    elif m2 == "VISIBLE" or m5 == "VISIBLE":
        lane = "CONSISTENT BUT VISIBLE"
    else:
        lane = "PARTIAL"
    pf = dict(energy="ENERGY PAID" if energy_paid else "ENERGY NOT PAID", momentum=mom, recoil=recoil, b0_net=b0net, M2=m2, M3=m3, M4=m4,
              M5=m5, lane=lane,
              eps_1PN=rng("eps_1PN"), V_over_c=rng("V_over_c"), V_kms=rng("V_kms"), Pi_W=rng("Pi_W"), Pi_Wstar=rng("Pi_Wstar"),
              dv_over_vf_gQ_0p5=(min(dv_lo), max(dv_lo)), dv_over_vf_gQ_8_9=(min(o["dv_over_vf"]["0.8889"] for o in cs), max(o["dv_over_vf"]["0.8889"] for o in cs)),
              dv_over_vf_gQ_2=(min(dv_hi), max(dv_hi)), dN_N_recoil=rng("dN_over_N_recoil"), d10_Mpc=rng("d10_Mpc"), a_sys_over_a0=rng("a_sys_over_a0"),
              dN_N_held=rng("dN_N_held"), dN_N_local_max=rng("dN_N_local_max"), dN_N_per_galaxy=rng("dN_N_per_galaxy"),
              dN_N_held_x3=rng("dN_N_held_x3"), EW_over_Q=(min(o["E_W"] / o["Q_k"] for o in cs), max(o["E_W"] / o["Q_k"] for o in cs)),
              WN_local_max_vf2=rng("WN_local_max_vf2"), clock_jump_yr=rng("clock_jump_yr"),
              dMdyn_over_M=rng("dMdyn_over_M"), Delta_LD=rng("Delta_LD"), dM_vs_ACT2O=rng("dM_vs_ACT2O"))
    res["per_footing"][fo] = pf
    P(f"\n[{fo}]  lane word: {lane}")
    P(f"  M1 energy: {pf['energy']} (eps_1PN {pf['eps_1PN'][0]:.2e}-{pf['eps_1PN'][1]:.2e}); momentum: {mom}; {recoil}; non-spherical: {b0net}")
    P(f"     V {pf['V_kms'][0]:.2f}-{pf['V_kms'][1]:.2f} km/s, V/c {pf['V_over_c'][0]:.2e}-{pf['V_over_c'][1]:.2e}; Pi_W {pf['Pi_W'][0]:.4f}-{pf['Pi_W'][1]:.4f} (Pi_W* {pf['Pi_Wstar'][0]:.4f}-{pf['Pi_Wstar'][1]:.4f})")
    P(f"     recoil Delta v/v_f: gQ 0.5 {pf['dv_over_vf_gQ_0p5'][0]:.2f}-{pf['dv_over_vf_gQ_0p5'][1]:.2f}; gQ 8/9 {pf['dv_over_vf_gQ_8_9'][0]:.2f}-{pf['dv_over_vf_gQ_8_9'][1]:.2f}; gQ 2 {pf['dv_over_vf_gQ_2'][0]:.2f}-{pf['dv_over_vf_gQ_2'][1]:.2f}; recoil delta N/N {pf['dN_N_recoil'][0]:.1e}-{pf['dN_N_recoil'][1]:.1e}")
    P(f"     offset 0.1 R_k: a_sys/a0 {pf['a_sys_over_a0'][0]:.2e}-{pf['a_sys_over_a0'][1]:.2e}, d_10 {pf['d10_Mpc'][0]:.4f}-{pf['d10_Mpc'][1]:.4f} Mpc (BI1 line 0.1)")
    P(f"  M2 {m2}: held {pf['dN_N_held'][0]:.2e}-{pf['dN_N_held'][1]:.2e} (E_W/Q {pf['EW_over_Q'][0]:.3f}-{pf['EW_over_Q'][1]:.3f}); local max {pf['dN_N_local_max'][0]:.2e}-{pf['dN_N_local_max'][1]:.2e}; per galaxy {pf['dN_N_per_galaxy'][0]:.2e}-{pf['dN_N_per_galaxy'][1]:.2e}; x3 {pf['dN_N_held_x3'][0]:.2e}-{pf['dN_N_held_x3'][1]:.2e}")
    P(f"  M4 {m4}: clock jump {pf['clock_jump_yr'][0]:.0f}-{pf['clock_jump_yr'][1]:.0f} yr")
    P(f"  M5 {m5}: dM_dyn/M {pf['dMdyn_over_M'][0]:.2e}-{pf['dMdyn_over_M'][1]:.2e}; Delta_LD {pf['Delta_LD'][0]:.2e}-{pf['Delta_LD'][1]:.2e}; vs ACT2(O) {pf['dM_vs_ACT2O'][0]:.2e}-{pf['dM_vs_ACT2O'][1]:.2e}")

P("\nper cell: footing z k logMb | x_k R_k vf | eps1PN V/c Pi_W Pi_W* | dv/vf(gQ 8/9) d10 | dN/N held local | Tkk Delta_LD")
for o in res["cells"]:
    P(f"  {o['footing'][:5]} {o['z']:.1f} {o['k']} {o['logMb']:5.2f} | {o['x_k']:6.2f} {o['R_k_kpc']:6.1f} {o['vf_kms']:6.1f} | "
      f"{o['eps_1PN']:.2e} {o['V_over_c']:.2e} {o['Pi_W']:.4f} {o['Pi_Wstar']:.4f} | {o['dv_over_vf']['0.8889']:6.2f} {o['d10_Mpc']:.4f} | "
      f"{o['dN_N_held']:.2e} {o['dN_N_local_max']:.2e} | {o['Int_Tkk']:.3f} {o['Delta_LD']:.2e}")
res["seconds"] = round(time.time() - T0, 2); res["log"] = LOG
P(f"[{res['seconds']} s]")
json.dump(res, open(OUTF, "w"), indent=1)
