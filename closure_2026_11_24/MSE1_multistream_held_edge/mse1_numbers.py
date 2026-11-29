#!/usr/bin/env python3
"""MSE1 analytic numbers per cell (FROZEN_CRITERIA.md section 2, D3, D6-D8). Units G = a0 = M_b = 1.
Usage: nice -n 19 python3 -I -B mse1_numbers.py OUT.json > mse1_numbers.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
B = 0.3; RIN = 0.5
G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
FOSC_MAX = {"canonical": 0.58, "alt": 0.57}
def Mb(r): return r**3 / (r * r + B * B) ** 1.5
def w(s): return -s - math.log1p(-s)
def Qlaw(r):
    y = Mb(r) / r**2; return r**2 * (-y + math.sqrt(y * y + 4 * y)) / 2
def glaw(r): return (Mb(r) + Qlaw(r)) / r**2
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-13, epsrel=1e-11)[0]
def age(z): return qd(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
hre = json.load(open(os.path.join(REPO, "closure_2026_11_22", "HRE1_held_region_edge", "hre1_numbers.json")))["cells"]
sha = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
t0s = age(0.0); rows = []
P(f"MSE1 analytic numbers; criteria {sha[:12]}; units G = a0 = M_b = 1; F_T = R^2 w(s_X) = 4 pi R^2 W(P_X). kappa = 1/2 FITTED; not theory closed.")
P("cell | F_T  v_k | Qdot_law | Lambda (stick) | avail/need S_law stick, elastic | f_req S_law (k passes) | f_req HRE1 upper flux (stick, elastic) | V_e run-out km/s | dD_k/dt per Gyr | P_out (M_b v_f^2/t_u) | t_fill Gyr")
for fo in ("canonical", "alt"):
    for k in (2, 3):
        for lM in ("9.4", "10.45", "11.5"):
            rw = rrg["%s|z0.0|k%d|%s" % (fo, k, lM)]
            hc = [c for c in hre if c["footing"] == fo and c["z"] == 0.0 and c["k"] == k and abs(c["logMb"] - float(lM)) < 1e-9][0]
            a0 = FOOT[fo]; M = 10**float(lM) * MSUN; rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25; tu = rM / vf
            xk = rw["x_k"]; xta = hc["x_ta"]; t0u = t0s / tu; tuG = tu / GYR
            vk = math.sqrt(2 * qd(glaw, xk, xta))
            h = 1e-5 * xk; Qp = (Qlaw(xk + h) - Qlaw(xk - h)) / (2 * h); Qdot = Qp * (8 / 9) * xk / t0u
            FT = xk**2 * w(Qlaw(xk) / xk**2)
            # cross-check with HRE1: 4 pi x_k^2 W_k (point-mass law) vs Plummer law here
            FT_hre = 4 * math.pi * xk**2 * hc["W_k"]
            Lam = FT / (vk * Qdot)
            fS = FT / (vk * k * Qdot)
            Mref = 4 * math.pi * xk**2 * hc["N_s_ref"] * vk / 2
            fR = FT / (vk * Mref); fR_el = fR / 2
            disc = vk**2 - 4 * FT / Qp
            Ve = (vk - math.sqrt(disc)) / 2 if disc >= 0 else None
            dDk = (Lam - 1) * Qdot / Qlaw(xk) / tuG
            Pout = FT * vk / 2
            Sig = qd(lambda r: (Qlaw(r + 1e-6) - Qlaw(r - 1e-6)) / 2e-6 * glaw(r) * r, RIN, xk)
            tfill = FOSC_MAX[fo] * Sig / (2 * Pout) * tuG
            Pout_W = Pout * M * vf**2 / tu
            row = dict(footing=fo, k=k, logMb=float(lM), x_k=xk, x_ta=xta, F_T=FT, F_T_HRE1_pointmass=FT_hre, v_k=vk, Qp=Qp, Qdot_law=Qdot,
                       Lambda=Lam, avail_over_need_stick=1 / Lam, avail_over_need_elastic=2 / Lam, f_req_Slaw=fS, f_req_Slaw_elastic=fS / 2,
                       Mdot_ref=Mref, f_req_ref=fR, f_req_ref_elastic=fR_el, V_e=Ve, V_e_kms=Ve * vf / 1e3 if Ve else None,
                       Rdot_k_kms=(8 / 9) * xk / t0u * vf / 1e3, dDk_per_Gyr=dDk, P_out=Pout, P_out_W=Pout_W, Sigma=Sig, t_fill_Gyr=tfill,
                       t_unit_Gyr=tuG, v_f_kms=vf / 1e3)
            rows.append(row)
            P(f"{fo[:5]} k{k} {lM:>5} | {FT:.4f} (HRE1 {FT_hre:.4f}) {vk:.3f} | {Qdot:.5f} | {Lam:.2f} | {1/Lam:.3f}, {2/Lam:.3f} | {fS:.2f} | {fR:.3f}, {fR_el:.3f} | "
              f"{row['V_e_kms']:.1f} (R_k dot {row['Rdot_k_kms']:.1f}) | {dDk:.2f} | {Pout:.3f} ({Pout_W:.2e} W) | {tfill:.3f}")
for fo in ("canonical", "alt"):
    rr = [r for r in rows if r["footing"] == fo]
    L = [r["Lambda"] for r in rr]
    word = "DOES NOT BALANCE ON THE RECORD'S SUPPLY" if all(x > 1 for x in L) and all(r["f_req_Slaw"] > 1 for r in rr) else (
        "BALANCES ON THE RECORD'S SUPPLY" if sum(x <= 1 for x in L) >= 5 else "MIXED")
    P(f"{fo}: Lambda {min(L):.2f}-{max(L):.2f}; f_req(S_law) {min(r['f_req_Slaw'] for r in rr):.2f}-{max(r['f_req_Slaw'] for r in rr):.2f}; "
      f"f_req(HRE1 upper flux) {min(r['f_req_ref'] for r in rr):.3f}-{max(r['f_req_ref'] for r in rr):.3f} (elastic {min(r['f_req_ref_elastic'] for r in rr):.3f}-{max(r['f_req_ref_elastic'] for r in rr):.3f}); "
      f"V_e {min(r['V_e_kms'] for r in rr):.1f}-{max(r['V_e_kms'] for r in rr):.1f} km/s vs R_k dot {min(r['Rdot_k_kms'] for r in rr):.1f}-{max(r['Rdot_k_kms'] for r in rr):.1f}; "
      f"dD_k/dt {min(r['dDk_per_Gyr'] for r in rr):.2f}-{max(r['dDk_per_Gyr'] for r in rr):.2f} per Gyr; t_fill {min(r['t_fill_Gyr'] for r in rr):.3f}-{max(r['t_fill_Gyr'] for r in rr):.3f} Gyr; "
      f"P_out {min(r['P_out_W'] for r in rr):.2e}-{max(r['P_out_W'] for r in rr):.2e} W -> analytic word: {word}")
json.dump(dict(lane="MSE1", criteria_sha256=sha, rows=rows, log=LOG), open(sys.argv[1], "w"), indent=1)
