"""DSW1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): D3(d) critical-bubble test at R_k per KiDS cell
(ACT2's 16 cells per footing, read-only from act2_numbers.json), D4(b) the latent pressure the equilibrium needs, and
E the per-element latent mismatch psi_A. Point-mass baryons, law profile s^2 + s y - y = 0, y = 1/x^2 (as ACT2).
Usage: nice -n 19 python3 -I -B dsw1_numbers.py ACT2_JSON OUT.json [MUTATE]   (MUTATE = M1: w -> -w)
Units in profile integrals: G = a0 = M_b = 1 (r_M = 1, v_f = 1). Footings never pooled.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
from scipy.integrate import quad

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
ACT2, OUTF = sys.argv[1], sys.argv[2]; MUT = len(sys.argv) > 3 and sys.argv[3] == "MUTATE"
SW = -1.0 if MUT else 1.0
G = 6.6743e-11; c = 2.99792458e8; MSUN = 1.98892e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
MU_IN = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}          # held-well ceilings (KiDS), per metre
MU_OUT = 8.89e6 / MPC
H0 = 67.4e3 / 3.0857e22; RHO_CRIT = 3 * H0**2 / (8 * math.pi * G); RHO_DE_C2 = 0.6847 * RHO_CRIT * c**2
SHARE = 2.3e-3                                                 # ACT2 max dust share after the switch (bound for the held h term)
cells = json.load(open(ACT2))["cells"]
res = {"lane": "DSW1", "criteria_sha256": open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "FROZEN_SHA256.txt")).read().split()[0],
       "mutate_M1": MUT, "cells": [], "per_footing": {}}

def s_law(x):
    y = 1 / x**2; return (-y + math.sqrt(y * y + 4 * y)) / 2
def w(s): return -s - math.log1p(-s)
def Nloc(x, hh=1e-6):                                          # (1/x^2) d(s x^2)/dx : held charge density in a0/(K r_M) units
    f = lambda z: s_law(z) * z * z
    return (f(x * (1 + hh)) - f(x * (1 - hh))) / (2 * x * hh) / x**2
def wsw_si(x, a0, rM, fo):
    """switch energy density at r = x r_M (J/m^3): held W + held mu_in^2 h^2/(2K) (share bound) - dust K N^2/(2 mu_out^2)."""
    K = 4 * math.pi * G
    N = a0 / (K * rM) * Nloc(x)                               # kg/m^3 (charge density)
    eW = a0**2 / K * w(s_law(x))
    eh = K * (SHARE * N)**2 / (2 * MU_IN[fo]**2)
    ed = K * N**2 / (2 * MU_OUT**2)
    return SW * eW, SW * eh, SW * ed, SW * (eW + eh - ed)

for cl in cells:
    fo = cl["footing"]; a0 = FOOT[fo]; lM = cl["logMb"]; xk = cl["x_k"]
    Mb = 10**lM * MSUN; vf = (G * Mb * a0) ** 0.25; rM = math.sqrt(G * Mb / a0); Rk = xk * rM
    sk = s_law(xk)
    eW, eh, ed, etot = wsw_si(xk, a0, rM, fo)
    hh = 1e-4
    dE = (wsw_si(xk * (1 + hh), a0, rM, fo)[3] - wsw_si(xk * (1 - hh), a0, rM, fo)[3]) / (2 * xk * hh * rM)   # J/m^4
    E2_S0 = 4 * math.pi * Rk**2 * dE                                          # E''(R_k) with S = 0, J/m^2
    stable = E2_S0 > 0
    # D4(b): equilibrium latent pressure DeltaV = w_sw(R_k) + 2S/R_k >= w_sw(R_k); compare with rho_DE c^2
    dV_over_rhoDE = etot / RHO_DE_C2
    # tension that would be needed for E'' >= 0: 8 pi S <= 4 pi R^2 w' -> impossible for w' < 0 (S >= 0)
    # E: marginal cost psi_A(x) = Int_x^xk s/(1-s) dx' (v_f^2 units); spread over [0.1 xk, xk]
    psiA = lambda xx: quad(lambda z: s_law(z) / (1 - s_law(z)), xx, xk, limit=200)[0]
    psi01, psi05 = psiA(0.1 * xk), psiA(0.5 * xk)
    o = dict(footing=fo, z=cl["z"], k=cl["k"], logMb=lM, x_k=xk, R_k_kpc=Rk / KPC, vf_kms=vf / 1e3, s_k=sk,
             w_held_Jm3=eW, held_h_term_Jm3=eh, dust_term_Jm3=ed, w_sw_Jm3=etot, dw_sw_dR_Jm4=dE, E2_S0_Jm2=E2_S0, stable_S0=stable,
             DeltaV_eq_over_rhoDEc2=dV_over_rhoDE, psiA_0p1xk_vf2=psi01, psiA_0p5xk_vf2=psi05,
             latent_halfspread_vf2=psi01 / 2, latent_halfspread_kms2=psi01 / 2 * (vf / 1e3)**2, psiA_0p5xk_kms2=psi05 * (vf / 1e3)**2)
    res["cells"].append(o)
    P(f"[{fo}] z {cl['z']:.1f} k {cl['k']} log M_b {lM:5.2f}: x_k {xk:6.2f} R_k {Rk / KPC:6.1f} kpc s_k {sk:.4f} | w_sw {etot:+.3e} J/m^3 "
      f"(held W {eW:+.2e}, held h-term {eh:+.1e}, dust {ed:+.1e}) dw_sw/dR {dE:+.3e} J/m^4 -> E''(S=0) {E2_S0:+.3e} "
      f"{'STABLE' if stable else 'UNSTABLE'} | DeltaV_eq/rho_DE c^2 {dV_over_rhoDE:+.2e} | psi_A(0.1 x_k) {psi01:.3f} v_f^2, "
      f"half-spread {psi01 / 2:.3f} v_f^2 = {psi01 / 2 * (vf / 1e3)**2:.0f} (km/s)^2; psi_A(x_k/2) {psi05 * (vf / 1e3)**2:.0f} (km/s)^2")

for fo in FOOT:
    cs = [o for o in res["cells"] if o["footing"] == fo]
    nst = sum(o["stable_S0"] for o in cs)
    hs = [o["latent_halfspread_vf2"] for o in cs]; h5 = [o["psiA_0p5xk_kms2"] for o in cs]
    dv = [o["DeltaV_eq_over_rhoDEc2"] for o in cs]
    word_D3d = ("UNSTABLE (critical bubble) in every cell" if nst == 0 else
                ("STABLE in every cell" if nst == len(cs) else f"MIXED ({nst}/{len(cs)} stable)"))
    word_E = "NEEDS A SINK" if max(hs) >= 0.1 else "NO SINK NEEDED"
    res["per_footing"][fo] = dict(stable_cells=nst, n=len(cs), D3d=word_D3d, DeltaV_over_rhoDEc2=[min(dv), max(dv)],
                                  latent_halfspread_vf2=[min(hs), max(hs)], psiA_half_kms2=[min(h5), max(h5)], E=word_E,
                                  D4b=("BREAKS D4 (DeltaV_eq > 0: sigma_in is the lower vacuum at zero charge)" if min(dv) > 0 else
                                       "DeltaV_eq <= 0 somewhere"))
    P(f"[{fo}] D3(d): {word_D3d} ({nst}/{len(cs)} stable at S = 0; S > 0 only lowers E''); D4(b): DeltaV_eq/rho_DE c^2 "
      f"{min(dv):.2e} to {max(dv):.2e}; E: latent half-spread {min(hs):.3f}-{max(hs):.3f} v_f^2 -> {word_E}; psi_A(x_k/2) across cells "
      f"{min(h5):.0f}-{max(h5):.0f} (km/s)^2 (a universal lambda misses by up to {(max(h5) - min(h5)) / 2:.0f})")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
