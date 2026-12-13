#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV R6: BBN (Delta N_eff) and the z = 3 Ly-alpha coldness clauses.

(1) Action B limit mu -> infinity: Omega_stiff,0 = (3/4) Omega_c^2 (H0/(c mu))^2 -> 0 (sympy limit);
    control C6: the committed finite-mu value from QW6_EPOCH_BBN_AUDIT's own functions (read-only exec).
(2) z = 3: f_qp,cosmic = mass fraction in halos with v_vir > v_c, Tinker08 at sigma D(z) from the record's
    CFG556 halo model as loaded by FDP1 (read-only exec of CFG556's prefix, exactly FDP1's route);
    halo boundary = Delta 200 x mean (Tinker08's definition), v_vir = sqrt(G M / R).
(3) Printed, not gated (DEPARTURES D1): the Landau criterion for a Bogoliubov condensate,
    v_c = min_p eps(p)/p = c_s, so v_c >= 250 km/s forces c_s >= 250 km/s; the z = 3 Jeans wavenumber at
    c_s = v_c is printed beside the frozen c_s = 0 reading, and the ideal-BEC T_c at the matching mass.
Run: python3 -B R6/scripts/r6_bbn_lya.py -> R6/r6_bbn_lya.out + R6/R6_results.json. No network.
"""
import os, sys, io, json, math, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
import sympy as sp
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); R6 = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(R6, "..", "..", "..", ".."))
OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))

# ---- (1) BBN
Oc, H0, c, mu = sp.symbols("Omega_c H0 c mu", positive=True)
ost = sp.Rational(3, 4) * Oc ** 2 * (H0 / (c * mu)) ** 2
lim = sp.limit(ost, mu, sp.oo)
P(f"(1) Omega_stiff,0 = {ost};  limit mu -> oo = {lim}  => Delta N_eff = 0 exactly (< 0.1): {'PASS' if lim == 0 else 'FAIL'}")
B = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW6_EPOCH_BBN_AUDIT", "qw6_epoch_bbn.py")
src = open(B).read(); G = {"__file__": B, "__name__": "bbn_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("def main():")], B, "exec"), G)
D = G["D"]
oc_b2 = G["OC_B2"] / G["H_B2"] ** 2
ost_b2 = G["omega_stiff"](G["h0_over_cmu"](G["H_B2"]), oc_b2)
ost_claim = G["omega_stiff"](G["H_CLAIM"] * D(10) ** 3 / (D(10) ** 5) * D(10) ** 2 / D(100) / D(1), G["OC_CLAIM"]) if False else None
P(f"    C6 (finite mu = 198/Mpc, record B2 background): Omega_stiff,0 = {float(ost_b2):.12e}  (committed comparator 6.852053366514e-14; "
  f"rel {abs(float(ost_b2) / 6.852053366514e-14 - 1):.2e})")
RES["bbn"] = dict(limit=str(lim), pass_=bool(lim == 0), C6_Omega_stiff0=float(ost_b2),
                  C6_rel=abs(float(ost_b2) / 6.852053366514e-14 - 1))

# ---- (2) z = 3 quasiparticle mass fraction from the record's Tinker08
S5 = os.path.join(REPO, "campaign_fresh_gravity", "CFG556_halo_model_matter_power", "cfg556_halo_model.py")
s5 = open(S5).read(); H5 = {"__file__": S5, "__name__": "cfg556_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s5[:s5.index("def U_std():")], S5, "exec"), H5)
RHO, MM, h5, SIG, DLM, dlns, Om = (H5[k] for k in ("RHO_M", "MM", "h", "SIG", "DLM", "dlns", "Om"))
def growth(z):
    a = 1 / (1 + z); E = lambda a: math.sqrt(Om / a ** 3 + 1 - Om)
    I = lambda a: quad(lambda x: 1 / (x * E(x)) ** 3, 0, a, epsabs=0, epsrel=1e-11)[0]
    return E(a) * I(a) / (E(1.0) * I(1.0))
def weights(z):  # FDP1's mf(z), verbatim formula
    s = SIG * growth(z); fT = 0.186 * ((s / 2.57) ** -1.47 + 1) * np.exp(-1.19 / s ** 2)
    return fT * RHO / MM * (-dlns) * DLM
GN, MSUN, MPC = 6.67430e-11, 1.98892e30, 3.0856775814913673e22
P(f"(2) CFG556 grid: log10 M {math.log10(MM.min()):.2f}..{math.log10(MM.max()):.2f} (Msun/h), RHO_M {RHO:.4e} (Msun h^2/Mpc^3, comoving), Om {Om:.5f}, h {h5}")
W0 = weights(0.0); P(f"    mass fraction on grid at z = 0: {float(np.sum(W0 * MM) / RHO):.4f}")
def fqp(z, vc_kms, p=3.0):
    W = weights(z)
    rho_phys = RHO * (1 + z) ** 3 * h5 ** 2 * MSUN / MPC ** 3          # kg/m^3, physical mean matter
    M = MM / h5 * MSUN
    R = (3 * M / (4 * math.pi * 200 * rho_phys)) ** (1 / 3)
    v = np.sqrt(GN * M / R) / 1e3
    f = np.minimum(1.0, (v / vc_kms) ** p) if vc_kms > 0 else np.ones_like(v)
    hard = float(np.sum((W * MM)[v > vc_kms]) / RHO)
    soft = float(np.sum(W * MM * f) / RHO)
    Mc = float(np.interp(vc_kms, v, MM)) if v.max() > vc_kms else float("inf")
    return hard, soft, Mc
RES["lya"] = {}
for vc in (250.0, 300.0, 380.0):
    hard, soft, Mc = fqp(3.0, vc)
    RES["lya"][str(int(vc))] = dict(f_qp_hard=hard, f_qp_landau_weighted=soft, M_at_vc_Msun_h=Mc)
    P(f"    z = 3, v_c = {vc:.0f}: f_qp,cosmic (frozen integral, v_vir > v_c) = {hard:.3e}; Landau-weighted (sub-v_c halos at f = (v/v_c)^3) = {soft:.3e}; "
      f"M(v_vir = v_c) = {Mc:.3e} Msun/h  -> {'PASS' if hard < 1e-2 else 'FAIL'} (< 1e-2)")

# ---- (3) the Landau criterion (printed, not gated; DEPARTURES D1)
HBAR, MP, KB = 1.054571817e-34, 1.67262192369e-27, 1.380649e-23
meff = 0.3 * MP
H0s = 100 * h5 * 1e3 / MPC
rho_m3 = 3 * H0s ** 2 / (8 * math.pi * GN) * Om * 4 ** 3
for vc in (250.0, 380.0):
    cs = vc * 1e3
    kJ_phys = math.sqrt(4 * math.pi * GN * rho_m3) / cs
    kJ_com_hMpc = kJ_phys * 4 * MPC / h5
    Tc_match = meff * cs ** 2 / KB
    n = rho_m3 / meff
    Tc_bec = 3.3125 * HBAR ** 2 * n ** (2 / 3) / (meff * KB)
    RES.setdefault("landau", {})[str(int(vc))] = dict(kJ_comoving_h_per_Mpc=kJ_com_hMpc, Tc_matching_K=Tc_match, Tc_idealBEC_K=Tc_bec)
    P(f"(3) c_s = v_c = {vc:.0f} km/s (Landau, Bogoliubov): z = 3 Jeans k_J = {kJ_com_hMpc:.3f} h/Mpc comoving (Ly-alpha needs k_cut >> 3 h/Mpc); "
      f"T_c by matching = {Tc_match:.3e} K vs ideal-BEC T_c at m_eff = 0.3 m_p and the z = 3 mean density = {Tc_bec:.3e} K")
kQ = (16 * math.pi * GN * rho_m3 * meff ** 2 / HBAR ** 2) ** 0.25 * 4 * MPC / h5
RES["frozen_cs0"] = dict(k_quantum_jeans_comoving_h_per_Mpc=kQ)
P(f"    frozen reading c_s = 0: no healing scale (xi = hbar/(sqrt2 m c_s) diverges); the only cutoff is the quantum Jeans scale "
  f"k_Q = {kQ:.3e} h/Mpc >> 3 h/Mpc")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(R6, "r6_bbn_lya.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(R6, "R6_results.json"), "w"), indent=1, default=float)
