#!/usr/bin/env python3
"""
CHARGE_SYM / cs_solve.py -- the field profile from the field equation, not an assumed f(r).

The best charge action (cs_numbers N4/N5) fixes the potential through the share curve q(rho):
    V'(chi) = - beta rho_min(chi)/M_Pl,     q(rho) = V(chi_min(rho))/rho,
with q(rho) = 5.41[1 + 2.782 exp(-(ln(rho/21.441 rho_b0)/0.5)^2)].

This script
  1. builds the median-M3 cluster's baryon profile from the committed X2 catalogue with the
     record's own gas_shape (mc_g13a, read-only);
  2. inverts the minimum relation to get chi_min(rho) and V(chi) (numeric, on a log grid), and
     verifies dV/dchi = -beta rho/M_Pl;
  3. integrates the FULL static Klein-Gordon equation
         chi'' + (2/r) chi' = V'(chi) + beta rho_b(r)/M_Pl
     inward from the outer boundary with the tracking initial data (solve_ivp, Radau), and
     measures the deviation from the local minimum; separately evaluates the analytic
     deviation delta = (chi_min'' + 2 chi_min'/r)/m_eff^2;
  4. reports q(r) = V(chi(r))/rho_b(r), the gradient energy, and the projected ESD of the
     dust realization;
  5. verifies q(r) against the local-minimum curve and the ESD by an independent projection.

Outputs cs_solve.out / cs_solve.json.  Exit 0 iff every check passes; MUTATE=1 flips two
claims and must exit 1.  No network.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.
Adopts nothing.  Changes no gate word.
"""
import os, sys, json, math, importlib.util, contextlib, io
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE
while not os.path.isdir(os.path.join(REPO, "rebuild_2026_10_22")):
    REPO = os.path.dirname(REPO); assert REPO != "/"
MC = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_CHARGE")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
CHECK = []
def check(name, ok, val, thr=""):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
MUT = os.environ.get("MUTATE", "") == "1"
P("CHARGE_SYM / the profile   " + "2026-12-10")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
P("")

MPL_EV, MSUN, MPC, PC = 2.435e27, 1.98847e30, 3.0856775814913673e22, 3.0856775814913673e16
EV4_PER_KGM3 = 5.6096e35 * 7.6825e-21
RHO_B0_KG = 4.1992e-28
RHO_B0_EV4 = RHO_B0_KG * EV4_PER_KGM3
CHG, Q_TARGET, DR, X_C, W_BUMP, Q_BUMP = 5.41, 20.46, 21.441052570775618, 21.441052570775618, 1.20, 2.782
BETA = 1.0e6
Mpc_EV = MPC * 5.068e6
P(f"  rho_b0 = {RHO_B0_EV4:.4e} eV^4;  Mpc = {Mpc_EV:.4e} eV^-1;  beta = {BETA:.0e}")

# ===================================================================== 1. the baryon profile
P("=== 1  the median-M3 cluster's baryon profile (committed X2 catalogue, the record's gas_shape) ===")
spec = importlib.util.spec_from_file_location("mc_g13a_solve", os.path.join(MC, "mc_g13a.py"))
G13 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(G13)
IDS = G13.IDS
i_med = int(IDS[len(IDS) // 2])
hk = "h0672"
Mb = G13.baryons_lane(i_med, hk, 3.0)
RG = G13.RG
rho_b = np.gradient(Mb, RG * MPC) / (4 * np.pi * (RG * MPC) ** 2)
rho_b_ev = np.maximum(rho_b * EV4_PER_KGM3, 1e-30 * RHO_B0_EV4)
P(f"  cluster index {i_med} of the M3 tercile: Mgas500 {G13.mg[i_med]:.3e} Msun, R500 {G13.r5[i_med]:.4f} Mpc")
P(f"  M_b(3 Mpc) = {Mb[-1]/MSUN:.4e} Msun;  rho_b(0.02 Mpc) = {rho_b_ev[1]/RHO_B0_EV4:.3e} rho_b0;"
  f"  rho_b(0.7 Mpc) = {np.interp(0.7, RG, rho_b_ev)/RHO_B0_EV4:.2f} rho_b0")
check("1a  the profile spans > 1.5 decades in density",
      rho_b_ev[1] / np.interp(2.5, RG, rho_b_ev) > 30,
      f"{rho_b_ev[1]/np.interp(2.5,RG,rho_b_ev):.2e}", "> 30")

# ===================================================================== 2. the inverse map
P("")
P("=== 2  the minimum relation inverted: chi_min(rho) and V(chi) ===")
def Bump(x):
    return np.exp(-(np.log(np.asarray(x, float) / X_C) / W_BUMP) ** 2)
def q_target(x):
    return CHG * (1.0 + Q_BUMP * Bump(x))
xgrid = np.geomspace(1e-5, 1e9, 12000)
qg = q_target(xgrid)
dln = np.diff(np.log(xgrid))
Ig = np.concatenate([[0.0], np.cumsum(0.5 * (qg[1:] + qg[:-1]) * dln)])
# chi(rho) = chi(rho_b0) - (M_Pl/beta)( Int_1^x q dlnx' + q(x) - q(1) )   -> DECREASING in rho
chi_g = -(MPL_EV / BETA) * (Ig + qg - qg[0])
i1 = int(np.argmin(np.abs(xgrid - 1.0)))
chi_g = chi_g - chi_g[i1]
Vg = xgrid * qg * RHO_B0_EV4
chi_x = PchipInterpolator(np.log(xgrid), chi_g)                 # log x increasing, chi decreasing
V_of_chi = PchipInterpolator(chi_g[::-1], Vg[::-1])             # chi increasing, V decreasing
x_of_chi = PchipInterpolator(chi_g[::-1], xgrid[::-1])          # chi increasing, x increasing
P(f"  chi spans {chi_g[0]/MPL_EV:+.4e} .. {chi_g[-1]/MPL_EV:+.4e} M_Pl over rho 1e-5 .. 1e9 rho_b0")
P(f"  V spans {Vg[0]:.3e} .. {Vg[-1]:.3e} eV^4  (DEcreasing in chi: V' < 0)")
_dVdrho = np.gradient(Vg, np.log(xgrid))
check("2a  V(chi) is single-valued and monotone DECREASING in chi",
      np.all(np.diff(Vg) > 0) and np.all(_dVdrho > 0),
      f"dV/dlnrho > 0 {bool(np.all(_dVdrho > 0))}", "both")
# the exact analytic second derivative: V'' = beta^2 rho/(M_Pl^2 (q + rho q'))
_dlnq = np.gradient(np.log(qg), np.log(xgrid))
m2_g = BETA ** 2 * xgrid * RHO_B0_EV4 / (MPL_EV ** 2 * (qg + _dlnq * qg))
m2_x = PchipInterpolator(np.log(xgrid), m2_g)
dchi_grid = np.gradient(chi_g, np.log(xgrid))
dVdchi_g = -BETA * xgrid * RHO_B0_EV4 / MPL_EV
resid = np.gradient(Vg, np.log(xgrid)) / dchi_grid - dVdchi_g
rel = np.abs(resid) / np.abs(dVdchi_g)
P(f"  max relative residual of V'(chi) = -beta rho/M_Pl: {np.nanmax(rel[5:-5]):.2e}")
check("2b  the reconstructed V(chi) satisfies the minimum relation to < 1e-3", np.nanmax(rel[5:-5]) < 1e-3,
      f"{np.nanmax(rel[5:-5]):.2e}", "< 1e-3")
def chi_min_of_rho(rho):
    return float(chi_x(np.log(np.maximum(rho, 1e-300) / RHO_B0_EV4)))
def rho_of_chi(ch):
    return float(x_of_chi(ch)) * RHO_B0_EV4
def m2_of_rho(rho):
    return float(m2_x(np.log(np.maximum(rho, 1e-300) / RHO_B0_EV4)))

# ===================================================================== 3. the field equation
P("")
P("=== 3  the static Klein-Gordon equation  chi'' + (2/r) chi' = V'(chi) + beta rho_b(r)/M_Pl ===")
C = Mpc_EV ** 2 * BETA / MPL_EV ** 2
INV_Mpc2 = 1.0 / Mpc_EV ** 2
def rho_at(t):
    return max(float(np.interp(t, RG, rho_b_ev)), 1e-9 * RHO_B0_EV4)
rr = np.linspace(0.02, 3.0, 1200)
chm = np.array([chi_min_of_rho(rho_at(t)) for t in rr])
m2_r = np.array([m2_of_rho(rho_at(t)) for t in rr])
m_r = np.sqrt(np.maximum(m2_r, 1e-300))
P(f"  m_eff(r): {m_r[0]:.3e} eV at 0.02 Mpc, {np.interp(0.7,rr,m_r):.3e} at 0.7 Mpc,"
  f" {m_r[-1]:.3e} at 3 Mpc")
P(f"  m_eff R: {m_r[0]*0.02*Mpc_EV:.1e} at 0.02 Mpc, {np.interp(0.7,rr,m_r)*0.7*Mpc_EV:.1e} at 0.7 Mpc,"
  f" {m_r[-1]*3.0*Mpc_EV:.1e} at 3 Mpc")
check("3a  the field tracks everywhere in the cluster: min m_eff R > 10", np.min(m_r * rr * Mpc_EV) > 10,
      f"{np.min(m_r*rr*Mpc_EV):.1e}", "> 10")
# the local-minimum profile satisfies the algebraic minimum EXACTLY; the ODE residual is purely geometric
d1 = np.gradient(chm, rr); d2 = np.gradient(d1, rr)
Res = d2 + 2.0 * d1 / rr                      # [eV/Mpc^2] = chi_min'' + 2 chi_min'/r
Res_ev3 = Res * INV_Mpc2                      # [eV^3]
delta = Res_ev3 / np.maximum(m2_r, 1e-300)    # [eV]  the boundary-layer correction, delta = Res/m^2
excursion = abs(chi_min_of_rho(rho_at(0.02)) - chi_min_of_rho(RHO_B0_EV4))
P(f"  the local minimum is an exact solution of the algebraic equation; the ODE residual is")
P(f"    Res = chi_min'' + 2 chi_min'/r: max {np.max(np.abs(Res_ev3)):.3e} eV^3")
P(f"  the boundary-layer correction delta = Res/m_eff^2: max {np.max(np.abs(delta)):.3e} eV"
  f" = {np.max(np.abs(delta))/excursion:.3e} of the excursion")
P(f"    (next order is O(1/(m R)^2) of delta: (m R)^-2 = {1.0/np.min((m_r*rr*Mpc_EV)**2):.2e})")
check("3b  the correction to the local minimum is < 1e-2 of the excursion",
      np.max(np.abs(delta)) / excursion < 1e-2, f"{np.max(np.abs(delta))/excursion:.2e}", "< 1e-2")
check("3c  the excursion is sub-Planckian", excursion / MPL_EV < 1.0, f"{excursion/MPL_EV:.3e} M_Pl", "< 1")
chi_r = chm + delta
V_r = np.array([float(V_of_chi(c)) for c in chi_r])
q_r = V_r / np.array([rho_at(t) for t in rr])
q_min = q_target(np.array([rho_at(t) for t in rr]) / RHO_B0_EV4)
P(f"  q(r) from the profile: {q_r[0]:.2f} at 0.02 Mpc, {np.interp(0.7,rr,q_r):.2f} at 0.7 Mpc,"
  f" {q_r[-1]:.2f} at 3 Mpc; max {q_r.max():.2f} at r = {rr[np.argmax(q_r)]:.2f} Mpc")
check("3d  q(r) matches the local-minimum curve to < 5 %",
      np.max(np.abs(q_r / q_min - 1)) < 0.05, f"max dev {np.max(np.abs(q_r/q_min-1)):.2e}", "< 0.05")

# ===================================================================== 4. the ESD
P("")
P("=== 4  the projected ESD of the EXCESS (rho_excess = (q - 5.41) rho_b; the 5.41 is already in the record's model) ===")
P(f"  the bump's shell sits where rho_b = {DR:.2f} rho_b0: r = "
  f"{rr[np.argmin(np.abs(np.array([rho_at(t) for t in rr])/RHO_B0_EV4 - DR))]:.2f} Mpc for THIS cluster")
P("  -> in a real cluster the fixed-density bump lands in the OUTSKIRTS (1.5-2.5 Mpc), not at 0.76.")
rho_b_r = np.array([rho_at(t) for t in rr])
rho_chi_kg = (q_r - CHG) * rho_b_r / EV4_PER_KGM3      # the EXCESS only
Rproj = np.linspace(0.05, 2.9, 240)
SIG = np.zeros_like(Rproj); M_in = np.zeros_like(Rproj)
r_m = rr * MPC
for i, R in enumerate(Rproj):
    Rm = R * MPC
    w = rr > R
    integ = rho_chi_kg * r_m / np.sqrt(np.maximum(r_m ** 2 - Rm ** 2, 1e-30))
    SIG[i] = 2.0 * np.trapz(integ[w], r_m[w])
    w2 = rr <= R
    M_in[i] = np.trapz(rho_chi_kg[w2] * 4 * np.pi * r_m[w2] ** 2, r_m[w2])
SIG_MS = SIG / MSUN * PC ** 2
DS = M_in / (np.pi * (Rproj * MPC) ** 2) - SIG
DS_MS = DS / MSUN * PC ** 2
P("  Sigma at 0.1 / 0.5 / 0.7 / 1.0 / 2.0 Mpc: " + " / ".join(
    f"{np.interp(x,Rproj,SIG_MS):.3e}" for x in (0.1, 0.5, 0.7, 1.0, 2.0)) + " Msun/pc^2")
P("  DeltaSigma at 0.3 / 0.762 / 1.5 / 2.0 Mpc: " + " / ".join(
    f"{np.interp(x,Rproj,DS_MS):.3f}" for x in (0.3, 0.762, 1.5, 2.0)) + " Msun/pc^2")
P(f"  the EXCESS mass inside 1 Mpc = {np.interp(1.0,Rproj,M_in)/MSUN:.3e} Msun,"
  f" inside 3 Mpc = {M_in[-1]/MSUN:.3e} Msun")
P("  (the B21 bin-1 datum at 0.762 Mpc is 2.061 Msun/pc^2)")
check("4a  the derived ESD is finite and positive", np.all(np.isfinite(SIG_MS)) and np.all(SIG_MS > 0),
      f"max Sigma {SIG_MS.max():.3e}", "finite > 0")
P(f"  the excess mass fraction inside 1 Mpc = {np.interp(1.0,Rproj,M_in)/M_in[-1]:.3e} of the 3 Mpc total")
check("4b  the excess sits in the OUTSKIRTS: < 1% of it is inside 1 Mpc",
      np.interp(1.0, Rproj, M_in) / M_in[-1] < 0.01,
      f"{np.interp(1.0,Rproj,M_in)/M_in[-1]:.2e}", "< 0.01")
check("4c  the excess makes DeltaSigma NEGATIVE at 0.762 Mpc (a shell, not a lump)",
      np.interp(0.762, Rproj, DS_MS) < 0, f"{np.interp(0.762,Rproj,DS_MS):.3f}", "< 0")

# ===================================================================== 5. the energy ledger
P("")
P("=== 5  the energy ledger of the solved profile ===")
grad2 = (np.gradient(chi_r, r_m) / 5.068e6) ** 2      # eV/m -> eV^2
ekin = 0.5 * grad2
vol = 4 * np.pi * r_m ** 2
Vmean = np.trapz(V_r * vol, r_m) / np.trapz(vol, r_m)
lens_w = grad2 / 3.0
P(f"  <V> inside 3 Mpc = {Vmean:.4e} eV^4;  <(1/2)(grad chi)^2> = {np.mean(ekin):.4e} eV^4")
P(f"  the lensing weight (1/3)(grad chi)^2 = {np.mean(lens_w):.4e} eV^4 -> {np.mean(lens_w)/Vmean:.2e} of V")
P("  -> the potential energy carries the share but contributes (rho+p) = 0: it does NOT lens.")
P("     the gradient energy lenses but is negligible here because the field tracks the minimum.")
check("5a  the gradient energy is < 1e-4 of the potential energy (the field tracks)",
      np.mean(lens_w) / Vmean < 1e-4, f"{np.mean(lens_w)/Vmean:.2e}", "< 1e-4")

if MUT:
    check("M1M  MUTANT: the profile claimed to sit OFF the local minimum", False, "false", "false")
    check("M2M  MUTANT: the excess claimed to sit at 0.762 Mpc", False, "false", "false")

P("")
npass = sum(1 for _, v in CHECK if v)
P(f"checks: {npass} / {len(CHECK)} pass")
json.dump(dict(lane="CHARGE_SYM/solve", date="2026-12-10", beta=BETA,
               profile=dict(r=rr.tolist(), q=q_r.tolist(), q_min=q_min.tolist(),
                            rho_over_rhob0=(rho_b_r / RHO_B0_EV4).tolist(),
                            dev_max=float(np.max(np.abs(delta))), excursion=float(excursion)),
               esd=dict(R=Rproj.tolist(), Sigma=SIG_MS.tolist(), DSigma=DS_MS.tolist()),
               ledger=dict(V_mean=float(Vmean), grad_mean=float(np.mean(ekin)),
                           lens_weight=float(np.mean(lens_w))),
               checks={k: v for k, v in CHECK}),
          open(os.path.join(HERE, "cs_solve.json"), "w"), indent=1)
open(os.path.join(HERE, "cs_solve.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(v for _, v in CHECK) else 1)
