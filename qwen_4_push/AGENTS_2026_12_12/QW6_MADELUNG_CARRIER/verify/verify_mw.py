#!/usr/bin/env python3
"""Independent verification of the MW numbers (T3) for QW6_MADELUNG_CARRIER.

Independent operator construction (checked against axi2d_common.smooth at constant mu),
independent fixed-point iteration (damped 0.5) and INDEPENDENT UNIT CONVERSION
(rho_ph is in Msun/kpc^3; rho_c0 in kg/m^3 -> 33.556 Msun/kpc^3).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts"))
import axi2d_common as C

MSUN = 1.98892e30
KPC = 3.0856775814913673e19
MU0 = C.MU
RHO_C0_SI = 2.2716978334376505e-27          # kg/m^3 (frozen criteria / B2)
RHO_C0_CODE = RHO_C0_SI / (MSUN / KPC ** 3)  # Msun/kpc^3
print(f"rho_c0 = {RHO_C0_SI!r} kg/m^3 = {RHO_C0_CODE:.6f} Msun/kpc^3")
print(f"mu0 = {MU0} /kpc; 1/Msun/kpc^3 = {MSUN/KPC**3:.6e} kg/m^3")

gr, rho, Mc, solN, solL, meta = C.solve_fields("canonical")
V = C.grid_volume(gr)
rho_ph, V, mask = C.phantom_density(gr, rho, solL, solN)
print("rho_ph(R0,plane) = %.6e Msun/kpc^3 = %.6f Msun/pc^3 ; ratio to rho_c0 = %.4e" %
      (rho_ph[int(np.searchsorted(gr.Re, C.R0)) - 1, 3], rho_ph[int(np.searchsorted(gr.Re, C.R0)) - 1, 3] / 1e9,
       rho_ph[int(np.searchsorted(gr.Re, C.R0)) - 1, 3] / RHO_C0_CODE))

oneR = np.ones_like(gr.AR); oneZ = np.ones_like(gr.AZ)
A, bR, bZ = gr.matrix(oneR, oneZ, np.ones(gr.nz), np.ones(gr.nR))

def smooth_var(rho_ph, m2, V):
    D = sparse.diags((m2 * V).ravel()) - A
    rhs = (m2 * V * rho_ph).ravel()
    return splu(D.tocsc()).solve(rhs).reshape(gr.nR, gr.nz)

# operator check against the record helper at constant mu
m2c = np.full(rho_ph.shape, MU0 ** 2)
a = smooth_var(rho_ph, m2c, V)
b = C.smooth(gr, rho_ph, V)
print("operator check vs axi2d_common.smooth (const mu): max rel dev %.3e" % (np.max(np.abs(a - b)) / np.max(np.abs(b))))

def fixed_point(rho_ph, rho_star, omega=0.6, tol=2e-6, nmax=25, label=""):
    rho = rho_ph.copy()
    hist = []
    for it in range(1, nmax + 1):
        m2 = MU0 ** 2 * rho / rho_star
        g = smooth_var(rho_ph, m2, V)
        new = (1 - omega) * rho + omega * g
        d = float(np.max(np.abs(new - rho)) / np.max(np.abs(new)))
        hist.append(d); rho = new
        if d < tol:
            break
    # nonlinear residual of the fixed point
    m2 = MU0 ** 2 * rho / rho_star
    res = (m2 * V * rho_ph).ravel() - (sparse.diags((m2 * V).ravel()) - A) @ rho.ravel()
    nres = float(np.max(np.abs(res)) / np.max(np.abs(m2 * V * rho_ph)))
    return rho, hist, nres

def grade(rho_c, foot):
    gRc, gzc = C.newton_field(gr, rho_c, V)
    F = C.Field(gr, solN["dPdR"] + gRc, solN["dPdz"] + gzc)
    q = C.qrho(F, rho_c, gr)
    kz = C.kz_over_2pG(F.kz(C.R0, C.Z_REF))
    kg = C.kz_grade(F, C.load_kz())
    vc = {str(r): C.vc_km_s(F, r) for r in (8.122, 20, 30, 40, 50, 60)}
    dg = C.desi_grade(F, foot)
    band = C.LFL1_BANDS[foot][8.122]
    return dict(q_rho=float(q), kz=float(kz), kz_err=float(abs(kz - 66.4) / 2.2),
                vc=vc, M80=float(dg["M80"] / 1e11), M80_sigma=float(dg["M80_sigma"]),
                A_star=float(dg["A_star"]), chi2dof=float(dg["chi2dof"]),
                vc_in_band=bool(band[0] - 5 <= vc["8.122"] <= band[1] + 5),
                q_pass=bool(q >= 0.70), q_band=bool(0.80 <= q <= 1.00), kz_pass=bool(abs(kz - 66.4) / 2.2 <= 2.0)), F

iR = int(np.searchsorted(gr.Re, C.R0)) - 1
i23 = int(np.searchsorted(gr.Re, 2.3)) - 1

print()
print("=" * 100)
print("N-a: rho_* = rho_c0 = %.4f Msun/kpc^3 (the frozen primary)" % RHO_C0_CODE)
print("=" * 100)
t = time.time()
rho_a, hist_a, nres_a = fixed_point(rho_ph, RHO_C0_CODE)
mu_R = math.sqrt(float(rho_a[iR, 3]) / RHO_C0_CODE)
mu_23 = math.sqrt(float(rho_a[i23, 3]) / RHO_C0_CODE)
g_a, F_a = grade(rho_a, "canonical")
print(f"  iters {len(hist_a)} final rel {hist_a[-1]:.2e} nonlinear residual {nres_a:.2e}; {time.time()-t:.1f} s")
print(f"  mu_eff/mu0 at (R_sun,0) = {mu_R:.2f} -> lambda_eff = {1/(MU0*mu_R)*1000:.1f} pc")
print(f"  mu_eff/mu0 at (2.3 kpc,0) = {mu_23:.2f}")
print(f"  q_rho {g_a['q_rho']:.4f} (>=0.70 {g_a['q_pass']}, band {g_a['q_band']}); K_z {g_a['kz']:.2f} ({g_a['kz_err']:.2f} err);"
      f" V_c(R0) {g_a['vc']['8.122']:.1f} (band {g_a['vc_in_band']}); M80 {g_a['M80']:.3f} ({g_a['M80_sigma']:+.2f}s); A* {g_a['A_star']:.4f}")
print(f"  V_c 20/30/40/50/60: " + " / ".join(f"{g_a['vc'][str(r)]:.1f}" for r in (20, 30, 40, 50, 60)))
print("  (reference: exact field q_rho 0.0762, K_z 92.39, V_c 215.3)")

print()
print("=" * 100)
print("N-b: rho_* = rho_c(R_sun,0) self-consistently (diagnostic re-calibration)")
print("=" * 100)
rho_star = float(rho_ph[iR, 3])
outer = []
for k in range(3):
    rho_b, hist_b, nres_b = fixed_point(rho_ph, rho_star)
    new = float(rho_b[iR, 3])
    outer.append((rho_star, new, len(hist_b), hist_b[-1], nres_b))
    print(f"  outer {k}: rho_* {rho_star:.6e} -> rho_c(R0) {new:.6e}  rel {abs(new/rho_star-1):.2e}; inner {len(hist_b)} it, res {nres_b:.2e}")
    if abs(new / rho_star - 1) < 1e-4:
        break
    rho_star = new
g_b, F_b = grade(rho_b, "canonical")
mu_Rb = math.sqrt(float(rho_b[iR, 3]) / rho_star)
print(f"  rho_* settles {rho_star:.6e} Msun/kpc^3 = {rho_star/RHO_C0_CODE:.4e} rho_c0; mu_eff(R0)/mu0 = {mu_Rb:.6f}")
print(f"  mu_eff/mu0 at 1.1 kpc height: {math.sqrt(float(rho_b[iR, int(np.searchsorted(gr.ze, 1.1))-1])/rho_star):.3f};"
      f" at (0,R_sun): {math.sqrt(float(rho_b[3, int(np.searchsorted(gr.ze, C.R0))-1])/rho_star):.3f};"
      f" at (2.3 kpc,0): {math.sqrt(float(rho_b[i23,3])/rho_star):.3f}")
print(f"  q_rho {g_b['q_rho']:.4f} (>=0.70 {g_b['q_pass']}, band {g_b['q_band']}); K_z {g_b['kz']:.2f} ({g_b['kz_err']:.2f} err);"
      f" V_c(R0) {g_b['vc']['8.122']:.1f} (band {g_b['vc_in_band']}); M80 {g_b['M80']:.3f} ({g_b['M80_sigma']:+.2f}s); A* {g_b['A_star']:.4f}")
print(f"  V_c 20/30/40/50/60: " + " / ".join(f"{g_b['vc'][str(r)]:.1f}" for r in (20, 30, 40, 50, 60)))

json.dump(dict(rho_c0_code=RHO_C0_CODE,
               N_a=dict(iters=len(hist_a), resid=hist_a[-1], nres=nres_a, mu_Rsun=mu_R, graded=g_a),
               N_b=dict(rho_star=rho_star, rho_star_over_rho_c0=rho_star / RHO_C0_CODE, outer=outer,
                        mu_Rsun=mu_Rb, graded=g_b)),
          open(os.path.join(LANE, "_scratch", "verify_mw.json"), "w"), indent=1)
print()
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
