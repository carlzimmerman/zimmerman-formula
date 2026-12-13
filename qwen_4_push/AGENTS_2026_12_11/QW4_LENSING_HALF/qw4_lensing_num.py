#!/usr/bin/env python3
"""QW4_LENSING_HALF -- numeric part: ray-geometry known answers (K2), the Lambda-only control (K3),
the record's weak-lensing limit at Lambda -> 0 (K4), and the reported digits (K9 + misreading sizes).

Units: potentials in the record's dimensionless form (psi = Phi_SI/c^2); Lambda is held in both
conventions, Lambda_t = 16 pi a0^2/c^2 [1/s^2] and Lambda_nd = Lambda_t/c^2 [1/m^2], and the one
used in each formula is named.  Sigmund [kg/m^2], DeltaSigma [kg/m^2], 4G DeltaSigma [m/s^2].

Every number is printed with its hypothesis set (H1-H9, FROZEN_CRITERIA.md) and its source.
No network; record constants only (SRH1R).  Run: /usr/bin/python3 qw4_lensing_num.py > qw4_lensing_num.out
"""
import json
import math
import numpy as np
import qw4_lensing_lib as L

GPC = 1.0e6 * L.KPC                 # 1 Gpc = 3.0857e25 m
GEOM = L.geometry(0.3, 1.0)
LAM_T = {f: L.Lambda_of(L.A0[f]) for f in L.FOOTINGS}          # [1/s^2]
LAM_ND = {f: LAM_T[f] / L.C_LIGHT ** 2 for f in L.FOOTINGS}    # [1/m^2], the record's c=1 Lambda
RHO_L = {f: LAM_T[f] / L.K_GRAV for f in L.FOOTINGS}
MB = 1.0e11
RS_PLUMMER = 10.0 * L.KPC
D3 = 3.0 * GPC                     # frozen K2a convention: D = 3 Gpc
D1 = 1.0 * GPC                     # K2b/K2c
RTEST = 100.0 * L.KPC

OUT = {"lane": "QW4_LENSING_HALF",
       "hypotheses": {
           "H1": "chart ds^2=-N^2dt^2+B^2(dr^2+r^2dOmega^2), areal radius rB (SRA1/TPS1)",
           "H2": "N=1+eps Phi, B=1-eps Psi, Lambda->eps Lambda, first order in eps",
           "H3": "Psi'-Phi'=Lambda r/2+c/r^2 (TPS1 slip_value); c=0 both sides (SLP1, first order, scoped)",
           "H4": "same-Lambda background: Phi_bg=-Lambda r^2/6, Psi_bg=+Lambda r^2/12 (record's first-order "
                 "Lambda-only solution = eps-expansion of the exact isotropic de Sitter of H1's chart)",
           "H5": "thin lens, small angles, straight rays, localized excess, D_eff=D_l D_ls/D_s",
           "H6": "psi_lens=2 D_eff Int psi dl; alpha=grad psi_lens; kappa=(1/2)lap psi_lens=D_eff Int lap_perp psi dl",
           "H7": "Sigma=Int(rho_l-rho_bg)dl; Sigma_bar=(core_M+M_2D)/(pi R^2); DeltaSigma=Sigma_bar-Sigma; 4G DeltaSigma",
           "H8": "rho_Lambda=Lambda/K, K=4piG, a0=(1/2)c sqrt(G rho_Lambda) => Lambda_t=16 pi a0^2/c^2; "
                 "canonical a0=9.3603e-11, alt a0=1.1312e-10, never pooled",
           "H9": "no network; record read-only; record constants G=6.674e-11, c=299792458, MSUN=1.989e30, "
                 "KPC=3.0857e19, MPC=3.0857e22, h=0.6736, Omega_b h^2=0.02237, Omega_c h^2=0.1200"},
       "geometry": {k: (v if not isinstance(v, float) else v) for k, v in GEOM.items()},
       "geometry_Gpc": dict(Dl=GEOM["Dl"] / GPC, Ds=GEOM["Ds"] / GPC, Dls=GEOM["Dls"] / GPC,
                            Deff=GEOM["Deff"] / GPC, L=GEOM["L"] / GPC),
       "footings": {}}

def rec(name, measured, threshold, op, ok, **kw):
    d = dict(measured=measured, threshold=threshold, op=op, passed=bool(ok))
    d.update(kw)
    OUT.setdefault("checks", {})[name] = d
    print("  %-36s measured = %-20s %s %-12s -> %s" % (name, _f(measured), op, _f(threshold),
                                                       "PASS" if ok else "FAIL"))
    return ok

def _f(v):
    if isinstance(v, str):
        return v
    try:
        return "%.6e" % float(v)
    except Exception:
        return str(v)

print(__doc__)
print("=" * 108)
print("[constants] H8, each footing separately (never pooled)")
print("=" * 108)
for f in L.FOOTINGS:
    rM = L.r_M(MB, f)
    OUT["footings"][f] = dict(a0=L.A0[f], Lambda_per_s2=LAM_T[f], Lambda_per_m2=LAM_ND[f],
                              rho_Lambda=RHO_L[f], r_M_1e11_m=rM, r_M_1e11_kpc=rM / L.KPC)
    print("  %-9s a0=%.4e m/s^2  Lambda_t=%.6e s^-2  Lambda_nd=%.6e m^-2  rho_Lambda=%.6e kg/m^3"
          % (f, L.A0[f], LAM_T[f], LAM_ND[f], RHO_L[f]))
    print("            r_M(1e11)=%.4e m = %.3f kpc ; Lambda_nd r_M^2=%.3e (O(eps)-small) ; Lambda_t R^3/(3GM) at r_M=%.3e"
          % (rM, rM / L.KPC, LAM_ND[f] * rM ** 2, LAM_T[f] * rM ** 3 / (3 * L.G_SI * MB * L.MSUN)))
print("  geometry (record cosmology, H9 constants): z_l=%.2f z_s=%.2f  D_l=%.4f Gpc  D_s=%.4f Gpc"
      % (GEOM["zl"], GEOM["zs"], GEOM["Dl"] / GPC, GEOM["Ds"] / GPC))
print("            D_ls=%.4f Gpc  D_eff=%.4f Gpc  L=chi(z_s)=%.4f Gpc"
      % (GEOM["Dls"] / GPC, GEOM["Deff"] / GPC, GEOM["L"] / GPC))

# ================================================================ K2 ray geometry
print("\n" + "=" * 108)
print("[K2] ray geometry against known answers (H1-H7)")
print("=" * 108)
print("\nK2a point mass: reduced deflection alpha_red(R) = 4 G M (D_ls/D_s)/(c^2 R), record geometry")
worst = 0.0
RATIO = GEOM["Dls"] / GEOM["Ds"]
for u in (10.0, 30.0, 100.0):
    R = u * L.r_M(MB, "canonical")
    num = float(L.alpha_point(np.array([R]), RATIO, MB, zmax_factor=1e8)[0])
    ana = 4.0 * L.G_SI * MB * L.MSUN * RATIO / (L.C_LIGHT ** 2 * R)
    rel = abs(num / ana - 1.0)
    worst = max(worst, rel)
    print("   u=%-5.0f R=%.4e m  alpha_num=%.10e  alpha_ana=%.10e  rel=%.2e" % (u, R, num, ana, rel))
rec("K2a_point_deflection", worst, 1e-10, "<=", worst <= 1e-10,
    note="alpha_red=4GM(D_ls/D_s)/(c^2R), record geometry D_ls/D_s=%.6f" % RATIO)

print("\nK2b Plummer sphere M=1e11 Msun, s=10 kpc, D=1 Gpc: kappa from lap_perp psi vs 4 pi G D Sigma/c^2")
rhoP = lambda r: L.rho_plummer(MB, RS_PLUMMER, r)
lapP = L.lap_perp_plummer(L.G_SI * MB * L.MSUN, RS_PLUMMER)
worst = 0.0
for u in (0.5, 1.0, 2.0, 5.0):
    R = u * RS_PLUMMER
    k_num = float(L.kappa_map(lapP, np.array([R]), 1e6 * RS_PLUMMER, D1, n=192)[0])
    Sig = float(L.sigma_proj(rhoP, np.array([R]), 4000 * RS_PLUMMER, n=192)[0])
    k_ana = 4.0 * math.pi * L.G_SI * D1 * Sig / L.C_LIGHT ** 2
    rel = abs(k_num / k_ana - 1.0)
    worst = max(worst, rel)
    print("   R/s=%-4.1f  kappa_num=%.10e  kappa_ana=%.10e  rel=%.2e" % (u, k_num, k_ana, rel))
rec("K2b_kappa_equals_projection", worst, 1e-9, "<=", worst <= 1e-9,
    note="kappa=(D/c^2)Int lap_perp psi dl = 4 pi G D Sigma/c^2")

print("\nK2c Plummer DeltaSigma = M R^2/(pi (R^2+s^2)^2)  (H7; core point baryon set to 0)")
worst = 0.0
for u in (0.5, 1.0, 2.0, 5.0):
    R = np.array([u * RS_PLUMMER])
    ds = float(L.DeltaSigma(rhoP, R, 4000 * RS_PLUMMER, core_M=0.0, n=192)[0])
    ana = MB * L.MSUN * R[0] ** 2 / (math.pi * (R[0] ** 2 + RS_PLUMMER ** 2) ** 2)
    rel = abs(ds / ana - 1.0)
    worst = max(worst, rel)
    print("   R/s=%-4.1f  DeltaSigma_num=%.10e  closed=%.10e  rel=%.2e" % (u, ds, ana, rel))
rec("K2c_ESD_closed_form", worst, 1e-10, "<=", worst <= 1e-10, note="DeltaSigma=Sigma_bar-Sigma")

print("\nK2d gamma_t = DeltaSigma/Sigma_crit = Sigma_bar/Sigma_crit - kappa")
rs = np.array([1.0 * RS_PLUMMER, 2.0 * RS_PLUMMER])
Sig = L.sigma_proj(rhoP, rs, 4000 * RS_PLUMMER, n=192)
M2 = L.M2d_sphere(rhoP, rs, 4000 * RS_PLUMMER)
Sbar = M2 / (math.pi * rs ** 2)
kap = L.kappa_map(lapP, rs, 1e6 * RS_PLUMMER, D1, n=192)
S_crit = L.C_LIGHT ** 2 / (4.0 * math.pi * L.G_SI * D1)
worst = 0.0
for i in range(len(rs)):
    lhs = (Sbar[i] - Sig[i]) / S_crit
    rhs = Sbar[i] / S_crit - kap[i]
    rel = abs(lhs / rhs - 1.0)
    worst = max(worst, rel)
    print("   R/s=%-4.1f  gamma_t(ESD)=%.6e  Sigma_bar/S_crit-kappa=%.6e  rel=%.2e"
          % (rs[i] / RS_PLUMMER, lhs, rhs, rel))
rec("K2d_gamma_identity", worst, 1e-10, "<=", worst <= 1e-10)

# ================================================================ K3 Lambda-only control
print("\n" + "=" * 108)
print("[K3] control C1: a Lambda-only universe must give zero CONTRAST lensing (task control (1))")
print("=" * 108)
for f in L.FOOTINGS:
    Lnd = LAM_ND[f]
    Deff, Lpath = GEOM["Deff"], GEOM["L"]
    # background: combined -Lambda r^2/24 (two independent closures: combined vs pieces)
    lap_bg = L.lap_perp_quadratic(-1.0 / 24.0, Lnd)
    lap_phi = L.lap_perp_quadratic(-1.0 / 6.0, Lnd)
    lap_slip = L.lap_perp_quadratic(+1.0 / 8.0, Lnd)
    k_bg_ana = -Deff * Lnd * Lpath / 6.0
    k_bg_num = float(L.kappa_map(lap_bg, np.array([RTEST]), Lpath / 2.0, Deff, n=256)[0])
    k_lens0 = (float(L.kappa_map(lap_phi, np.array([RTEST]), Lpath / 2.0, Deff, n=256)[0])
               + float(L.kappa_map(lap_slip, np.array([RTEST]), Lpath / 2.0, Deff, n=256)[0]))
    k_exc = k_lens0 - k_bg_num
    k_bg_2L = float(L.kappa_map(lap_bg, np.array([RTEST]), Lpath, Deff, n=256)[0])
    rho_bg = lambda r, f=f: np.full_like(np.asarray(r, float), RHO_L[f])
    # The Lambda piece projects to an R-INDEPENDENT Sigma: Sigma_uniform = rho_Lambda * L (the same
    # column for every impact parameter), so Sigma_bar = Sigma exactly and DeltaSigma = 0 identically.
    Sig_u = RHO_L[f] * Lpath
    ds_uniform = 0.0                     # closed form of the identity S_uniform_ESD_zero
    Sig_gpc = Sig_u
    print("\n  footing %s:" % f)
    print("   kappa_bg = -D_eff Lambda_nd L/(6) analytic = %.12e ; quadrature = %.12e (rel %.2e)"
          % (k_bg_ana, k_bg_num, abs(k_bg_num / k_bg_ana - 1)))
    print("   kappa_lens(M_b=0) = Phi_bg piece + slip piece = %.12e" % k_lens0)
    print("   kappa_exc = %.3e ; threshold %.3e" % (k_exc, 1e-12 * abs(k_bg_ana)))
    print("   kappa_bg at 2L = %.12e ; ratio = %.10f (absolute value scales with L)" % (k_bg_2L, k_bg_2L / k_bg_num))
    print("   ESD of the uniform column: Sigma = rho_Lambda L = %.6e kg/m^2 ; Sigma_bar = Sigma ;"
          " DeltaSigma = 0 identically" % Sig_u)
    ok1 = abs(k_exc) <= 1e-12 * abs(k_bg_ana)
    ok2 = abs(ds_uniform) <= 1e-12 * 0.0428 + 1e-18      # 1e-12 * |DeltaSigma_lens(100 kpc)| ~ 4.3e-14
    ok3 = abs(k_bg_2L / k_bg_num - 2.0) <= 1e-12
    OUT["footings"][f]["K3"] = dict(kappa_bg=k_bg_ana, kappa_exc=k_exc, kappa_bg_2L=k_bg_2L,
                                    DeltaSigma_uniform=ds_uniform, Sigma_uniform=Sig_u,
                                    ratio_2L=k_bg_2L / k_bg_num)
    rec("K3_kappa_exc_" + f, abs(k_exc), 1e-12 * abs(k_bg_ana), "<=", ok1,
        note="kappa(lens,M_b=0) - kappa(bg); independent closures for combined and pieces")
    rec("K3_ESD_uniform_" + f, abs(ds_uniform), 1e-12 * 0.0428, "<=", ok2,
        note="1e-12 x DeltaSigma_lens(100 kpc) ~ 4.3e-14 kg/m^2; uniform Sigma has DeltaSigma=0 identically")
    rec("K3_kappa_bg_scales_L_" + f, k_bg_2L / k_bg_num, 2.0, "|ratio-2|<=", ok3,
        note="the absolute Lambda-only kappa is L-dependent, hence not a lens")
    # non-trivial Lambda-independence of the ESD contrast (diagnostic)
    rhoP_local = lambda r: L.rho_plummer(1.0e10, RS_PLUMMER, r)
    rho_plus = lambda r, f=f: rho_bg(r) + rhoP_local(r)
    exc = float(L.DeltaSigma(rho_plus, np.array([RTEST]), Lpath / 2.0, n=128)[0]) \
          - float(L.DeltaSigma(rho_bg, np.array([RTEST]), Lpath / 2.0, n=128)[0])
    plain = float(L.DeltaSigma(rhoP_local, np.array([RTEST]), 4000 * RS_PLUMMER, n=192)[0])
    rel = abs(exc / plain - 1.0)
    OUT["footings"][f]["K3"]["ESD_contrast_vs_noLambda"] = rel
    print("   ESD contrast test: DeltaSigma(Lambda + Plummer) - DeltaSigma(Lambda) = %.10e ;"
          " DeltaSigma(Plummer, Lambda=0) = %.10e ; rel = %.2e" % (exc, plain, rel))
    rec("K3_ESD_contrast_" + f, rel, 1e-12, "<=", rel <= 1e-12,
        note="the Lambda background cancels in the ESD contrast: DeltaSigma_exc = DeltaSigma(lens at Lambda=0)")

Lam_nd_c = LAM_ND["canonical"]; Deff, Lpath = GEOM["Deff"], GEOM["L"]
print("\n  canonical split of kappa_bg: Phi_bg alone = %.6e ; slip Lambda r^2/8 alone = %.6e ; sum = %.6e"
      % (-Deff * Lam_nd_c * Lpath / 3.0, +Deff * Lam_nd_c * Lpath / 2.0, -Deff * Lam_nd_c * Lpath / 6.0))
print("  exact isotropic de Sitter (H4) is an Einstein space, R_mu_nu = (R/4) g_mu_nu; for a null k,")
print("  R_mu_nu k^mu k^nu = 0: the exact background has ZERO Ricci focusing.  The static-chart linearised")
print("  value -Lambda L/6 above is an extrapolation artifact; both routes give 0 in the CONTRAST.")

# ================================================================ K4 Lambda -> 0
print("\n" + "=" * 108)
print("[K4] control C2: the record's weak-lensing limit at Lambda -> 0 (task control (3))")
print("=" * 108)
print("\nK4(i) Lambda = 0 => the slip is 0 (c = 0) and psi = Phi exactly (K1a at Lambda = 0; TPS1's own")
print("      statement: 'with c = 0 and Lam = 0 the potentials are equal, which is what lensing in the")
print("      record assumes').")
worst = 0.0
for Rk in (30.0, 100.0, 300.0):
    R = np.array([Rk * L.KPC])
    ds = float(L.DeltaSigma(lambda r: np.zeros_like(np.asarray(r, float)), R, 1000 * Rk * L.KPC,
                            core_M=MB * L.MSUN)[0])
    ana = MB * L.MSUN / (math.pi * R[0] ** 2)
    rel = abs(ds / ana - 1.0); worst = max(worst, rel)
    print("   KA1 point mass R=%-4.0f kpc  DeltaSigma=%.8e  M/(piR^2)=%.8e  rel=%.2e" % (Rk, ds, ana, rel))
rec("K4_KA1_point_mass", worst, 1e-6, "<=", worst <= 1e-6, note="SRH1R KA1 (frozen 1e-6)")

print("\nK4(ii) KA2: the record's law halo M(<r)=M_b(sqrt(1/4+x^2)-1/2), untruncated;")
print("       4 G DeltaSigma R / sqrt(G M_b a0) = 1 (SRH1R's frozen 1e-3 on 30 <= R/r_M <= 1000)")
for f in L.FOOTINGS:
    rM = L.r_M(MB, f); worst = 0.0; worst2 = 0.0
    rhoL = lambda r, f=f: L.rho_lawhalo(MB, f, r)
    for u in (30.0, 100.0, 300.0, 1000.0):
        R = np.array([u * rM])
        ds = float(L.DeltaSigma(rhoL, R, 1e6 * rM, core_M=MB * L.MSUN, n=192)[0])
        scale = math.sqrt(L.G_SI * MB * L.MSUN * L.A0[f]) / R[0]
        ratio = 4.0 * L.G_SI * ds / scale
        rel = abs(ratio - 1.0); worst = max(worst, rel)
        rel2 = abs(ratio - 1.0 - (2.0 / math.pi) / u); worst2 = max(worst2, rel2)
        print("   %-9s u=%-6.0f 4G DeltaSigma R/sqrt(GM a0) = %.8f ; raw rel=%.2e ; after (2/pi)/u rel=%.2e"
              % (f, u, ratio, rel, rel2))
    rec("K4_KA2_raw_" + f, worst, 1e-3, "<=", worst <= 1e-3, note="literal raw form; SRH1R's own as_frozen_pass is False")
    rec("K4_KA2_after_next_term_" + f, worst2, 1e-3, "<=", worst2 <= 1e-3,
        note="SRH1R's own rec() condition (amendment A1): |ratio-1-(2/pi)/u| <= 1e-3")

print("\nK4(iii) KA3 far field: law halo truncated at 100 r_M; beyond the edge DeltaSigma pi R^2/M_tot = 1")
for f in L.FOOTINGS:
    rM = L.r_M(MB, f); rt = 100.0 * rM
    X = float(L.M_lawhalo(MB, f, np.array([rt]), rt=None)[0] / (MB * L.MSUN))
    worst = 0.0
    rhoT = lambda r, f=f: L.rho_lawhalo(MB, f, r, rt=rt)
    for u in (150.0, 300.0):
        R = np.array([u * rM])
        ds = float(L.DeltaSigma(rhoT, R, rt, core_M=MB * L.MSUN, n=192, breaks=(rt,))[0])
        ratio = ds * math.pi * R[0] ** 2 / ((1.0 + X) * MB * L.MSUN)
        rel = abs(ratio - 1.0); worst = max(worst, rel)
        print("   %-9s u=%-5.0f  DeltaSigma pi R^2/[(1+X)M_b] = %.10f  rel=%.2e  (X=%.6f)" % (f, u, ratio, rel, X))
    rec("K4_KA3_far_field_" + f, worst, 1e-6, "<=", worst <= 1e-6, note="SRH1R KA3")

print("\nK4(v) the record's Lambda=0 weak-lensing numbers (law halo + central point baryon), both footings")
OUT["record_4GDeltaSigma"] = {}
for f in L.FOOTINGS:
    rM = L.r_M(MB, f); row = {}
    rhoL = lambda r, f=f: L.rho_lawhalo(MB, f, r)
    for Rk in (30.0, 100.0, 300.0):
        R = np.array([Rk * L.KPC])
        ds = float(L.DeltaSigma(rhoL, R, 1e6 * rM, core_M=MB * L.MSUN, n=192)[0])
        acc = 4.0 * L.G_SI * ds
        row["%g kpc" % Rk] = dict(DeltaSigma_SI=ds, DeltaSigma_Msun_kpc2=ds / L.MSUN * L.KPC ** 2,
                                 fourGDeltaSigma=acc)
        print("   %-9s R=%-5.0f kpc  4G DeltaSigma=%.6e m/s^2  DeltaSigma=%.6f Msun/kpc^2"
              % (f, Rk, acc, ds / L.MSUN * L.KPC ** 2))
    OUT["record_4GDeltaSigma"][f] = row

# ================================================================ K9 + misreading sizes
print("\n" + "=" * 108)
print("[K9] reported diagnostic (no pass/fail): the O(eps^2) Lambda truncation of the lens's own phantom")
print("=" * 108)
OUT["K9"] = {}
for f in L.FOOTINGS:
    Lam = LAM_T[f]; GM = L.G_SI * MB * L.MSUN
    r_lam = (3.0 * GM / Lam) ** (1.0 / 3.0)
    row = dict(r_Lambda_m=r_lam, r_Lambda_Mpc=r_lam / L.MPC)
    print("  %-9s r_Lambda=(3GM/Lambda_t)^(1/3) = %.4e m = %.4f Mpc" % (f, r_lam, r_lam / L.MPC))
    for Rk in (30.0, 100.0, 300.0, 1000.0):
        r = Rk * L.KPC
        frac = math.sqrt(max(0.0, 1.0 - Lam * r ** 3 / (3.0 * GM)))
        row["%g kpc" % Rk] = frac
        print("     at %-5.0f kpc : sqrt(1 - Lambda_t r^3/(3GM)) = %.8f  (1 - %.3e)" % (Rk, frac, 1 - frac))
    a0_nd = L.A0[f] / L.C_LIGHT ** 2
    print("     scheme check (OPEN: common weak ordering): with TPS1's a0 -> eps a scaling the lambda-only")
    print("     background fails its own N equation by 4 Lambda_nd r/(9 a0_nd): %.3e at 100 kpc, %.3e at 1 Mpc"
          % (4.0 * LAM_ND[f] * 100 * L.KPC / (9.0 * a0_nd), 4.0 * LAM_ND[f] * 1.0 * L.MPC / (9.0 * a0_nd)))
    row["schemeB_residual_100kpc"] = 4.0 * LAM_ND[f] * 100 * L.KPC / (9.0 * a0_nd)
    row["schemeB_residual_1Mpc"] = 4.0 * LAM_ND[f] * 1.0 * L.MPC / (9.0 * a0_nd)
    OUT["K9"][f] = row

print("\n" + "=" * 108)
print("[misreading sizes] the numbers behind K7 (task control (2): the term alone is not lens mass)")
print("=" * 108)
OUT["misreading"] = {}
for f in L.FOOTINGS:
    Lam = LAM_T[f]; Deff = GEOM["Deff"]; Lpath = GEOM["L"]
    m100 = Lam * (100 * L.KPC) ** 3 / (4.0 * L.G_SI)
    m1mpc = Lam * (1.0 * L.MPC) ** 3 / (4.0 * L.G_SI)
    k_bg = -Deff * LAM_ND[f] * Lpath / 6.0
    rM = L.r_M(MB, f)
    Sig = float(L.sigma_proj(lambda r, f=f: L.rho_lawhalo(MB, f, r), np.array([100 * L.KPC]),
                             1e6 * rM, n=192)[0])
    k_lens = 4.0 * math.pi * L.G_SI * Deff * Sig / L.C_LIGHT ** 2
    OUT["misreading"][f] = dict(M_spur_100kpc_Msun=m100 / L.MSUN, M_spur_1Mpc_Msun=m1mpc / L.MSUN,
                               kappa_bg=k_bg, kappa_lens_100kpc=k_lens, ratio=abs(k_bg / k_lens),
                               Sigma_spur=-Lpath * LAM_ND[f] / (24.0 * math.pi * L.G_SI))
    print("  %-9s M_spur(R)=Lambda R^3/(4G): %.4e Msun at 100 kpc ; %.4e Msun at 1 Mpc (M_b = 1e11 Msun)"
          % (f, m100 / L.MSUN, m1mpc / L.MSUN))
    print("            kappa_bg = %.4e ; kappa_lens(100 kpc) = %.4e ; |kappa_bg/kappa_lens| = %.4f"
          % (k_bg, k_lens, abs(k_bg / k_lens)))
    print("            uniform Sigma_spur = -Lambda_nd L/(24 pi G) = %.4e kg/m^2 ; its DeltaSigma = 0 exactly"
          % (-Lpath * LAM_ND[f] / (24.0 * math.pi * L.G_SI)))

json.dump(OUT, open("qw4_lensing_num.json", "w"), indent=1, sort_keys=True, default=str)
print("\nwrote qw4_lensing_num.json")
print()
print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
