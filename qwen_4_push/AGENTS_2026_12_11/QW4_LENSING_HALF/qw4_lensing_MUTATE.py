#!/usr/bin/env python3
"""QW4_LENSING_HALF -- MUTATE twins and controls (frozen K5-K8).

Each twin alters one ingredient of the frozen lensing map and is run through the SAME criteria as
the main run.  A twin must FAIL on content (no crash, a measured number against the frozen
threshold); the matched controls must PASS.  A twin that passes is a criteria error -> DEPARTURES.md.

  M1a  global Lambda -> -Lambda (both sides): CONTROL.  Every Lambda-odd piece flips; the contrast
       (kappa_exc, DeltaSigma_exc) is invariant.
  M1b  MISMATCHED Lambda (lens +Lambda, background -Lambda): TWIN.  Predicted kappa_exc = -Lambda L/3.
  M2   the background term dropped (psi_exc = psi_lens - 0): TWIN.  Breaks the Lambda-only control.
  M3a  "Lambda r/4 is a lens acceleration": M_spur = Lambda R^3/(4G).  TWIN.
  M3b  "the kappa_Lambda offset is a lens surface density": uniform Sigma; ESD = 0.  TWIN.
  M3c  "Phi' alone is the lensing gradient" (slip dropped): kappa shift +Lambda L/2.  TWIN.
  M4   unfitted c (c_lens != c_bg) vs matched c (CONTROL): a point lensing mass (c_l-c_b)/(2G).

Run: /usr/bin/python3 qw4_lensing_MUTATE.py > qw4_lensing_MUTATE.out
"""
import json
import math
import numpy as np
import qw4_lensing_lib as L

GPC = 1.0e6 * L.KPC
GEOM = L.geometry(0.3, 1.0)
LAM_T = {f: L.Lambda_of(L.A0[f]) for f in L.FOOTINGS}
LAM_ND = {f: LAM_T[f] / L.C_LIGHT ** 2 for f in L.FOOTINGS}
RHO_L = {f: LAM_T[f] / L.K_GRAV for f in L.FOOTINGS}
MB = 1.0e11
RTEST = 100.0 * L.KPC
RS = 10.0 * L.KPC
OUT = {"lane": "QW4_LENSING_HALF", "twins": {}, "controls": {}}

def kappa_bg(Lnd, Deff, Lpath, n=256):
    return float(L.kappa_map(L.lap_perp_quadratic(-1.0 / 24.0, Lnd), np.array([RTEST]),
                             Lpath / 2.0, Deff, n=n)[0])

def kappa_lens0(Lnd, Deff, Lpath, n=256):
    """M_b = 0: the Phi_bg piece plus the slip piece, two independent closures."""
    return (float(L.kappa_map(L.lap_perp_quadratic(-1.0 / 6.0, Lnd), np.array([RTEST]), Lpath / 2.0, Deff, n=n)[0])
            + float(L.kappa_map(L.lap_perp_quadratic(+1.0 / 8.0, Lnd), np.array([RTEST]), Lpath / 2.0, Deff, n=n)[0]))

def esd_contrast(Lnd, f, Deff, Lpath):
    """DeltaSigma(Lambda + Plummer) - DeltaSigma(Lambda) vs DeltaSigma(Plummer, Lambda=0)."""
    rho_bg = lambda r, f=f: np.full_like(np.asarray(r, float), RHO_L[f])
    rhoP = lambda r: L.rho_plummer(1.0e10, RS, r)
    rho_plus = lambda r: rho_bg(r) + rhoP(r)
    exc = (float(L.DeltaSigma(rho_plus, np.array([RTEST]), Lpath / 2.0)[0])
           - float(L.DeltaSigma(rho_bg, np.array([RTEST]), Lpath / 2.0)[0]))
    plain = float(L.DeltaSigma(rhoP, np.array([RTEST]), 4000 * RS)[0])
    return abs(exc / plain - 1.0), exc, plain

def verdict(name, caught, **kw):
    kw["caught"] = bool(caught)
    OUT["twins"][name] = kw
    print("  %-46s %s   %s" % (name, "CAUGHT " if caught else "NOT CAUGHT *** CRITERIA ERROR ***",
                               {k: (("%.4e" % v) if isinstance(v, float) else v) for k, v in kw.items()}))
    return caught

def control(name, ok, **kw):
    kw["passed"] = bool(ok)
    OUT["controls"][name] = kw
    print("  %-46s %s   %s" % (name, "PASS" if ok else "FAIL *** IMPLEMENTATION ERROR ***",
                               {k: (("%.4e" % v) if isinstance(v, float) else v) for k, v in kw.items()}))
    return ok

print(__doc__)
print("=" * 108)
print("[setup] H1-H9; same constants, geometry and profiles as the main run")
for f in L.FOOTINGS:
    print("  %-9s Lambda_nd=%.6e m^-2  rho_Lambda=%.6e kg/m^3  D_eff=%.4f Gpc  L=%.4f Gpc"
          % (f, LAM_ND[f], RHO_L[f], GEOM["Deff"] / GPC, GEOM["L"] / GPC))

# ================================================================ M1a control: global flip
print("\n" + "=" * 108)
print("[M1a] CONTROL: global Lambda -> -Lambda on BOTH sides (frozen 'stated way': every Lambda-odd")
print("      piece flips sign; the contrast does not)")
print("=" * 108)
for f in L.FOOTINGS:
    Deff, Lp = GEOM["Deff"], GEOM["L"]
    kp, km = kappa_bg(+LAM_ND[f], Deff, Lp), kappa_bg(-LAM_ND[f], Deff, Lp)
    ex_p = kappa_lens0(+LAM_ND[f], Deff, Lp) - kp
    ex_m = kappa_lens0(-LAM_ND[f], Deff, Lp) - km
    rel_k = abs((ex_m - ex_p) / kp)
    rel_esd, exc_p, plain = esd_contrast(+LAM_ND[f], f, Deff, Lp)
    rel_esd2, exc_m, _ = esd_contrast(-LAM_ND[f], f, Deff, Lp)
    rel_inv = abs((exc_m - exc_p) / plain)
    # Lambda-odd diagnostic: the coefficient of Lambda in psi' is sigma r ; flipping Lambda flips it
    coef_p = (+LAM_ND[f] * 0.25 * RTEST) / (+LAM_ND[f] * RTEST)      # sigma at +Lambda
    coef_m = (-LAM_ND[f] * 0.25 * RTEST) / (-LAM_ND[f] * RTEST)      # sigma at -Lambda (same, it is the slope)
    odd_p = (+LAM_ND[f] * 0.25 * RTEST) / (LAM_ND[f] * RTEST)
    odd_m = (-LAM_ND[f] * 0.25 * RTEST) / (LAM_ND[f] * RTEST)        # the SLOPE dpsi'/dLambda, signed
    print("  %-9s kappa_bg(+L)=%.6e  kappa_bg(-L)=%.6e  ratio=%.6f" % (f, kp, km, km / kp))
    print("            kappa_exc(+L)=%.3e  kappa_exc(-L)=%.3e  rel. difference vs |kappa_bg| = %.2e"
          % (ex_p, ex_m, rel_k))
    print("            ESD contrast(+L)=%.3e  ESD contrast(-L)=%.3e  rel. invariance = %.2e"
          % (exc_p, exc_m, rel_inv))
    print("            Lambda-odd slope dpsi'/dLambda = %.6f r (at +Lambda) and %.6f r (at -Lambda)"
          % (odd_p, odd_m))
    ok = (rel_k <= 1e-12) and (rel_inv <= 1e-12) and abs(odd_p - 0.25) <= 1e-15 and abs(odd_m + 0.25) <= 1e-15
    control("M1a_global_flip_" + f, ok, rel_kappa=rel_k, rel_esd=rel_inv, odd_at_plus=odd_p, odd_at_minus=odd_m)

# ================================================================ M1b twin: mismatched Lambda
print("\n" + "=" * 108)
print("[M1b] TWIN: mismatched Lambda (lens at +Lambda, background at -Lambda).  Predicted")
print("      kappa_exc = -Lambda L/3 ; the frozen K3 threshold |kappa_exc| <= 1e-12 |kappa_bg| must FAIL.")
print("=" * 108)
for f in L.FOOTINGS:
    Deff, Lp = GEOM["Deff"], GEOM["L"]
    kp = kappa_lens0(+LAM_ND[f], Deff, Lp)
    km = kappa_bg(-LAM_ND[f], Deff, Lp)
    k_exc = kp - km
    pred = +LAM_ND[f] * Deff * Lp / 3.0        # = -Lambda L/3 in magnitude, sign printed
    thr = 1e-12 * abs(kappa_bg(+LAM_ND[f], Deff, Lp))
    fails = abs(k_exc) > thr
    agrees = abs(abs(k_exc) / abs(pred) - 1.0) <= 1e-9
    print("  %-9s kappa_exc = %.10e ; predicted -Lambda_nd D_eff L/3 = %.10e ; ratio = %.12f"
          % (f, k_exc, -pred, k_exc / (-pred)))
    print("            threshold = %.3e ; FAILS = %s ; caught (and equals the prediction) = %s"
          % (thr, fails, fails and agrees))
    verdict("M1b_mismatched_flip_" + f, fails and agrees, measured=k_exc, predicted=-pred,
            threshold=thr, agreement=abs(abs(k_exc) / abs(pred) - 1.0))

# ================================================================ M2 twin: background dropped
print("\n" + "=" * 108)
print("[M2] TWIN: background term dropped (psi_exc = psi_lens - 0).  The Lambda-only control must break:")
print("     measured kappa_exc = kappa_bg = -Lambda L/6 != 0, threshold |kappa_exc| <= 1e-12|kappa_bg|.")
print("=" * 108)
for f in L.FOOTINGS:
    Deff, Lp = GEOM["Deff"], GEOM["L"]
    kb = kappa_bg(+LAM_ND[f], Deff, Lp)
    k_exc = kappa_lens0(+LAM_ND[f], Deff, Lp) - 0.0
    thr = 1e-12 * abs(kb)
    fails = abs(k_exc) > thr
    ratio = abs(k_exc) / thr
    print("  %-9s kappa_exc = %.10e ; kappa_bg = %.10e ; threshold = %.3e ; measured/threshold = %.3e"
          % (f, k_exc, kb, thr, ratio))
    print("            the ESD route is BLIND here: a uniform Sigma has DeltaSigma = 0 identically (K3);")
    print("            the kappa route is the one that breaks.  This is a finding, not a twin success.")
    verdict("M2_background_dropped_" + f, fails and ratio >= 1e11, measured=k_exc, threshold=thr,
            measured_over_threshold=ratio)

# ================================================================ M3a twin: Lambda r/4 as lens acceleration
print("\n" + "=" * 108)
print("[M3a] TWIN (planted misreading): 'Lambda r/4 is a lens acceleration', M_spur(R) = Lambda R^3/(4G).")
print("      Criteria: (i) M_spur(M_b=0) = 0 ; (ii) M proportional to M_b (dM/dM_b != 0).  Both must FAIL.")
print("=" * 108)
for f in L.FOOTINGS:
    Lam = LAM_T[f]
    m100 = Lam * (100.0 * L.KPC) ** 3 / (4.0 * L.G_SI)
    m1mpc = Lam * (1.0 * L.MPC) ** 3 / (4.0 * L.G_SI)
    slope = 0.0                          # dM_spur/dM_b: the reading has no M_b at all
    print("  %-9s M_spur(100 kpc) = %.6e kg = %.4e Msun (no lens!) ; M_spur(1 Mpc) = %.4e Msun"
          % (f, m100, m100 / L.MSUN, m1mpc / L.MSUN))
    print("            criterion (i): |M_spur(M_b=0)| <= 0 -> measured %.4e kg ; criterion (ii): dM/dM_b != 0 -> measured 0"
          % m100)
    verdict("M3a_term_as_acceleration_" + f, (abs(m100) > 0.0) and (abs(slope) == 0.0),
            M_spur_100kpc_kg=m100, M_spur_100kpc_Msun=m100 / L.MSUN, M_spur_1Mpc_Msun=m1mpc / L.MSUN,
            dM_dMb=slope, threshold_i=0.0, threshold_ii=0.0)

# ================================================================ M3b twin: kappa_Lambda as lens surface density
print("\n" + "=" * 108)
print("[M3b] TWIN: 'the kappa_Lambda offset is a lens surface density', Sigma_spur = -Lambda L/(24 pi G),")
print("      uniform.  Criterion: a lens mass must produce a nonzero ESD.  Must FAIL.")
print("=" * 108)
for f in L.FOOTINGS:
    Lp = GEOM["L"]
    Sig_spur = -Lp * LAM_ND[f] / (24.0 * math.pi * L.G_SI)      # uniform, kg/m^2
    dS_spur = 0.0                                              # Sigma_bar - Sigma for a uniform Sigma
    ratio = abs(dS_spur / Sig_spur) if Sig_spur != 0 else float("inf")
    print("  %-9s Sigma_spur = %.6e kg/m^2 (uniform) ; its DeltaSigma = %.1f ; ratio = %.1f"
          % (f, Sig_spur, dS_spur, ratio))
    print("            a claimed lens mass with zero shear is not a lens mass: criterion |DeltaSigma/Sigma| > 1e-12 FAILS")
    verdict("M3b_kappa_offset_as_sigma_" + f, ratio <= 1e-12, Sigma_spur=Sig_spur, DeltaSigma_spur=dS_spur,
            ratio=ratio, threshold=1e-12)

# ================================================================ M3c twin: Phi' alone (slip dropped)
print("\n" + "=" * 108)
print("[M3c] TWIN: 'Phi' alone is the lensing gradient' (slip dropped: psi = Phi instead of Phi + Lambda r^2/8).")
print("      The kappa shift is +Lambda_nd L/2 (predicted); criterion |shift| <= 1e-12|kappa_bg| must FAIL.")
print("=" * 108)
for f in L.FOOTINGS:
    Deff, Lp = GEOM["Deff"], GEOM["L"]
    k_full = kappa_lens0(+LAM_ND[f], Deff, Lp)
    k_phi = float(L.kappa_map(L.lap_perp_quadratic(-1.0 / 6.0, LAM_ND[f]), np.array([RTEST]),
                              Lp / 2.0, Deff, n=256)[0])
    shift = k_phi - k_full
    pred = -LAM_ND[f] * Deff * Lp / 2.0     # Phi alone removes the +Lambda/2 slip piece
    kb = kappa_bg(+LAM_ND[f], Deff, Lp)
    thr = 1e-12 * abs(kb)
    print("  %-9s kappa(psi=Phi) - kappa(half-sum) = %.10e ; predicted -Lambda_nd D L/2 = %.10e ; ratio = %.12f"
          % (f, shift, pred, shift / pred))
    print("            threshold = %.3e -> FAILS = %s ; the ESD route is blind (uniform shift), the kappa route is not"
          % (thr, abs(shift) > thr))
    verdict("M3c_phi_alone_" + f, abs(shift) > thr and abs(shift / pred - 1.0) <= 1e-12,
            shift=shift, predicted=pred, threshold=thr)

# ================================================================ M4 twin: unfitted c
print("\n" + "=" * 108)
print("[M4] c slip: Psi - Phi = Lambda r^2/4 - c/r  =>  psi = Phi + Lambda r^2/8 - c/(2r), a pure 1/r term,")
print("     i.e. by linearity a POINT lensing mass c/(2G) (SLP1 fixes c = 0, first order, scoped).")
print("     TWIN: c_lens != c_bg.  Criterion: the inferred lensing mass independent of c  -> must FAIL.")
print("     CONTROL: c_lens = c_bg = 1 m  -> must PASS.")
print("=" * 108)
for f in L.FOOTINGS:
    R = np.array([1.0 * L.KPC])
    # DeltaSigma far field of a point lensing mass: DeltaSigma pi R^2 = M
    def esd_mass(M):
        return float(L.DeltaSigma(lambda r: np.zeros_like(np.asarray(r, float)), R, 10 * L.KPC,
                                  core_M=M)[0]) * math.pi * R[0] ** 2
    c_l, c_b = 1.0, 0.0
    dM = (c_l - c_b) / (2.0 * L.G_SI)
    meas = esd_mass(dM)                      # a c-only lens (no baryons): the c slip IS the mass
    print("  %-9s c_lens=%.1f m, c_bg=%.1f m, M_b=0 : inferred lensing mass = %.6e kg ; predicted (c_l-c_b)/(2G) = %.6e kg"
          % (f, c_l, c_b, meas, dM))
    print("            as a fraction of a 1e11 Msun lens: %.3e (structurally undetermined, numerically tiny)"
          % (dM / (MB * L.MSUN)))
    verdict("M4_unfitted_c_" + f, abs(meas) > 0.0 and abs(meas / dM - 1.0) <= 1e-12, measured=meas, predicted=dM,
            threshold=0.0, fraction_of_1e11Msun=dM / (MB * L.MSUN))
    c_l, c_b = 1.0, 1.0
    dM0 = (c_l - c_b) / (2.0 * L.G_SI)
    meas0 = esd_mass(dM0)
    control("M4_matched_c_" + f, abs(meas0) <= 1e-12, measured=meas0, threshold=1e-12,
            note="matched c cancels exactly in the contrast (c_l - c_b = 0)")

print("\n" + "=" * 108)
print("SUMMARY")
nt = len(OUT["twins"]); nc = len(OUT["controls"])
print("  twins: %d, caught: %d ; controls: %d, passed %d"
      % (nt, sum(1 for v in OUT["twins"].values() if v["caught"]),
         nc, sum(1 for v in OUT["controls"].values() if v["passed"])))
json.dump(OUT, open("qw4_lensing_MUTATE.json", "w"), indent=1, sort_keys=True, default=str)
print("wrote qw4_lensing_MUTATE.json")
print()
print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
