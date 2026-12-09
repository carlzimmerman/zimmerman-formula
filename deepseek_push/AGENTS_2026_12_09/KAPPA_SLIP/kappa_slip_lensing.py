#!/usr/bin/env python3
"""
KAPPA_SLIP / script 3 -- the three constraints the capstone names, with numbers.

Lane: KAPPA_SLIP.  Adopts nothing, changes no gate word.  No network.
Data: the committed KiDS-1000 isolated-lensing RAR of Brouwer et al. 2021
(real_research/data/lensing_rar/brouwer2021_rar/, 15 points + full covariance),
read with the SAME loader MGMI1 uses (closure_2026_12_07/MGMI1_mixed_gravity_inertia).
Control KL: the loader reproduces MGMI1's committed eta=0.01 -> dchi2 (+8.84 / +7.44).

THE SLIP MODEL.  A single-metric theory with a first-order spatial trace in the
cold sector gives (script 1)  Sigma = Phi-Psi = eps Psi,  hence
    gamma = Psi/Phi = 1/(1+eps),  kappa = 1/(1+eps) = gamma,
    F = M_lens/M_dyn = (1+gamma)/2 = (2+eps)/(2(1+eps)).
So a constant lensing amplitude F is exactly what the channel-count slip predicts.
The KiDS points then measure F directly, and through it kappa.

THE CHECKS.
  GW170817 : c_T = c in a single-metric theory (v3s record: "tensor speed c",
             X15 "The tensor speed is exactly c"); bound |c_T/c-1| <~ 1e-15.
             -> GW170817 does NOT kill the cold-stress route; it kills only the
             disformal / second-metric variant (a distinct null cone).
  alpha_1  : a perturbation-only polarization is alpha_1-safe (the framework's
             screened residual 3.6e-10, X15); a background-valued spatial vector is
             alpha_1 = -2(K_B+2) = O(1) vs |alpha_1| < 1e-4 (>=1e4 x).
  lensing  : this script.  F=1 is the framework's gamma=1 prediction; F=3/4 is
             the equal-channel kappa=1/2 prediction.

Run: python3 deepseek_push/AGENTS_2026_12_09/KAPPA_SLIP/kappa_slip_lensing.py
"""
import json
import math
import os
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
OUT = {}
print("=" * 92)
print("KAPPA_SLIP 3 -- GW170817, alpha_1, and the lensing RAR")
print("=" * 92)

# ---------------------------------------------------------------- the data
B = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
PC_PER_M = 3.086e16
G_PC = 4.52e-30
CONV = 4 * G_PC * PC_PER_M
d = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#")
gbar, gobs = d[:, 0], CONV * d[:, 1] / d[:, 4]
n = len(gbar)
dc = np.genfromtxt(os.path.join(B, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
CR = (dc[:, 4] / dc[:, 6]).reshape(n, n) * CONV * CONV
rail = gbar >= 1e-13
full = gbar > 0
print(f"  KiDS-1000 isolated-lensing RAR: {n} points, g_bar {gbar.min():.3e}..{gbar.max():.3e} m/s^2")
print(f"  rail (g_bar >= 1e-13): {rail.sum()} points;  full: {full.sum()} points")
OUT["n_points"] = int(n)
OUT["gbar_min"] = float(gbar.min())
OUT["gbar_max"] = float(gbar.max())

def nu(y):
    y = np.asarray(y, float)
    return 0.5 + np.sqrt(0.25 + 1.0/np.maximum(y, 1e-300))

def chi2(gp, mask):
    dv = (gobs - gp)[mask]
    return float(dv @ np.linalg.solve(CR[np.ix_(mask, mask)], dv))

# ---------------------------------------------------------------- control KL
print("\nCONTROL KL (reproduce MGMI1's committed eta=0.01 rail number)")
kl = {}
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    base = chi2(nu(gbar/a0)*gbar, rail)
    g01 = nu(gbar/a0)**0.99 * gbar
    kl[foot] = dict(base=base, eta01=chi2(g01, rail), dchi2=chi2(g01, rail)-base)
    print(f"  {foot:10s}: rail chi2(F=1) {base:8.3f}   eta=0.01 {chi2(g01,rail):8.3f}   dchi2 {kl[foot]['dchi2']:+7.3f}")
print("  committed MGMI1: +8.840 (canonical) / +7.443 (alt)")
ok_kl = abs(kl["canonical"]["dchi2"]-8.840) < 0.01 and abs(kl["alt"]["dchi2"]-7.443) < 0.01
print(f"  KL {'PASS' if ok_kl else 'FAIL'}")
OUT["KL"] = kl
assert ok_kl

# ---------------------------------------------------------------- the F scan
print("\nTHE LENSING AMPLITUDE F = M_lens/M_dyn  (constant, as the slip predicts)")
res = {}
for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    m = nu(gbar/a0)*gbar
    Ci = np.linalg.inv(CR[np.ix_(full, full)])
    yv, mv = gobs[full], m[full]
    Fstar = float(mv @ Ci @ yv)/float(mv @ Ci @ mv)
    F = mv @ Ci @ mv
    sF = 1.0/math.sqrt(float(F))
    def c2(f):
        r = yv - f*mv
        return float(r @ Ci @ r)
    cmin = c2(Fstar)
    c1 = c2(1.0)
    c075 = c2(0.75)
    # chi2_red (best fit) sets an honest error scale
    chi2red = cmin/(len(yv)-1)
    sscale = math.sqrt(max(1.0, chi2red))
    print(f"\n  {foot} (a0 = {a0:.4e}):")
    print(f"    nominal best-fit F* = {Fstar:.4f} +- {sF:.4f}   chi2_min = {cmin:.2f} / {len(yv)-1} = {chi2red:.2f}")
    print(f"    F = 1.00 (gamma=1, framework)     chi2 = {c1:8.2f}   dchi2(vs F*) = {c1-cmin:8.2f}")
    print(f"    F = 0.75 (gamma=1/2, kappa=1/2)   chi2 = {c075:8.2f}   dchi2(vs F*) = {c075-cmin:8.2f}")
    print(f"    cost of the kappa=1/2 slip relative to the framework's gamma=1: dchi2 = {c075-c1:8.2f}")
    print(f"    (F*-0.75)/sF = {(Fstar-0.75)/sF:.1f} sigma ; with errors scaled by sqrt(chi2_red) = {sscale:.2f}: {(Fstar-0.75)/(sF*sscale):.1f} sigma")
    print(f"    chi2(F=1) - chi2(F*) = {c1-cmin:.2f}  (the framework's OWN lensing-amplitude anomaly, row 25)")
    eps_of = lambda f: 2*(1-f)/(2*f-1)
    print(f"    F* -> eps = {eps_of(Fstar):+.4f} -> kappa = 2F*-1 = {2*Fstar-1:+.4f}  (unphysical side: the data push eps < 0)")
    # Delta chi2 = 4 and 9 surfaces, low side
    def solve_level(lev):
        lo, hi = 0.50, Fstar
        for _ in range(80):
            mid = 0.5*(lo+hi)
            if c2(mid)-cmin > lev: lo = mid
            else: hi = mid
        return hi
    F4, F9 = solve_level(4.0), solve_level(9.0)
    print(f"    F lower bound: Delta chi2=4 -> F = {F4:.4f} (kappa = {2*F4-1:.4f}); Delta chi2=9 -> F = {F9:.4f} (kappa = {2*F9-1:.4f})")
    res[foot] = dict(Fstar=Fstar, sF=sF, chi2red=chi2red, sscale=sscale,
                     chi2_F1=c1, chi2_F075=c075, cmin=cmin,
                     dchi2_F075_vs_Fstar=c075-cmin, dchi2_F075_vs_F1=c075-c1,
                     sigma_nominal=(Fstar-0.75)/sF, sigma_scaled=(Fstar-0.75)/(sF*sscale),
                     F_bnd4=F4, F_bnd9=F9, kappa_bnd4=2*F4-1, kappa_bnd9=2*F9-1,
                     eps_best=eps_of(Fstar), kappa_best=2*Fstar-1)
OUT["F_scan"] = res

# ---------------------------------------------------------------- eps -> kappa table
print("\nTHE SLIP -> KAPPA MAP, and what the lensing RAR does to it")
print("   eps     kappa=gamma    F        a0_lens/a0_dyn   dchi2 vs F* (canonical / alt)")
tab = []
for eps in (0.0, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50, 1.00):
    F0 = (2+eps)/(2*(1+eps))
    k = 1/(1+eps)
    row = dict(eps=eps, kappa=k, F=F0, a0_ratio=F0*F0)
    line = f"   {eps:5.2f}   {k:10.4f}   {F0:.4f}   {F0*F0:14.4f}"
    for foot, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
        m = nu(gbar/a0)*gbar
        Ci = np.linalg.inv(CR[np.ix_(full, full)])
        yv, mv = gobs[full], m[full]
        Fstar = float(mv @ Ci @ yv)/float(mv @ Ci @ mv)
        c = lambda f: float((yv-f*mv) @ Ci @ (yv-f*mv))
        row[f"dchi2_{foot}"] = c(F0)-c(Fstar)
        line += f"   {row[f'dchi2_{foot}']:10.2f}"
    tab.append(row)
    print(line)
OUT["eps_table"] = tab

# ---------------------------------------------------------------- the other two
print("\nGW170817")
print("  v3s: the tensor speed is exactly c (V3_FULL_PICTURE.md 'tensor speed c';")
print("  X15 'The tensor speed is exactly c'); the bound from the 1.7 s arrival over")
print("  ~40 Mpc is |c_T/c - 1| <~ 1e-15.  A cold-sector stress in ONE metric does")
print("  not change the graviton's null cone -> GW170817 PASSES.")
print("  The route it kills is the DISFORMAL/second-metric one (a distinct null cone),")
print("  which the crack does not need.")
OUT["GW170817"] = dict(bound=1e-15, v3s_cT_over_c=1.0, verdict="PASSES (single metric)")

print("\nalpha_1")
print("  perturbation-only polarization: alpha_1 = 0 at the background level;")
print("    the framework's screened residual is <= 3.6e-10 (X15), inside |alpha_1|<1e-4")
print("  background-valued spatial vector: alpha_1 = -2(K_B+2) = O(1), i.e. >= 1e4 x")
print("    the bound -> the O(1)-stress vector route DIES on alpha_1.")
OUT["alpha1"] = dict(bound=1e-4, khronon_residual=3.6e-10,
                     vector_route="O(1) -> >=1e4 x bound",
                     verdict="perturbation-only PASSES; background vector FAILS")

print("""
VERDICT OF THE THREE CHECKS
  GW170817 : passes.  A cold-sector stress in one metric is GW-safe by construction.
  alpha_1  : passes for the framework's perturbation-only polarization; kills the
             background-vector realisation of an O(1) first-order stress.
  lensing  : kills the O(1)-engagement route.  The exact chain
                 kappa = gamma = 2F - 1
             ties the channel-count kappa to the lensing amplitude F.  The equal
             channel case kappa = 1/2 -> F = 3/4, excluded at the numbers above;
             the data also sit on the OPPOSITE side (F* > 1), so the kappa=1/2
             slip moves the prediction away from the data twice over.""")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "kappa_slip_lensing.json"), "w") as f:
    json.dump(OUT, f, indent=1, default=str)
print("\nKAPPA_SLIP 3 COMPLETE.")
