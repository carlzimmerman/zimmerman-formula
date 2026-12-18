#!/usr/bin/env python3
"""CL4 — environmental response of a0 inside the Thermal-Vector Completion.

Every number used in CL4_clock_derivation_swing.md is produced here.
Structure:
  S1  the two anchors (a0, a_T, a0/a_T, kappa) and the exact TVP chain
  S2  the state-parameter table: d ln a0 / d(parameter) for every parameter of the
      de Sitter Gibbs state (d, sigma, mass, coth, coherent mean mu, anisotropy)
  S3  the physical channels: Tolman, SdS horizon mass, local density, cosmic matter,
      formation-epoch H, finite-sample N, matter temperature
  S4  ceilings: the largest |Delta log10 a0| any Gibbs-state variable can produce
  S5  the clock test: kappa and its multiples against the two measured slopes
  S6  two-sidedness of the observed anomaly
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma as Gamma, hyp1f1

c = 2.99792458e8
G = 6.67430e-11
hbar = 1.054571817e-34
kB = 1.380649e-23
Msun = 1.98892e30
Mpc = 3.0856775814913673e22
H0 = 67400.0 / Mpc                      # s^-1
OM = 0.3153
OL = 0.6847
A0 = 9.360324825027975e-11              # canonical footing (record)
A0_ALT = 1.1312035414413022e-10

# ---------------------------------------------------------------- S1 anchors
print("=" * 78)
print("S1  anchors and the exact TVP chain")
print("=" * 78)
rho_L = 3 * H0 ** 2 * OL / (8 * np.pi * G)
H_L = c * np.sqrt(8 * np.pi * G * rho_L / 3) / c * 1.0     # = H0 sqrt(OL)
H_L = H0 * np.sqrt(OL)
T_dS = hbar * H_L / (2 * np.pi * kB)
a_T = c * kB * T_dS / hbar
R3 = np.sqrt(3 * np.pi / 8)
print(f"  rho_Lambda        {rho_L:.6e} kg/m^3   ({rho_L/(Msun/Mpc**3):.4e} Msun/Mpc^3)")
print(f"  H_Lambda          {H_L:.6e} s^-1   (H0*sqrt(OL))")
print(f"  T_dS              {T_dS:.4e} K")
print(f"  a_T = c k_B T/hbar {a_T:.6e} m/s^2")
print(f"  a0 = a_T*sqrt(3pi/8) {a_T*R3:.9e}  (record {A0:.9e}, rel {(a_T*R3-A0)/A0:+.2e})")
print(f"  kappa = a0/(c sqrt(G rho)) = {A0/(c*np.sqrt(G*rho_L)):.6f}")
print(f"  a0/(c H_Lambda)   {A0/(c*H_L):.6f}   sqrt(3/(32pi)) = {np.sqrt(3/(32*np.pi)):.6f}")

# ------------------------------------------------------- S2 state parameters
print()
print("=" * 78)
print("S2  every parameter of the de Sitter Gibbs state and its a0 response")
print("=" * 78)


def m1_shift(s, m0=0.0):
    """E|A| for the isotropic 3-D field with a coherent mean (exact non-central chi_3 form)."""
    return np.sqrt(2) * Gamma(2.0) / Gamma(1.5) * hyp1f1(-0.5, 1.5, -0.5 * m0 * m0)


def m2(s, m0=0.0):
    return np.sqrt(sum(x * x for x in s) + m0 * m0)


def kappa_of(s, m0=0.0):
    """kappa_eff/kappa = (m2/m1) / sqrt(3pi/8)  [isotropic or coherent-mean only; anisotropy: cl4_moments]"""
    return (m2(s, m0) / m1_shift(s, m0)) / R3


s3 = np.array([1.0, 1.0, 1.0])
k0 = kappa_of(s3)
print(f"  reference: isotropic 3D Gaussian -> kappa_eff/kappa = {k0:.12f}")

# (a) number of components d
print("\n  (a) number of components d  [kappa(d)/kappa(3), dlog10 a0]")
for d in range(1, 7):
    m1 = np.sqrt(2) * Gamma((d + 1) / 2) / Gamma(d / 2)      # per-component sigma = 1
    kd = (np.sqrt(d) / m1) / R3
    print(f"     d={d}: kappa_eff/kappa {kd:.6f}  Dlog10 a0 {np.log10(kd):+.6f} dex")
kd = [((np.sqrt(d) / (np.sqrt(2) * Gamma((d + 1) / 2) / Gamma(d / 2))) / R3) for d in (2, 3, 4)]
print(f"     d kappa/dd at d=3: {(kd[2]-kd[0])/2:+.6f}  (K8: -0.0132403; FD from d=2/d=4 endpoints)")

# (b) anisotropy: exact values from cl4_moments.py (mpmath, 40 digits)
print("\n  (b) anisotropy eps (sigma_z=1+eps, sigma_perp=(1+eps)^-1/2) -- from cl4_moments.py:")
for eps, dex in ((-0.90, +0.016762), (-0.50, +0.009590), (0.0, 0.0), (0.10, +0.000419),
                 (0.20, +0.001596), (0.30, +0.003387), (0.50, +0.008192), (1.0, +0.022017),
                 (2.0, +0.041356), (5.0, +0.057713), (20.0, +0.062270), (100.0, +0.062467)):
    print(f"     eps={eps:6.2f}: Dlog10 a0 {dex:+.6f} dex")
print(f"     ceiling: needle (eps->inf) -> d=1 value {np.log10(1.154701):+.6f} dex;"
      f" pancake (eps->-1) -> d=2 value {np.log10(kd[0]):+.6f} dex")

# (c) coherent mean field (non-central chi_3, exact 1F1)
print("\n  (c) coherent mean mu = |A_0|/sigma along z (non-central chi_3):")
for mu in (0.0, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0):
    kk = kappa_of(s3, mu)
    print(f"     mu={mu:6.1f}: kappa_eff/kappa {kk:.9f}  Dkappa/kappa {kk-1:+.3e}"
          f"  Dlog10 a0 {np.log10(kk):+.9f} dex")
print(f"     leading law Dkappa/kappa = -mu^4/180 (this run: "
      + ", ".join(f"{(kappa_of(s3,m)-1)/m**4:+.6f}" for m in (0.05, 0.1, 0.2)) + ")")
print(f"     monotone decreasing -> asymptote 0.460659 (d -> 1 value, {np.log10(kappa_of(s3,1e6)):+.4f} dex)")

# (d) sigma / mass / coth: exact invariance (m1 and m2 both scale with sigma)
print("\n  (d) overall variance sigma (equivalently the field mass, or a coth factor):")
print("     m1 = 2 sqrt(2/pi) sigma, m2 = sqrt3 sigma -> m2/m1 = sqrt(3pi/8) for EVERY sigma.")
print("     d ln a0 / d ln sigma = 0 exactly (K8 R1; no mass, no coth factor can move a0).")

# ------------------------------------------------------ S3 physical channels
print()
print("=" * 78)
print("S3  physical channels that could move T_dS or rho")
print("=" * 78)

# (i) Tolman shift of T_dS inside a galaxy potential
print("\n  (i) Tolman: T_local = T_dS/sqrt(-g_tt), |Phi|/c^2 ~ (V_circ/c)^2")
for V in (50e3, 150e3, 300e3):
    x = (V / c) ** 2
    print(f"     V_circ {V/1e3:5.0f} km/s: |Phi|/c^2 {x:.3e}  Dlog10a0 {x/np.log(10):.3e} dex")

# (ii) SdS: cosmological-horizon surface gravity with a mass M inside
print("\n  (ii) SdS horizon: kappa_c = H(1 - 2 G M H/c^3 + ...) -> Dlog10a0 = -2GMH/(c^3 ln10)")
for M in (1e9, 1e11, 1e13):
    d = 2 * G * M * Msun * H_L / c ** 3
    print(f"     M {M:.0e} Msun: 2GMH/c^3 {d:.3e}  Dlog10a0 {-d/np.log(10):.3e} dex"
          f"   (M/M_horizon {M*Msun/(c**3/(G*H_L)):.2e})")

# (iii) local density: a0 ~ sqrt(rho)
print("\n  (iii) a0 = kappa c sqrt(G rho): what rho is needed, and what rho a galaxy has")
print(f"     rho_Lambda {rho_L:.3e} kg/m^3")
for lab, rho in [
    ("SPARC median within Reff (Mb_tot=1e10, Reff=3 kpc)", 1e10 * Msun / (4 / 3 * np.pi * (3e3 * 3.0857e16) ** 3)),
    ("Milky-way-like  v=220 km/s, r=8 kpc", 3 * (220e3) ** 2 / (4 * np.pi * G * (8 * 3.0857e19) ** 2)),
    ("halo at r=100 kpc, M=1e12", 3 * 1e12 * Msun / (4 * np.pi * (100 * 3.0857e19) ** 3)),
    ("cosmic mean matter today", OM * 3 * H0 ** 2 / (8 * np.pi * G)),
    ("cosmic mean matter at z=1", OM * 3 * H0 ** 2 / (8 * np.pi * G) * 8),
]:
    print(f"     {lab:50s} rho/rho_L {rho/rho_L:10.3e}  sqrt {np.sqrt(rho/rho_L):8.3f}"
          f"  Dlog10a0 {0.5*np.log10(rho/rho_L):+7.3f} dex")

# (iv) matter temperature vs T_dS
print("\n  (iv) thermal: if the field's variance tracked the local matter temperature")
for sig in (50e3, 150e3, 300e3):
    Tv = 0.6 * 1.6726e-27 * sig ** 2 / (3 * kB)
    print(f"     sigma_v {sig/1e3:5.0f} km/s: T_vir {Tv:.3e} K, T_vir/T_dS {Tv/T_dS:.3e},"
          f" sqrt -> a0 x {np.sqrt(Tv/T_dS):.3e}")

# (v) formation-epoch H
print("\n  (v) fossil: a0 ~ H(z_form)  ->  a0_eff/a0 = H(z_f)/H(0)")
for z in (0.2, 0.5, 1.0, 2.0, 3.0, 5.0):
    h = np.sqrt(OM * (1 + z) ** 3 + OL) / np.sqrt(OM + OL)
    print(f"     z_f {z:4.1f}: H/H0 {h:.3f}  Dlog10a0 {np.log10(h):+.3f} dex"
          f"   (a0 would be {h*A0*1e11:.2f}e-11)")

# (vi) finite-sample bias (K8 R7)
print("\n  (vi) single-galaxy finite-sample bias on kappa (K8 R7: b = -0.0780434/N)")
for N in (1, 3, 10, 100, 1e4):
    print(f"     N_cells {N:8.0f}: Dkappa/kappa {-0.0780434/N:+.3e}  Dlog10a0 {-0.0780434/N/np.log(10):+.6f} dex")

# (vii) the fitted dark share 5.41, if it entered rho
print("\n  (vii) the fitted share 5.41 as a density multiplier")
print(f"     cosmic baryons x 5.41: a0/a0 = {np.sqrt(5.41*0.049/OL):.3f}"
      f"  (Omega_b=0.049);  Dlog10a0 {0.5*np.log10(5.41*0.049/OL):+.3f} dex")
print(f"     a galaxy's own baryons x 5.41 (rho_b = 1.02e6 rho_L): a0/a0 = "
      f"{np.sqrt(5.41*1.024e6):.1f}  Dlog10a0 {0.5*np.log10(5.41*1.024e6):+.2f} dex")
print(f"     screening needed to keep the shift at 0.15 dex: "
      f"{10**(0.30)/1.024e6:.2e} of the local density")
print(f"     a0(rho_m)/a0 = sqrt(Omega_m/Omega_L) = {np.sqrt(OM/OL):.4f}")

# ------------------------------------------------------------- S4 ceilings
print()
print("=" * 78)
print("S4  ceilings on any Gibbs-state shift (target: 0.30 dex per dex / 0.27 dex span)")
print("=" * 78)
target_dex_per_dex = 0.1312
target_span = np.log10(1.203 / 0.644)
print(f"  target: {target_dex_per_dex:.4f} dex per dex of SBeff; observed span {target_span:.3f} dex")
print("  (exact values from cl4_moments.py; each is the extreme of one state parameter)")
ceil = [
 ("anisotropy, needle eps->inf (= d=1)",            +0.062470),
 ("anisotropy, pancake eps->-1 (= d=2)",            +0.016864),
 ("anisotropy, realistic eps=0.3",                  +0.003387),
 ("anisotropy, realistic eps=0.1",                  +0.000419),
 ("number of components d=2",                       +0.016864),
 ("number of components d=4",                       -0.008712),
 ("number of components d=6",                       -0.017576),
 ("coherent mean mu=1 (leading -mu^4/180)",         -0.001573),
 ("coherent mean mu->inf (asymptote)",              -0.035569),
 ("finite-sample N_cells=1 (K8 R7)",                -0.033894),
 ("finite-sample N_cells=10",                       -0.003389),
 ("Tolman, V_circ=300 km/s",                        +4.349e-7),
 ("SdS horizon mass, M=1e13 Msun",                  -7.735e-11),
 ("variance sigma / field mass / coth",              0.0),
]
for lab, v in ceil:
    print(f"     {lab:44s} {v:+.6f} dex" if abs(v) > 1e-4 else f"     {lab:44s} {v:+.3e} dex")
print(f"  largest |shift| available in the Gibbs state (any parameter): {max(abs(v) for _, v in ceil):.4f} dex")
print(f"  target span: {target_span:.3f} dex -> short by a factor {target_span/max(abs(v) for _,v in ceil):.1f}")

# ------------------------------------------------------------ S5 clock test
print()
print("=" * 78)
print("S5  the clock test: kappa and its multiples")
print("=" * 78)
K = 0.5
gal = (0.1312, 0.0345)
grp = (0.49984, 0.03417)
gal_rep = (0.1312, 0.0345)          # this memo's reproduction (exact, see cl4_ground.out)
print(f"  SPARC slope      {gal[0]:.4f} +- {gal[1]:.4f} (record) ; {gal_rep[0]:.4f} +- {gal_rep[1]:.4f} (this memo)")
print(f"  GQS1 exponent    {grp[0]:.5f} +- {grp[1]:.5f}")
print("\n  z of each measurement against multiples of kappa:")
for lab, val in (("kappa/8", K / 8), ("kappa/4", K / 4), ("kappa/2", K / 2), ("kappa", K),
                 ("2 kappa", 2 * K)):
    zg = (gal[0] - val) / gal[1]
    zgr = (grp[0] - val) / grp[1]
    print(f"     {lab:8s} = {val:.5f}:  SPARC z {zg:+6.2f}   GQS1 z {zgr:+6.2f}")
print(f"\n  reproduction (identical to 4 dp): kappa/4 -> z {(gal_rep[0]-K/4)/gal_rep[1]:+.2f}")
ratio = grp[0] / gal[0]
er = ratio * np.sqrt((grp[1] / grp[0]) ** 2 + (gal[1] / gal[0]) ** 2)
ratio_r = grp[0] / gal_rep[0]
er_r = ratio_r * np.sqrt((grp[1] / grp[0]) ** 2 + (gal_rep[1] / gal_rep[0]) ** 2)
print(f"  ratio GQS1/SPARC = {ratio:.2f} +- {er:.2f} (record) ; {ratio_r:.2f} +- {er_r:.2f} (reproduction)")
print(f"     z vs 4: {(ratio-4)/er:+.2f} ; z vs 1: {(ratio-1)/er:+.2f} ; z vs 2: {(ratio-2)/er:+.2f}")
sd_lS = 0.764
print(f"\n  per-standard-deviation amplitudes (sd log10 SBeff = {sd_lS:.3f} dex in SPARC):")
print(f"     SPARC: {gal[0]*sd_lS:.4f} dex per SD = {gal[0]*sd_lS*np.log(10):.4f} in ln a0")
print(f"     GQS1 : {grp[0]:.4f} in ln a0 per SD of s_q")
print(f"     ratio {grp[0]/(gal[0]*sd_lS*np.log(10)):.2f}  -> implied proxy efficiency if one clock:"
      f" r_SBeff = {gal[0]*sd_lS*np.log(10)/grp[0]:.3f}")
print(f"  if one clock with exponent kappa: dtheta/dlnSBeff = {gal[0]/K:.4f} (=1/4 -> {1/4:.4f})")

# dimensional routes for a slope in dex of a surface density
print("\n  dimensional routes: a0 ~ (G rho)^(1/2), rho from a surface density Sigma")
for lab, n in (("fixed scale height: rho ~ Sigma", 0.5), ("fixed mass, h ~ R: rho ~ Sigma^3/2", 0.75),
               ("potential: a0 ~ sqrt(Phi), Phi ~ Sigma^1/2", 0.25),
               ("a0 ~ Sigma^1/8 (needs rho ~ Sigma^1/4)", 0.125)):
    print(f"     {lab:45s} slope {n:.3f}  vs measured {gal[0]:.3f}: z {(gal[0]-n)/gal[1]:+.2f}")

# --------------------------------------------------------- S6 two-sidedness
print()
print("=" * 78)
print("S6  two-sidedness of the observed shift")
print("=" * 78)
q = [0.644, 1.030, 1.061, 1.203]
se_q = [0.060, 0.054, 0.051, 0.046]     # per-quartile se of the log-mean, from cl4_ground.out
for i, (v, s) in enumerate(zip(q, se_q)):
    print(f"  Q{i+1}: a0_eff/a0 {v:.3f}  ({np.log10(v):+.3f} dex +- {s:.3f})  z vs 1: {np.log10(v)/s:+.2f}")
print(f"  span ln(a0_eff/a0) Q1->Q4: {np.log(1.203/0.644):+.3f} = {np.log10(1.203/0.644):+.3f} dex")
print("  sign capability of each channel (can it go below a0?):")
print("     fossil H(z), local density, anisotropy, d=2, Tolman : UP only")
print("     coherent mean mu, finite-sample N                    : DOWN only")
print("     sigma / field mass / coth                            : exactly 0")
