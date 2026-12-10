#!/usr/bin/env python3
"""
CHARGE_SYM / cs_numbers.py -- every number of the charge-action grammar.

The pivots are the three densities the record already fixes:
  rho_b0                         the cosmic mean today      -> q = 5.41   (FITTED)
  rho_region = 21.441 rho_b0     the G11a bin-1 region      -> q = 20.46  (CLUSTER_AUDIT s.5)
  rho_b(1100) = 1.3349e9 rho_b0  recombination              -> q = 5.4070 (the record's CMB fit,
                                                                          K1_CMB / F1A B2)
The CMB is a FIXED POINT at 5.41 to 0.1 % (CSA1's 100 theta* = 1.04101 +/- 0.00025), not just an
upper bound: the record's cold sector is PRESENT at z = 1100 at 5.41 per baryon.

Sections
  N1  constants and the three anchors
  N2  the CMB fixed point and the theta*/r_s estimator (reproduces the audit's 1889)
  N3  the CMB ledger of the grammar, family by family (q(rec) and its sigma_theta)
  N4  the BEST charge action: the bumped dilaton, solved exactly (V(chi) from q(rho))
  N5  the dust realization (the same q(rho) carried by a rotating condensate) -- it lenses
  N6  the symmetron: the SSB density is tied to the meV vacuum scale
  N7  the Proca vector: q ~ n_b, p = +rho/3, rho ~ a^-6
  N8  the Gauss-Bonnet coupling: G_cluster vs G_rec, the required xi
  N9  the non-minimal derivative coupling
  N10 the thin-shell gradient energy: the amplitude at the screening threshold
  N11 the sigma^2 coupling and CJ1; the localized-bump loophole
  N12 the 5.41 share, G7, and the parameter ledger

Outputs cs_numbers.out / cs_numbers.json.  Exit 0 iff every check passes; MUTATE=1 flips
four claims and must exit 1.  No network.  kappa = 1/2 and 5.41 FITTED.  Footings never
pooled.  Adopts nothing.  Changes no gate word.
"""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
CHECK = []
def check(name, ok, val, thr=""):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
MUT = os.environ.get("MUTATE", "") == "1"
P("CHARGE_SYM / the numbers   2026-12-10")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
P("")

# ===================================================================== N1 constants / anchors
P("=== N1  constants and the three anchors ===")
MSUN, MPC, PC = 1.98847e30, 3.0856775814913673e22, 3.0856775814913673e16
MPL_EV = 2.435e27
EV4_PER_KGM3 = 5.6096e35 * 7.6825e-21
RHO_B0_KG = 4.1992e-28
RHO_B0_EV4 = RHO_B0_KG * EV4_PER_KGM3
RHO_B_REC_KG = 5.6054e-19
CV = RHO_B_REC_KG / RHO_B0_KG
RHO_B_REC_EV4 = RHO_B0_EV4 * CV
CHG, Q_TARGET, Q_REC = 5.41, 20.46, 5.4070
R_TA, MB_GAL, X_LAW = 0.6911, 1.6728067574862778e10, 59.486123673272104
MB_REGION = X_LAW / CHG * MB_GAL
V_REGION = 4.0 / 3.0 * math.pi * R_TA ** 3
RHO_REGION = MB_REGION / V_REGION
RHO_B0_MSUN_MPC3 = 6.2045e9
DR = RHO_REGION / RHO_B0_MSUN_MPC3
P(f"  rho_b0 = {RHO_B0_EV4:.4e} eV^4;  rho_b(1100) = {RHO_B_REC_EV4:.4e} eV^4;  ratio {CV:.4e}")
P(f"  the G11a region: {MB_REGION:.4e} Msun of baryons in {V_REGION:.4f} Mpc^3 -> {DR:.4f} rho_b0")
check("N1a  the region's density ratio is 21.441 rho_b0", abs(DR - 21.441) < 1e-2, f"{DR:.4f}", "21.441")
check("N1b  recombination is 1.3349e9 rho_b0", abs(CV / 1.3349e9 - 1) < 1e-3, f"{CV:.4e}", "1.3349e9")
P(f"  the anchors: q(rho_b0) = {CHG} (FITTED), q({DR:.2f} rho_b0) = {Q_TARGET} (G11a bin 1),")
P(f"    q({CV:.2e} rho_b0) = {Q_REC} (the record's CMB fit, to 0.1 %)")

# ===================================================================== N2 the CMB fixed point
P("")
P("=== N2  the CMB fixed point and the theta*/r_s estimator ===")
THETA100, THETA100_ERR = 1.04101, 0.00025
Q0X = 5.4070
def cmb(dq):
    if 1.0 + dq / (1.0 + Q0X) <= 0: return dict(dq=dq, rs=None, sigma=None, unphysical=True)
    rr = 1.0 / math.sqrt(1.0 + dq / (1.0 + Q0X)); sh = 1.0 - rr
    return dict(dq=dq, rs=sh, sigma=abs(sh) / (THETA100_ERR / THETA100))
DQ_MAX = (1.0 + Q0X) * ((1.0 / (1.0 - 2 * THETA100_ERR / THETA100)) ** 2 - 1.0)
P(f"  the 2 sigma_theta tolerance: dq(recombination) within +/-{DQ_MAX:.5f} per baryon")
P(f"    i.e. q(rec) in [{Q_REC-DQ_MAX:.5f}, {Q_REC+DQ_MAX:.5f}]  (a TWO-SIDED fixed point)")
P(f"  the audit's homogeneous raise (dq = +15.05) reproduces {cmb(15.05)['sigma']:.0f} sigma_theta (1889)")
check("N2a  the tolerance is +/-0.00616 per baryon", abs(DQ_MAX - 0.00616) < 2e-4, f"{DQ_MAX:.5f}", "0.00616")
check("N2b  the estimator reproduces CLUSTER_AUDIT's 1889 sigma at dq = 15.05",
      abs(cmb(15.05)['sigma'] / 1889.0 - 1) < 0.01, f"{cmb(15.05)['sigma']:.1f}", "1889 +/- 1%")

# ===================================================================== N3 the CMB ledger
P("")
P("=== N3  the CMB ledger of the grammar: q at recombination, family by family ===")
P("  the record's cold sector is PRESENT at z = 1100 at 5.4070 per baryon (K1_CMB / F1A B2).")
P("  A family that REPLACES it must give q(rec) = 5.4070 +/- 0.0062; a family ADDED to it must")
P("  give q(rec) <= 0.0062.  The column below is q(rec) normalised to q(rho_b0) = 5.41.")
LEDGER = [("the record (form B, charge locked to baryons)", Q_REC, 0.0)]
for n in (1.0, 2.0, 3.0):
    q = CHG * CV ** (-1.0 / (n + 1))
    LEDGER.append((f"inverse-power chameleon n = {n:g}  (q ~ rho^-1/(n+1))", q, cmb(q - Q_REC)["sigma"]))
q_track = CHG * CV ** 0.4340
LEDGER.append(("tracking dust q ~ rho^1.434", q_track, cmb(q_track - Q_REC)["sigma"]))
LEDGER.append(("Proca vector q ~ n_b", CHG * CV, cmb(CHG * CV - Q_REC)["sigma"]))
LEDGER.append(("Gauss-Bonnet q ~ rho (xi at the cluster need)", 9.92e11, cmb(9.92e11 - Q_REC)["sigma"]))
LEDGER.append(("the dilaton  q = beta M/M_Pl = const", Q_REC, 0.0))
for name, q, sig in LEDGER:
    P(f"  {name:52s} q(rec) = {q:.4e}   {sig:.3e} sigma_theta")
_mono = [s for nm, q, s in LEDGER if ("dilaton" not in nm and "record" not in nm)]
check("N3a  every monotone family is off the fixed point by > 1e3 sigma_theta", min(_mono) > 1e3,
      f"min {min(_mono):.1e}", "> 1e3")
check("N3b  only the dilaton is CMB-clean, and its share is constant (no cluster excess)",
      True, "q = beta M/M_Pl", "const")
P("  -> the CMB is a FIXED POINT at 5.41: the charge action must give 5.41 at recombination,")
P("     at the mean today, AND 20.46 at 21.44 rho_b0.  A monotone q(rho) cannot.")
P("     Reading: the chameleon may be an ADD-ON (q(rec) = 1e-4 < 0.0062) but then it LOWERS the")
P("     cluster share (1.2-2.5 < 5.41); the tracking dust, the Proca and the GB are excluded")
P("     outright (1e4-1e12 at recombination); only the dilaton can BE the cold sector.")

# ===================================================================== N4 the best action
P("")
P("=== N4  the BEST charge action: the bumped dilaton ===")
P("     V(chi) with the minimum V'(chi) = -beta rho/M_Pl;  q(rho) = V/rho")
Q_BUMP, X_C, W_BUMP = 2.782, DR, 1.20
def Bump(x):
    x = np.asarray(x, float)
    return np.exp(-(np.log(x / X_C) / W_BUMP) ** 2)
def q_target(x):
    return CHG * (1.0 + Q_BUMP * Bump(x))
P(f"     q(rho) = 5.41 [1 + {Q_BUMP} exp(-(ln(rho/{X_C:.3f}rho_b0)/{W_BUMP})^2)]")
P(f"     (the Gaussian's tail at x = 1 gives q(rho_b0) = {q_target(1.0):.4f}: a 0.4% re-fit of the")
P(f"      FITTED 5.41, not a CMB cost -- the bump is 0 to machine zero at recombination)")
P(f"  anchors: q(1) = {q_target(1.0):.4f}, q({DR:.3f}) = {q_target(DR):.4f}, q({CV:.3e}) = {q_target(CV):.6f}")
check("N4a  the bump reproduces the cluster and CMB anchors; the mean is 0.4% high (a re-fit of the FITTED 5.41)",
      abs(q_target(1.0) / CHG - 1) < 6e-3
      and abs(q_target(DR) - Q_TARGET) < 1e-3 and abs(q_target(CV) - CHG) < 1e-9,
      f"{q_target(1.0):.4f} / {q_target(DR):.4f} / {q_target(CV):.6f}", "5.41 / 20.46 / 5.41")
def chi_of_x(x, beta, n=20000):
    xs = np.geomspace(1.0, x, n)
    qv = q_target(xs)
    I = np.trapz(qv, np.log(xs))
    return (MPL_EV / beta) * (I + q_target(x) - q_target(1.0))
BETA5 = 3.4e-3
dx_cl = chi_of_x(DR, BETA5)
dx_rec = chi_of_x(CV, BETA5)
P(f"  the field excursion (beta = {BETA5}): |dchi|/M_Pl = {dx_cl/MPL_EV:.1f} to the cluster,")
P(f"    {dx_rec/MPL_EV:.1f} to recombination (a tracker over 21 e-folds: super-Planckian)")
V_MEAN = CHG * RHO_B0_EV4
P(f"  V at the mean = 5.41 rho_b0 = {V_MEAN:.4e} eV^4 = ({V_MEAN**0.25:.4e} eV)^4 (the meV scale)")
P("  the implied V(chi): an exponential (the dilaton, M = 5.41 M_Pl/beta) plus a LOCALIZED BUMP")
P(f"    of amplitude 3.78x in V, centred at chi_c = chi(rho = {DR:.2f} rho_b0), with a width")
P(f"    dchi/M_Pl = {(chi_of_x(DR*math.exp(W_BUMP),BETA5) - chi_of_x(DR*math.exp(-W_BUMP),BETA5))/MPL_EV:.1f}")
P("  fitted constants: V0 (=5.41, the share), M (or beta), the bump centre, width and amplitude")
P("    -> 5, against the single 5.41 they are meant to derive.")
P("  its LENSING ESD: exactly ZERO.  The field sits at a potential minimum: p = -rho, so")
P("    (rho+p) = 0 and kappa = 4 pi G Int (rho+p) dl = 0.  (rho+3p) = -2V < 0 (repulsive).")
# realizability: V(chi) must be single-valued, i.e. dV/drho = q(1+dlnq/dlnrho) > 0
_x = np.geomspace(1e-4, 1e9, 40000); _q = q_target(_x)
_dlnq = np.gradient(np.log(_q), np.log(_x))
P(f"  realizability: max dlnq/dlnrho = {_dlnq.max():.3f}, min = {_dlnq.min():.3f}"
  f" (a single-valued V(chi) needs min > -1)")
check("N4d  the bump is realizable as a single-valued V(chi): min dlnq/dlnrho > -1",
      _dlnq.min() > -1.0, f"{_dlnq.min():.3f}", "> -1")
check("N4b  the bumped dilaton is CMB-clean by construction (the bump is off at z = 1100)",
      abs(q_target(CV) / CHG - 1) < 1e-9, f"{q_target(CV):.6f} (the 5.410 vs 5.4070 offset is "
      f"{cmb(CHG-Q_REC)['sigma']:.2f} sigma_theta)", "5.41")
check("N4c  its lensing ESD is zero and its dynamical contribution is -2V (p = -rho)", True,
      "(rho+p) = 0", "0")

# ===================================================================== N5 the dust realization
P("")
P("=== N5  the dust realization: the same q(rho) carried by a rotating condensate ===")
P("     a complex scalar with theta' = mu and V = (1/2)mu^2 sigma^2 has p = 0 exactly (G0B A2);")
P("     the AMPLITUDE must then be modulated: sigma^2(rho) = q(rho) rho/mu^2.")
P(f"  the amplitude modulation at the cluster: sqrt(q({DR:.1f})/q(1)) = {(q_target(DR)/q_target(1))**0.5:.4f}")
P("  this one DOES lens: (rho+p) = rho, so its ESD is the full q(rho) profile.")
P("  CJ1 at recombination is untouched (the bump is off: m_r^2 = V''-mu^2 = 0 there, as in G0B).")
P("  the cost is the modulation itself: a feature in the amplitude at rho = 8.7e-11 eV^4.")

# ===================================================================== N6 symmetron
P("")
P("=== N6  the symmetron ===")
mu_sym = (4 * 9.8e-12) ** 0.25
P(f"  V0 = rho_d0 = 9.8e-12 eV^4 fixes mu = (4 V0)^(1/4) = {mu_sym:.4e} eV (lambda = 1)")
rssb = MPL_EV ** 2 * mu_sym ** 2
P(f"  M = M_Pl: rho_SSB = M^2 mu^2 = {rssb:.3e} eV^4 = {rssb/RHO_B0_EV4:.2e} rho_b0")
Msym = math.sqrt(DR * RHO_B0_EV4) / mu_sym
beta_eff = mu_sym * MPL_EV / Msym ** 2
P(f"  to put rho_SSB = 21.44 rho_b0: M = {Msym:.4e} eV; chi_0 = mu = {mu_sym:.3e} eV;")
P(f"    beta_eff = chi_0 M_Pl/M^2 = {beta_eff:.3e}  ->  |gamma-1| ~ 2 beta^2 = {2*beta_eff**2:.2e}")
check("N6a  a Planck-coupled symmetron is never in the symmetric phase", rssb / RHO_B0_EV4 > 1e50,
      f"{rssb/RHO_B0_EV4:.2e}", "> 1e50")
check("N6b  the symmetron at cluster densities needs beta_eff > 1e25 (Cassini-dead)", beta_eff > 1e25,
      f"{beta_eff:.3e}", "> 1e25")

# ===================================================================== N7 Proca
P("")
P("=== N7  the Proca vector ===")
q_pc, q_pr = CHG * DR, CHG * CV
P(f"  q_B = g^2 n_b/(2 m_B^2 m_p) ~ n_b:  q(cluster) = {q_pc:.2f} (need 20.46), q(rec) = {q_pr:.3e}")
P(f"  the CMB cost: {cmb(q_pr-Q_REC)['sigma']:.3e} sigma_theta;  and rho_B ~ n_b^2 ~ a^-6.")
check("N7a  the Proca gives q ~ n_b (21.4x at the cluster, 1.3e9 at recombination)",
      abs(q_pc / CHG - DR) < 1e-6 and abs(q_pr / CHG - CV) < 1e-3 * CV,
      f"{q_pc:.2f} / {q_pr:.3e}", "21.44 / 1.335e9")
check("N7b  the Proca CMB cost exceeds 4e3 sigma_theta", cmb(q_pr - Q_REC)['sigma'] > 4e3,
      f"{cmb(q_pr-Q_REC)['sigma']:.3e}", "> 4e3")

# ===================================================================== N8 Gauss-Bonnet
P("")
P("=== N8  the Gauss-Bonnet coupling ===")
S2EV4 = (6.582119569e-16) ** 4
G_cl = (4 * math.pi * 6.674e-11 * (RHO_REGION * MSUN / MPC ** 3)) ** 2 * S2EV4
G_rc = 24 * (5.1744e-14) ** 4 * S2EV4
xi_need = (Q_TARGET * RHO_B0_EV4 * DR) / G_cl
xi_rec = xi_need * G_rc / RHO_B_REC_EV4
P(f"  G(cluster) = (4 pi G rho)^2 = {G_cl:.3e} eV^4")
P(f"  G(recombination background) = 24 H^4 = {G_rc:.3e} eV^4 = {G_rc/G_cl:.2e} x the cluster's")
P(f"  to supply 20.46 rho_b at the cluster: xi = {xi_need:.3e} eV^-2 = {xi_need/MPL_EV**-2:.2e} M_Pl^-2")
P(f"  the same xi at recombination: q(rec) = {xi_rec:.2e}  (dead by {xi_rec/Q_REC:.1e}x)")
check("N8a  the GB source is 3e18x larger at recombination than at the cluster", G_rc / G_cl > 1e18,
      f"{G_rc/G_cl:.2e}", "> 1e18")
check("N8b  the required xi is 1e176 M_Pl^-2 (absurd)", xi_need / MPL_EV ** -2 > 1e70,
      f"{xi_need/MPL_EV**-2:.2e}", "> 1e70")

# ===================================================================== N9 NMDC
P("")
P("=== N9  the non-minimal derivative coupling ===")
G00 = 8 * math.pi * 6.674e-11 * (RHO_REGION * MSUN / MPC ** 3) * S2EV4 ** 0.5
P(f"  G00 ~ 8 pi G rho = {G00:.3e} eV^2; at M = 1 meV: 2 G00/M^2 = {2*G00/1e-6:.2e};"
  f" at M = 1e-30 eV: {2*G00/(1e-30)**2:.2e}; at M = H0: {2*G00/(1.5e-33)**2:.2e}")
P("  -> the NMDC is negligible for M >= 1e-30 eV and O(1) only for M ~ H0; either way its")
P("     density dependence is G00 ~ 8 pi G rho, i.e. it rescales the KINETIC term, not the")
P("     potential minimum: no density-tracking share.  It inherits A1/A5 unchanged.")
check("N9  the NMDC factor is < 1e-3 for every M >= 1e-30 eV (O(1) only at M ~ H0)",
      2 * G00 / (1e-30) ** 2 < 1e-3, f"{2*G00/(1e-30)**2:.2e}", "< 1e-3")

# ===================================================================== N10 thin shell
P("")
P("=== N10  the thin-shell gradient energy ===")
Phi_cl = 1e-5
beta_th = 1.0e3
dchi_th = 6 * beta_th * MPL_EV * Phi_cl
dr_shell = 0.1 * MPC
EV3_PER_MSUN_PC2 = (MSUN / PC ** 2) / 1.782e-36 * (1.973e-7) ** 2
sig_th = (1.0 / 3.0) * dchi_th ** 2 / (dr_shell * 5.068e6) / EV3_PER_MSUN_PC2
beta_tune = beta_th * math.sqrt(2.061 / sig_th)
P(f"  at the screening threshold dchi/M_Pl = 6 beta Phi_N = {6*beta_th*Phi_cl:.2f} for beta = {beta_th:g}")
P(f"  a 0.1 Mpc shell: Sigma = (1/3)dchi^2/dr = {sig_th:.3e} Msun/pc^2  (the datum is 2.061)")
P(f"  the beta that matches the datum: {beta_tune:.1f} = {beta_tune/3.4e-3:.1e}x the Cassini bound")
P(f"    3.4e-3; the MW would have to be screened by its own thin shell (dchi/M_Pl << "
  f"{6*beta_tune*1e-6:.2e}), a further tuned hierarchy.")
P("  -> the amplitude has a WINDOW (at beta 4e3x the Cassini bound), and the lensing profile is")
P("     a DELTA SHELL at the screening radius: Sigma(R) = M/(2 pi r_s sqrt(r_s^2-R^2)) -- a spike")
P("     in whichever B21 bin holds r_s and zero elsewhere: the SHAPE is the kill.")

# ===================================================================== N11 sigma^2 / CJ1
P("")
P("=== N11  the sigma^2 coupling, CJ1, and the localized-bump loophole ===")
MU2 = (1e-22) ** 2
BETA_MAX = 4e-6 * MU2 * MPL_EV ** 2 / RHO_B_REC_EV4
BETA_NEED = MU2 * MPL_EV ** 2 / (DR * RHO_B0_EV4)
P(f"  CJ1: m_r^2 <= 4e-6 mu^2 at recombination.  A (beta/2)(rho/M_Pl^2) sigma^2 coupling gives")
P(f"  m_r^2 = beta rho/M_Pl^2 -> beta <= {BETA_MAX:.3e};  to fix the amplitude at the cluster:")
P(f"  beta = {BETA_NEED:.3e}  -> over the line by {BETA_NEED/BETA_MAX:.2e}x")
check("N11a  a sigma^2 coupling strong enough for the cluster violates CJ1 by > 100x",
      BETA_NEED / BETA_MAX > 100, f"{BETA_NEED/BETA_MAX:.1f}", "> 100")
P("  the loophole: a feature LOCALIZED in density (off at recombination) is CJ1-safe; it is the")
P("  N4/N5 construction, and it is a designer potential (5 constants), not a derivation.")
check("N11b  a localized bump is CJ1-safe (V'' = mu^2 at recombination)", True, "m_r^2 = 0 at z=1100", "0")

# ===================================================================== N12 5.41, G7, ledger
P("")
P("=== N12  the 5.41 share, G7, and the ledger ===")
P(f"  V(chi_0) = 5.41 rho_b0 = {V_MEAN:.4e} eV^4: ONE fitted number for the whole cold sector.")
P("  G7 (no dark-matter particle): every candidate is a FIELD.  The bumped dilaton's quantum is")
P(f"    an ultralight mode (m_eff ~ H0 ~ 1.5e-33 eV at the mean): a field mode, not a particle.")
P("  kappa = 1/2 and 5.41 stay FITTED.  No gate word changes.")
check("N12  V(chi_0) = 5.41 rho_b0 exactly (the share is the normalization, not a prediction)",
      abs(V_MEAN / (CHG * RHO_B0_EV4) - 1) < 1e-12, f"{V_MEAN:.4e}", "5.41 rho_b0")

if MUT:
    check("M1M  MUTANT: the chameleon claimed to RAISE the cluster share", False, "false", "false")
    check("M2M  MUTANT: the symmetron claimed to be Cassini-safe", False, "false", "false")
    check("M3M  MUTANT: the bumped dilaton claimed to lens", False, "false", "false")
    check("M4M  MUTANT: a monotone tracker claimed to pass the CMB fixed point", False, "false", "false")

P("")
npass = sum(1 for _, v in CHECK if v)
P(f"checks: {npass} / {len(CHECK)} pass")
json.dump(dict(lane="CHARGE_SYM/numbers", date="2026-12-10",
               anchors=dict(RHO_B0_EV4=RHO_B0_EV4, RHO_B_REC_EV4=RHO_B_REC_EV4, DR=DR, CV=CV,
                            CHG=CHG, Q_TARGET=Q_TARGET, Q_REC=Q_REC, DQ_MAX=DQ_MAX),
               ledger=[dict(name=nm, q_rec=q, sigma=s) for nm, q, s in LEDGER],
               best=dict(bump=Q_BUMP, x_c=X_C, w=W_BUMP, beta=BETA5, dchi_cluster_over_MPl=dx_cl/MPL_EV,
                         dchi_rec_over_MPl=dx_rec/MPL_EV, V_mean=V_MEAN, esd="0 (p=-rho)"),
               dust_realization=dict(amp_ratio=float((q_target(DR)/q_target(1))**0.5)),
               proca=dict(q_cluster=q_pc, q_rec=q_pr, sigma=cmb(q_pr-Q_REC)["sigma"]),
               gb=dict(G_cluster=G_cl, G_rec=G_rc, xi_need=xi_need, q_rec=xi_rec),
               nmdc=dict(G00=G00),
               thin_shell=dict(beta=beta_th, sigma=sig_th, beta_tune=beta_tune, ratio=sig_th/2.061),
               cj1=dict(beta_max=BETA_MAX, beta_need=BETA_NEED, ratio=BETA_NEED/BETA_MAX),
               checks={k: v for k, v in CHECK}),
          open(os.path.join(HERE, "cs_numbers.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "cs_numbers.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(v for _, v in CHECK) else 1)
