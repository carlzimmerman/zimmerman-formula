"""KAPPA_TWOFLUID -- shared constants and committed record numbers.

Every number here is either a physical constant or is transcribed from a committed
file, cited by path.  Nothing is fetched.  kappa = 1/2 and 5.41 are FITTED in the
framework; this lane changes no gate word and adopts nothing.
"""

# ---------------------------------------------------------------- physical constants
G_SI   = 6.67430e-11          # m^3 kg^-1 s^-2 (CODATA)
C_SI   = 299792458.0          # m s^-1
MSUN   = 1.98892e30           # kg
KPC_M  = 3.0856775814913673e19
MPC_M  = 3.0856775814913673e22

# a0 footings (CONTEXT_BRIEF.md): never pooled
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}       # m s^-2

# ---------------------------------------------------------------- committed record numbers
# (value, path, what it is)
RECORD = {
    # the fitted constants this lane must not relabel
    "kappa_fitted": (0.5, "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
                     "kappa = 1/2 FITTED"),
    "X_share": (5.41, "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
                "cold charge per baryon, FITTED to the CMB"),

    # the measured deep-MOND slope / zero mode cp = 1
    "cp_measured": (1.0000, "deepseek_push/PD10_zero_mode_measured.py",
                    "SPARC deep slope n = 2.000 on both density conventions -> cp = 1"),
    "cp_sigma": (0.0029, "deepseek_push/PD10_zero_mode_measured.py",
                 "cp = 1.0000 +- 0.0029 (0.29%; the brief rounds to 0.33%)"),
    "kappa_slope": (0.5000, "deepseek_push/PD10_zero_mode_measured.py",
                    "kappa = 1/(2 cp) = 0.5000 +- 0.0015 from the slope alone"),

    # zero points that select kappa = 1/2 over kappa = 1
    "btfr_kappa": (0.465, "deepseek_push/PD01_polarization_count.py",
                   "BTFR zero point 0.465 +- 0.076"),
    "btfr_sigma": (0.076, "deepseek_push/PD01_polarization_count.py", "BTFR 1-sigma"),
    "dfree_kappa": (0.551, "deepseek_push/PD01_polarization_count.py",
                    "distance-free zero point 0.551 +- 0.043"),
    "dfree_sigma": (0.043, "deepseek_push/PD01_polarization_count.py", "distance-free 1-sigma"),

    # lensing = dynamics: the frozen D1 line
    "D1_A_canonical": (1.128998, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                       "KiDS-1000 isolated lenses, A = dSigma_obs/dSigma_law (KL0 reproduction of V3W)"),
    "D1_err_canonical": (0.206, "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                         "D1 A = 1.129 +- 0.206, canonical"),
    "D1_A_alt": (1.034652, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                 "KiDS-1000 isolated lenses, alt"),
    "D1_err_alt": (0.187, "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                   "D1 A = 1.035 +- 0.187, alt"),
    "D1_fail_sigma": (2.0, "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                      "FAIL iff D1 is more than 2 sigma_tot from 1"),

    # the framework's OWN lensing=dynamics prediction (V3W W3)
    "lensing_bound_kpc": ((30.0, 100.0, 310.0, 2600.0), "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                          "radii for the |M_lens/M_dyn - 1| bound"),
    "lensing_bound_canonical": ((1.1e-5, 2.8e-5, 6.5e-5, 1.9e-4),
                                "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                                "|M_lens/M_dyn - 1| <= ... at 30/100/310/2600 kpc (canonical)"),
    "lensing_bound_alt_factor": (1.2, "closure_2026_11_07/PREDICTIONS_2026_11_07.md",
                                 "alt = canonical x 1.2"),

    # KiDS-1000 lensing RAR rail (MGMI1 L3): M_lens/M_dyn = nu^-eta
    "kids_rail_dchi2_canonical": (8.84, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                                  "Delta chi2 at eta = 0.01, canonical"),
    "kids_rail_dchi2_alt": (7.44, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                            "Delta chi2 at eta = 0.01, alt"),
    "kids_rail_line": (4.0, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                       "Delta chi2 <= 4 line"),
    "kids_rail_dex_per_point": (0.015, "closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md",
                                "eta = 0.01 moves the prediction by 0.015 dex per point at nu ~ 30"),

    # a committed precedent: a v^2/c^2 stress gives a slip and passes lensing
    "L68_median_slip": (4.0e-8, "fable_independent_2026/L68_DIPOLAR_DM.md",
                        "median |Phi-Psi|/Phi for a v^2/c^2 anisotropic stress on SPARC"),
    "L68_Mdyn_Mlens": (1.02, "fable_independent_2026/L68_DIPOLAR_DM.md",
                       "measured M_dyn/M_lens at the SPARC-KiDS overlap"),

    # GW170817 and the PPN preferred-frame bound
    "gw170817_lower": (-3e-15, "data_assembly/DOOR11_LITERATURE_2026-09-29.md",
                       "LVC+Fermi+INTEGRAL 2017, ApJL 848 L13: (c_GW - c)/c"),
    "gw170817_upper": (7e-16, "data_assembly/DOOR11_LITERATURE_2026-09-29.md",
                       "same, upper edge"),
    "alpha1_bound": (1e-4, "fable_independent_2026/L14_PARAMETER_SPACE.md",
                     "|alpha_1| < 1e-4 (Solar System)"),

    # SEF2's static-exact floor: the same fitted kappa appears as kappa = 2u - u^2
    "sef2_relation": ("kappa = 2u - u^2, K0 = kappa/(1-kappa)",
                      "closure_2026_12_08/SEF2_static_exact_floor_tangent/RESULT.md",
                      "the member's kinetic symbol"),
}


def get(key):
    return RECORD[key][0]


def cite(key):
    return RECORD[key][1]


if __name__ == "__main__":
    for k, (v, p, d) in RECORD.items():
        print(f"{k:28s} {str(v):24s} {p}")
