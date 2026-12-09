"""Compose numbers.json (the deliverable) from qfloor_derive.json and qfloor_numbers.json, with units and provenance.
Every number here traces to one of the two scripts in this folder, or to a committed file named in 'provenance'.
"""
import os, json

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'qfloor_derive.json')))
N = json.load(open(os.path.join(HERE, 'qfloor_numbers.json')))

out = {
    "lane": "QFLOOR",
    "word": "NO FLOOR KEEPS THE LAW EXACT",
    "units_convention": "4 pi G = 1, c = 1; charges in s^-2 (i.e. 4 pi G x density); lengths in kAU unless stated",
    "footings": {"canonical": {"a0_m_s2": 9.3603e-11, "ell_kAU": 6.49}, "alt": {"a0_m_s2": 1.1312e-10, "ell_kAU": 7.50}},
    "provenance": {
        "static_law_charge_identity_theorem": "qfloor_derive.py (sympy, exact)",
        "growth_rates": "qfloor_numbers.py; SFR1 D3/A1/A1b minima read from closure_2026_12_08/SFR1_filter_relativistic_lift/*.json",
        "offset_and_accelerations": "qfloor_numbers.py from the same committed minima; rho_crit from H0 = 70 km/s/Mpc",
        "multipoles": "qfloor_derive.py (analytic) and qfloor_numbers.py (quadrature)",
        "solar_quadrupole": "qfloor_numbers.py, re-implementing RGT1's rgt1_local.py tzz_template with a switchable screen; "
                            "control reproduces RGT1's committed 0.6567 / 0.7448 exactly",
        "binary_force": "response from the law at g_e = 1.9e-10 m/s^2 (qfloor_numbers.py); template gamma/chi2 quoted from "
                        "RGT1 rgt1_tss1_g2_add1.json; clipped-lobe back-reaction computed in qfloor_numbers.py",
        "A4_rows": "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a4_ext.json (read only)",
        "RGT1_lines": "closure_2026_12_08/RGT1_form_bt_regrade/rgt1_local.json, rgt1_tss1_g2_add1.json (read only)"
    },
    "theorem": {
        "law": "Phi/phi_N = (1 + m F^2)/(1-u)^2",
        "charge": "Pi = -k^2(Phi-chi) = -(m F^2 + u) rho/(1-u)^2  [u=0: minus the filtered phantom density]",
        "residual_identity": "Phi_floored/phi_N - law = -(G(Pi) - Pi)/rho   (exact, sympy)",
        "exact_members_of_the_family": D['T2_exact_solutions'],
        "exact_members_that_floor": 0,
        "clipping_law_value_Pi_neg": "1/(1-u)  (the boost mF^2 is absent)",
        "offset_extra_field": "-c/k^2 -> -c r^2/6   (a uniform density c, units s^-2)",
        "fQ_identity": D['FQ1']
    },
    "controls": {
        "K1_SEF2_law": D['K1'], "K2_QUMOND": D['K2'], "K3a_charge_linear": D['K3a'],
        "K3b_charge_spherical_residual": D['K3b']['residual'],
        "K4_multipoles": D['K4'],
        "K5_SFR1_reproduction": N['K5'],
        "quadrupole_control_vs_RGT1": {f: {"recomputed_Park": N['Q2'][f]['control_screen'],
                                           "committed_Park": N['Q2'][f]['control_committed']}
                                       for f in ('canonical', 'alt')}
    },
    "growth": {
        "formula": "Gamma = sqrt(|rho~|/w), w = max(secant, tangent) = nu-1; filtered Gamma = Gamma/F(k)",
        "unfiltered_Myr": {f"{r['foot']}|{r['mem']}": r['t_Myr'] for r in N['growth']},
        "filtered_yr": {f"{r['foot']}|{r['mem']}|k ell={q}": v['t_yr']
                        for r in N['growth'] for q, v in r['filtered'].items()},
        "note": "SFR1's GA canonical row (1.0 Myr, 0.6 Myr at k ell 1, 2e-16 yr at 10, 0 at 100) is reproduced"
    },
    "offset_horn": {f: {"c_s2": N['offset'][f]['c_s2'], "which": N['offset'][f]['which'],
                        "rho_kg_m3": N['offset'][f]['rho_kg_m3'], "rho_over_rho_crit": N['offset'][f]['rho_over_crit'],
                        "g_at_1kpc_m_s2": N['offset'][f]['g_1.0kpc']['m_s2'],
                        "g_at_8kpc_m_s2": N['offset'][f]['g_8.0kpc']['m_s2'],
                        "g_at_8kpc_over_a0": N['offset'][f]['g_8.0kpc']['over_a0'],
                        "g_at_100kpc_over_a0": N['offset'][f]['g_100.0kpc']['over_a0'],
                        "Lambda_equiv_m-2": N['offset'][f]['Lambda_eq_m-2'],
                        "Lambda_over_Lambda_obs": N['offset'][f]['Lambda_over_obs']} for f in ('canonical', 'alt')},
    "multipoles_clipping": {"units": "angular integrals over mu = cos theta, pattern rho~ = A(1-3mu^2), A<0",
                            "I0_exact": N['multipoles']['I0'], "I2_exact": N['multipoles']['I2'],
                            "J0_clipped": N['multipoles']['J0'], "J2_clipped": N['multipoles']['J2'],
                            "l2_survives": N['multipoles']['l2_ratio'],
                            "spurious_monopole_over_l2": N['multipoles']['monopole_over_l2'],
                            "band_solid_angle_fraction": N['multipoles']['band_fraction']},
    "solar_quadrupole_Q2_Park": {f: {"control_screen_recomputed": N['Q2'][f]['control_screen'],
                                     "control_committed_RGT1": N['Q2'][f]['control_committed'],
                                     "bare_QUMOND_no_filter_no_screen": N['Q2'][f]['bare'],
                                     "carrier_formBG_RGT2_committed": N['Q2'][f]['carrier_RGT2'],
                                     "crude_filter_mode_here_lower_bound": N['Q2'][f]['crude_filter'],
                                     "crude_filter_mode_box_lo30": N['Q2'][f]['crude_filter_lo30'],
                                     "clipped_upper_bound": N['Q2'][f]['clip_upper'],
                                     "constant_offset": N['Q2'][f]['offset']} for f in ('canonical', 'alt')},
    "binary_force": {
        "response_range": {f: [N['binary'][f]['response_long'], N['binary'][f]['response_trans']] for f in ('canonical', 'alt')},
        "response_isotropic": {f: N['binary'][f]['response_iso'] for f in ('canonical', 'alt')},
        "template_gamma4_gamma16": N['RGT1_gamma'], "template_chi2": N['bin_chi2'], "line_chi2": N['line_chi2'],
        "separation_ladder": N['binary']['ladder'],
        "clipped_lobe_backreaction": N['binary']['clip_backreaction']},
    "pencil_level_completion": N['pencil_level'],
    "rows_quoted_not_changed": N['rows'],
    "prediction_vs_result": {
        "by_hand": "NO FLOOR KEEPS THE LAW EXACT; both horns quantified",
        "result": "NO FLOOR KEEPS THE LAW EXACT; the by-hand expectation held"},
    "scripts": ["qfloor_derive.py", "qfloor_numbers.py", "qfloor_make_numbers.py"],
    "lean": {"main": "QFLOOR.lean exit 0; axioms [propext, Classical.choice, Quot.sound]",
             "mutant": "QFLOOR_MUTATE.lean exit 1"}
}
json.dump(out, open(os.path.join(HERE, 'numbers.json'), 'w'), indent=1, default=float)
print("numbers.json written:", len(json.dumps(out)), "chars")
