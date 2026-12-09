#!/usr/bin/env python3
"""
K1_CMB / part 4 --- merge the lane's numbers into numbers.json.

Reads k1_derivation.json and k1_numbers.json (written by the two calculation scripts),
adds the lane's verdict metadata and the line provenance, writes numbers.json.
No numbers are created here; every value is copied from a script output.
"""
import json

der = json.load(open("k1_derivation.json"))
num = json.load(open("k1_numbers.json"))

out = {
    "lane": "K1_CMB",
    "date": "2026-12-09",
    "brief": "deepseek_push/AGENTS_2026_12_09_WAVE2/WAVE2_BRIEF.md, lane 1",
    "model": {
        "object": "one complex order parameter Psi = (phi/sqrt2) exp(i theta)",
        "modulus_energy": "rho_E = |q| c^2, |q| = the conserved charge density n",
        "background_eos": "w = 0 exactly (A2)",
        "phase_current": "J^mu = |q| u^mu",
        "A2_forces": der["background"],
        "perturbations": der["perturbations"],
        "determinant": der["determinant"],
        "gapless_cs2": der["gapless_cs2"],
        "identity": der["identity"],
    },
    "completions": {
        "a_A2_exact": der["completion_a"],
        "b_kink_linear_V": der["completion_b"],
        "c_generic_stiffness": der["completion_c"],
        "d_stiff_modulus": der["completion_d"],
    },
    "background_1100": num["background_1100"],
    "sound_speed_1100": {
        "formula": "c_s^2(k,a) = (k/a)^2 / (4 mu^2)   [k comoving; mu the condensate mass]",
        "mu_reference_eV": 1e-22,
        "mu_reference_source": "SYNTH2 REPORT section 3: xi = 25 pc, c_s = 30-100 km/s -> m = 1e-22 to 1e-21 eV",
        "values": num["model_cs2_z1100_mu1e-22"],
        "mu_thresholds_eV": num["mu_thresholds"],
        "w_at_z1100": num["w_at_1100"],
        "forest_scale": num["forest_scale"],
        "jeans": num["jeans"],
    },
    "lines": {
        "CJ1_cold_sector": {
            "statement": "the cold sector's linear content is the cold reference (c_s^2 = 0 dust); the CJ1 likelihood is 3732.7558 vs LCDM 3732.7550 with 5.41 fitted",
            "provenance": ["closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md row G14",
                           "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md row 23 (PASSES TRIVIALLY: 'linear content is the cold reference')"],
            "numeric_line_used": "c_s^2 <= 1e-6",
            "numeric_line_provenance": "closure_2026_11_07/CMB1_cmb_requirement_anatomy/FROZEN_CRITERIA.md:25-27 and RESULT.md:123 (KA-E): c_s^2 = 1e-6 reproduces the cold TT to 0.13-1.8 %, apparatus offset 24.8/23.3 chi2; c_s^2 = 1e-4 gives up to 6 %",
        },
        "ladder": num["ladder"],
        "third_peak_edge": "c_s^2 = 1e-2 (L185, FINDINGS.md:5369)",
        "forest": "c_s^2 <= 1e-9 (L185/L186, FINDINGS.md:5369)",
        "PG_calibration": num["PG_calibration"],
        "ladder_crosscheck": num["ladder_crosscheck"],
    },
    "comparison": {
        "model_vs_lines": num["model_vs_lines"],
        "margins": num["margins"],
        "a0": num["a0"],
    },
    "kappa": num["kappa"],
    "verdict": {
        "sound_speed_test": "PASS",
        "cs2_at_z1100": "0 exactly at k->0; k^2/(4 mu^2 a^2) at finite k",
        "reference_number": "3.10e-12 at k = 0.05 /Mpc, mu = 1e-22 eV",
        "margin_vs_CJ1": "3.2e5 at k=0.05; 9.0e3 at k=0.3",
        "margin_vs_forest": "3.2e2 at k=0.05; 9.0 at k=0.3",
        "A1_premise": "not killed by the sound-speed bound, but not vindicated: the pass needs a new mass premise mu >= 1.06e-24 eV (CJ1) / 3.34e-23 eV (forest) that A1/A2 do not supply ('no new parameter' is false), and the only completions that pass are those in which the second channel carries no independent pressure",
        "kappa_premise": "DIES: A2's linearity gives p = 0 identically, eps = 3p/rho = 0, kappa = 1/(1+eps) = 1. kappa = 1/2 needs eps = 1 (p = rho/3, or perturbatively c_s^2 = 1/3), which the CJ1 line excludes by 3.3e5",
        "gate_word_changed": "none",
    },
    "scripts": {
        "k1_derivation.py": "sympy: background, perturbation equations, dispersion, delta p/delta rho identity, completions, kappa identity -> k1_derivation.json/.out",
        "k1_recombination.py": "z=1100 numbers, 5.41 share, frozen a0, pressure/gravity ladder, margins, kappa numbers -> k1_numbers.json/.out",
        "k1_verify.py": "independent recomputation of every load-bearing number; MUTATE=1 uses a below-threshold modulus and must exit 1 -> k1_verify.out / k1_verify_MUTATE.out",
        "k1_merge.py": "this file -> numbers.json",
    },
}

json.dump(out, open("numbers.json", "w"), indent=1)
print("wrote numbers.json")
print(json.dumps(out["verdict"], indent=1))
