#!/usr/bin/env python3
"""Assemble numbers.json from the three MEMKEY runs.

Every entry carries the value, its unit, and the script that produced it.
Committed inputs are named in the source field.
"""
import json

models = json.load(open("memkey_models.json"))
notch = json.load(open("memkey_notch.json"))
action = json.load(open("memkey_action.json"))

E = {}


def add(name, value, unit, script, source, note=""):
    E[name] = dict(value=value, unit=unit, script=script, source=source, note=note)


# ---------- inputs ----------
add("T_star", 4.22e-26, "s^-2", "committed", "TSS1 addendum 1 (both footings at n=0.7)",
    "fitted template half-point; 1.5 Msun pair at ~15 kAU")
add("n_template", 0.7, "dimensionless", "committed", "TSS1 addendum 1", "fitted")
add("kappa", 0.5, "dimensionless", "committed", "CONTEXT_BRIEF", "FITTED")
add("cold_ratio", 5.41, "dimensionless", "committed", "CONTEXT_BRIEF", "FITTED")
add("a0_canonical", 9.3603e-11, "m s^-2", "committed", "CONTEXT_BRIEF", "")
add("a0_alt", 1.1312e-10, "m s^-2", "committed", "CONTEXT_BRIEF", "")

# ---------- the class keys ----------
for k, v in models["template_at_bands"].items():
    add(f"T_over_Tstar_{k}", v["T_over_Tstar"], "ratio", "memkey_models.py",
        "ALT1 band table + T*", f"state {k}")
    add(f"S_template_{k}", v["S"], "dimensionless", "memkey_models.py",
        "S=1/(1+(T/T*)^n)", "template at the band edges")

add("Pal4_ceiling_over_Tstar", models["plummer_ceiling"]["bands"]["Pal4"]["T_over_Tstar"],
    "ratio", "memkey_models.py", "Plummer: max T = 2GM/a^3 with a=r_h = the band's T",
    "the ceiling is the band's own T")
add("Pal4_ceiling_numeric_check", models["plummer_ceiling"]["pal4_check"]["ratio"],
    "dimensionless", "memkey_models.py", "numeric max over r of a Plummer (M=2e4, a=23 pc)",
    "max T / (2GM/a^3); 1 to 1.5e-8")

for n, v in models["required_ratio"].items():
    add(f"required_key_ratio_n{n}", v["ratio_dex"], "dex", "memkey_models.py",
        "sigmoid 0.02..0.98 algebra", f"n={n}")

# ---------- G2's edge ----------
add("gamma4_band", [1.1614, 1.1814], "dimensionless", "committed",
    "TSS1 RESULT addendum 1 / Arm A", "4 populations")
add("gamma4_template_canonical", 1.1625, "dimensionless", "committed",
    "TSS1 addendum 1", "")
add("gamma4_template_alt", 1.2181, "dimensionless", "committed",
    "TSS1 addendum 1", "")
add("gamma4_band_alt", [1.1917, 1.2267], "dimensionless", "committed",
    "TSS1 addendum 1 / Arm A", "alt 4 populations")
add("alt_headroom_fraction", (1.2181 - 1.1917) / (1.2181 - 1.0), "fraction",
    "memkey_models.py", "alt gamma4 headroom / excess", "12.1 %: e<=~0.3 may survive on alt")
add("allowed_dS_over_S", models["g2_edge"]["allowed_dS_over_S"], "fraction",
    "memkey_models.py", "gamma4 headroom / excess", "0.677 % of the excess")
add("allowed_key_increase", models["g2_edge"]["allowed_dY_over_Y"], "fraction",
    "memkey_models.py", "dS/S = n(1-S) dY/Y at <S>=0.279", "1.341 %")
add("S_per_bin", models["g2_edge"]["S_per_bin"], "dimensionless", "memkey_models.py",
    "TSS1 bins_add1 RB/SB/BARE", "7 DR4 bins")
add("T_over_Tstar_per_bin", models["g2_edge"]["implied_y_per_bin"], "ratio",
    "memkey_models.py", "inverted from S per bin", "1.0..10.4")
for k, v in models["g2_edge"]["orbit_shift"].items():
    add(f"gamma4_after_orbit_x{k}", v["gamma4"], "dimensionless", "memkey_models.py",
        "bin-mean proxy", "BELOW BAND" if v["gamma4"] < 1.1614 else "in band")

for k, v in models["eccentricity"]["single"].items():
    add(f"orbit_mean_e{k}", v["mean"], "ratio", "memkey_models.py", "(1-e^2)^-3/2", "")
    add(f"orbit_peri_e{k}", v["pericentre"], "ratio", "memkey_models.py", "(1-e)^-3", "")
for k, v in models["eccentricity"]["distribution"].items():
    add(f"orbit_mean_uniform_{k}", v["uniform"], "ratio", "memkey_models.py",
        "uniform e truncated", "ASSUMPTION: e distribution not on record")
    add(f"orbit_mean_thermal_{k}", v["thermal"], "ratio", "memkey_models.py",
        "thermal f(e)=2e truncated", "ASSUMPTION")

# ---------- the Plummer ceiling and f_max ----------
add("Pal4_band_T_over_Tstar", models["template_at_bands"]["Pal4"]["T_over_Tstar"],
    "ratio", "memkey_models.py", "ALT1", "")
for k, v in models["fmax"].items():
    add(f"log10_fmax_{k}", v["logf"], "log10 kg m^-3 (m/s)^-3", "memkey_models.py",
        "Plummer, sigma_3d^2=GM/(2a)", "ASSUMPTION: isotropic Plummer")
add("fmax_Pal4_minus_WB", models["fmax_pal4_minus_wb"], "dex", "memkey_models.py",
    "Plummer f_max", "negative = WB above Pal 4")

# ---------- the power-law cone ----------
add("powerlaw_LP_max_margin", models["power_law"]["lp"]["max_margin_dex"], "dex",
    "memkey_models.py", "LP over y=a logM+b logr, a,b in [-1,1]",
    "0 = only the trivial zero function separates; no power law works")
for k, v in models["power_law"]["specific"].items():
    add(f"powerlaw_margin_{k}", v["margin_pal4"], "dex", "memkey_models.py",
        "Pal4_min - boost_max", "negative = fails")

# ---------- formation ----------
add("formation_required_rform", models["formation_tide"]["required_r_form"], "pc",
    "memkey_models.py", "T_h (r_h/r_form)^3 = required key", "n=0.7..2")
for k, v in notch["M5_contour"].items():
    add(f"contour_{k}", v, "pc / Msun pc^-3 / dex", "memkey_notch.py",
        "notch at the G2 exponent ceiling", "")
add("M5_rows", {k: dict(n_min_data=v["n_min_data"], binding=v["binding_data"],
                        rho=v["density_msun_pc3"], pal4=v["Pal4_Tstar"],
                        window_dex=v["screen_window_dex"])
                for k, v in notch["M5_formation"].items()},
    "pc / dex / Msun pc^-3", "memkey_notch.py", "r_form scan", "")
add("galaxy_side_min_rform", notch["galaxy_side"], "pc", "memkey_notch.py",
    "T_form <= T*", "dwarfs and SPARC")
add("pal4_density_required", notch["pal4_density"], "Msun pc^-3", "memkey_notch.py",
    "3M/(4 pi r_form^3)", "vs the present mean 0.392")

# ---------- the models' verdicts ----------
add("M0_margins", notch["M0_template"]["margins"], "dex", "memkey_notch.py",
    "instantaneous tide", "template fails G6")
add("M2_orbit", notch["M2_orbit"]["rows"], "dimensionless", "memkey_notch.py",
    "orbit-average memory", "all BELOW BAND")
add("M4_margins", notch["M4_fmax"]["margins"], "dex", "memkey_notch.py",
    "phase-space-density memory", "WB above Pal 4")
add("M5_pinch", notch["M5_pinch"], "pc / dex", "memkey_notch.py",
    "SS and WB caps on r_form", "window opens at n>0.903")
add("M5_pinch_point", notch["M5_pinch_point"], "dex / pc / Msun pc^-3",
    "memkey_notch.py", "exact crossover of the two caps",
    "n*=0.903 vs the gamma cap 0.9: the windows touch, do not overlap")
add("gaussian_notch_sigma_max", notch["gaussian_notch"]["sigma_max_dex"], "dex",
    "memkey_notch.py", "S=1-exp(-(logT-logT0)^2/2sig^2)", "theatre: < 0.2 dex")
add("parameter_count", notch["parameter_count"], "count", "memkey_notch.py",
    "beyond the fitted template", "")

# ---------- the action and health ----------
add("relaxation_propagator", action["a_relaxation"]["propagator"], "symbolic",
    "memkey_action.py", "u.dpsi+psi/tau=sigma", "pole omega=i/tau")
add("relaxation_kernel_integral", action["a_relaxation"]["kernel_integral"],
    "dimensionless", "memkey_action.py", "int_0^inf e^-s/tau/tau ds", "normalised")
add("lagrange_modes", action["a_relaxation"]["lagrange_modes"], "1/time",
    "memkey_action.py", "Lagrange completion", "one growing mode: not fundamental")
add("mediator_kernel_integral", action["b_mediator"]["kernel_integral"], "1/m^2",
    "memkey_action.py", "sin(ms)/m", "normalised with the m^2 source")
add("mediator_step", action["b_mediator"]["step"], "symbolic", "memkey_action.py",
    "box phi - m^2 phi = -m^2 sigma", "bounded, no growth")
add("ratchet", action["c_ratchet"], "symbolic", "memkey_action.py",
    "KKT running max", "ghost-free, kink, present S'=0 for static")
add("screen_S_prime", action["screen"]["S_prime"], "symbolic", "memkey_action.py",
    "S=1/(1+y^n)", "")
add("screen_S_second", action["screen"]["S_second"], "symbolic", "memkey_action.py",
    "S=1/(1+y^n)", "")
add("T_sun", action["S_prime_sun"]["T_sun"], "s^-2", "memkey_action.py",
    "2GM/(1 AU)^3", "= 1.879e12 T*")
add("T_sun_over_Tstar", action["S_prime_sun"]["T_sun_over_Tstar"], "ratio",
    "memkey_action.py", "2GM/(1 AU)^3 / T*", "")
add("S_prime_RGT1", action["S_prime_sun"]["RGT1_S_prime"], "x Park",
    "committed", "RGT1 RESULT", "0.772 / 0.857")
add("S_prime_ratio_max", action["S_prime_scaling"]["S_prime_ratio"], "ratio",
    "memkey_action.py", "T*_key <= 1.19 T*", "the threshold is pinned by G2")
add("three_way", action["three_way"], "mixed", "memkey_action.py",
    "the three-way squeeze", "")

json.dump(E, open("numbers.json", "w"), indent=1)
print(f"wrote numbers.json with {len(E)} entries")
