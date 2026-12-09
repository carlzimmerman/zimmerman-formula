#!/usr/bin/env python3
"""MEMKEY check: assert every headline number in REPORT.md against the run
outputs and against an independent recomputation.  Exits 1 on any failure."""
import json
import sys
import numpy as np

from memkey_common import G, MSUN, KAU, AU, PC, TSTAR, BANDS, required_ratio

models = json.load(open("memkey_models.json"))
notch = json.load(open("memkey_notch.json"))
action = json.load(open("memkey_action.json"))
nums = json.load(open("numbers.json"))

ok = True
n = 0


def chk(name, cond, detail=""):
    global ok, n
    n += 1
    if not cond:
        ok = False
        print(f"FAIL {name}: {detail}")
    else:
        print(f"PASS {name}")


# independent recomputations
T_sun = 2 * G * MSUN / AU ** 3
T_wb15 = 2 * G * 1.5 * MSUN / (15 * KAU) ** 3
T_wb30 = 2 * G * 0.5 * MSUN / (30 * KAU) ** 3
T_wb2 = 2 * G * 2.5 * MSUN / (2 * KAU) ** 3
chk("T_sun/T*", abs(T_sun / TSTAR / 1.879e12 - 1) < 0.01, f"{T_sun/TSTAR:.3e}")
chk("T_wb15/T*", abs(T_wb15 / TSTAR - 0.836) < 0.01, f"{T_wb15/TSTAR:.3f}")
chk("T_wb30 band lo", abs(np.log10(T_wb30 / TSTAR) - (-1.455)) < 0.05,
    f"{np.log10(T_wb30/TSTAR):.3f}")
chk("T_wb2 band hi", abs(np.log10(T_wb2 / TSTAR) - 2.765) < 0.05,
    f"{np.log10(T_wb2/TSTAR):.3f}")
chk("required ratio n0.7", abs(required_ratio(0.7) - 4.829) < 0.01)
chk("required ratio n1", abs(required_ratio(1.0) - 3.380) < 0.01)
chk("required ratio n1.5", abs(required_ratio(1.5) - 2.254) < 0.01)

# the JSON values
t = models["template_at_bands"]
chk("Pal4 T/T* lo", abs(t["Pal4"]["T_over_Tstar"][0] / 5.95e-4 - 1) < 0.02)
chk("Pal4 T/T* hi", abs(t["Pal4"]["T_over_Tstar"][1] / 3.93e-3 - 1) < 0.02)
chk("Pal4 S range", abs(t["Pal4"]["S"][0] - 0.9945) < 1e-3 and abs(t["Pal4"]["S"][1] - 0.9797) < 1e-3)
chk("plummer numeric", abs(models["plummer_ceiling"]["pal4_check"]["ratio"] - 1) < 1e-6)
chk("g2 allowed dS/S", abs(models["g2_edge"]["allowed_dS_over_S"] - 0.00677) < 1e-4)
chk("g2 allowed key", abs(models["g2_edge"]["allowed_dY_over_Y"] - 0.01341) < 1e-4)
chk("M0 Pal4-WB", abs(notch["M0_template"]["margins"]["Pal4-WB"] + 5.990) < 0.01)
chk("M2 e0.1 gamma", abs(notch["M2_orbit"]["rows"]["e=0.10 uniform"]["gamma4"] - 1.1614) < 1e-3)
chk("M2 thermal gamma", abs(notch["M2_orbit"]["rows"]["thermal e<=0.9"]["gamma4"] - 1.1000) < 1e-3)
chk("fmax delta", abs(models["fmax_pal4_minus_wb"][0] + 6.86) < 0.02
    and abs(models["fmax_pal4_minus_wb"][1] + 5.17) < 0.02)
chk("powerlaw max margin", models["power_law"]["lp"]["max_margin_dex"] <= 1e-6)
chk("powerlaw density", abs(models["power_law"]["specific"]["density M r^-3"]["margin_pal4"] + 5.990) < 0.01)
pin = notch["M5_pinch_point"]
chk("pinch n*", abs(pin["n_star"] - 0.9029) < 1e-3)
chk("pinch r*", abs(pin["r_form_star_pc"] - 0.0501) < 1e-3)
chk("pinch rho*", abs(pin["rho_star_msun_pc3"] / 3.80e7 - 1) < 0.01)
chk("gaussian sigma", abs(notch["gaussian_notch"]["sigma_max_dex"] - 0.147) < 1e-3)
chk("param M5=2", notch["parameter_count"]["M5_formation"] == 2)
chk("param collisional=3", notch["parameter_count"]["collisional"] == 3)
chk("S' ratio", action["S_prime_scaling"]["S_prime_ratio"] == [1.0, 1.17]
    or abs(action["S_prime_scaling"]["S_prime_ratio"][1] - 1.17) < 1e-9)
chk("S' cures G1 false", action["S_prime_sun"]["cures_G1"] is False)
chk("kernel integral", action["a_relaxation"]["kernel_integral"] == 1)
chk("mediator step", action["b_mediator"]["step"] == "1-cos(m t)")
chk("ratchet ghost-free", action["c_ratchet"]["ghost_free"] is True)
chk("numbers entries", len(nums) == 107, str(len(nums)))
chk("numbers units present", all("unit" in v and "script" in v for v in nums.values()))

# the M5 scan row used in the report
r = notch["M5_formation"]["0.05"]
chk("M5 0.05 n_min", abs(r["n_min_data"] - 0.90) < 0.01, f"{r['n_min_data']}")
chk("M5 0.05 rho", abs(r["density_msun_pc3"] / 3.82e7 - 1) < 0.02)
chk("M5 0.10 n_min", abs(notch["M5_formation"]["0.1"]["n_min_data"] - 1.19) < 0.01)
chk("M5 0.20 n_min", abs(notch["M5_formation"]["0.2"]["n_min_data"] - 1.74) < 0.01)
chk("galaxy dwarfs min", abs(notch["galaxy_side"]["radii"]["dwarfs_35.77"]["r_form_min_pc"] - 16.9) < 0.1)
chk("galaxy SPARC max", abs(notch["galaxy_side"]["radii"]["SPARC_41.86"]["r_form_min_pc"] - 1806.1) < 1.0)

print(f"\n{n} checks, {'ALL PASS' if ok else 'FAILURES'}")
sys.exit(0 if ok else 1)
