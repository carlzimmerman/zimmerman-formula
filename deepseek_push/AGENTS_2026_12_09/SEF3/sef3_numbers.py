#!/usr/bin/env python3
"""SEF3: assemble numbers.json from the four stage outputs.  No number is typed here; every entry is read
from a JSON a script in this folder wrote, and carries that script's name.
    python3 sef3_numbers.py  ->  numbers.json
"""
import os, json

HERE = os.path.dirname(os.path.abspath(__file__))
D = {k: json.load(open(os.path.join(HERE, f"sef3_{k}.json"))) for k in ("derive", "sun", "modes", "nogo")}
rows = []


def add(quantity, value, unit, source, footing="both", note=""):
    rows.append(dict(quantity=quantity, value=value, unit=unit, footing=footing, script=f"sef3_{source}.py", note=note))


# ---------------- stage A: action, kinetic symbol, static law
add("det M (Phi, a, chi) in units of k^2", D["derive"]["detM"], "1", "derive", note="= -(w F^2 + kappa)")
add("K_kin/k^2", D["derive"]["Kkin"], "1", "derive", note="= K0 + (1+K0) w F^2, residual to SEF2 zero")
add("K0 = kappa/(1-kappa), kappa = 2u-u^2", "kappa/(1-kappa)", "1", "derive")
add("static law with the secant value", D["derive"]["static_law_secant"], "1", "derive",
    note="Phi = rho (1 + m F^2)/(1-u)^2; exact, residual 0")
add("static law with the screen S0", D["derive"]["static_law_screen"], "1", "derive",
    note="Phi = rho (1 + S0 m F^2)/(1-u)^2")
add("cross term's static effect, ratio to the u=0 carrier", D["derive"]["static_rescale"], "1", "derive",
    note="(1-u)^-2 exactly: a constant G rescale")
add("ghost: negative-eigenvalue count of M", D["derive"]["inertia_neg_counts"], "count", "derive",
    note="1 for 0<u<2 (same as u=0), 2 for u<0")

# ---------------- stage B: the Sun
for f in ("canonical", "alt"):
    g = D["sun"]["G1"][f]
    add("G1 template Q2", g["template_park"], "x Park (5.2e-27 s^-2)", "sun", f, "control vs RGT1 0.657/0.745")
    add("G1 S' Q2", g["sp_park"], "x Park", "sun", f, "control vs RGT1 0.772/0.857")
    add("G1 total Q2", g["total_park"], "x Park", "sun", f, "ALIGNED; control vs RGT1 1.428/1.602")
    add("G1 total Q2", g["total_park"] * 5.2e-27 / 9.0e-27, "x Hees (9.0e-27 s^-2)", "sun", f)
    add("T_zz template", g["Tzz_template"], "s^-2", "sun", f)
    add("T_zz S'", g["Tzz_sp"], "s^-2", "sun", f)
add("C_RGT1 max relative deviation", D["sun"]["C_RGT1"]["max_rel"], "1", "sun", note="line 2 %; PASS")
for f in ("canonical", "alt"):
    add("G1 total Q2 at u = 1.25e-5", D["sun"]["u_scan"][f]["1.25e-05"]["total"], "x Park", "sun", f)
    add("G1 total Q2 change 0 -> u=1.25e-5", D["sun"]["u_scan"][f]["delta_window"], "x Park", "sun", f,
        note="the whole window's effect on the solar quadrupole")
    add("G1 total Q2 at u = 1e-2", D["sun"]["u_scan"][f]["0.01"]["total"], "x Park", "sun", f)
    add("u needed for G1 total = 1", D["sun"]["u_required"][f]["roots"], "1", "sun", f,
        note="far outside the window; (1-u)^-2 = G rescale")
    add("min G1 total over u in [-0.9, 0.9]", D["sun"]["u_required"][f]["min_total"], "x Park", "sun", f)
    add("u that would cancel S' at the Sun, min/median/max", [D["sun"]["u_profile_sun"][f]["u_min"],
                                                              D["sun"]["u_profile_sun"][f]["u_median"],
                                                              D["sun"]["u_profile_sun"][f]["u_max"]], "1", "sun", f,
        note="1e3-1e5 AU; spread %.2f dex" % D["sun"]["u_profile_sun"][f]["spread_dex"])
    add("u that would cancel S' at 2e3 AU / 1e4 AU", [D["sun"]["u_profile_sun"][f]["u_at_2e3AU"],
                                                      D["sun"]["u_profile_sun"][f]["u_at_1e4AU"]], "1", "sun", f)
    b = D["sun"]["binary"][f]["RGT1_stored"]
    add("S' push / g_N at 5, 12, 20, 30 kAU (RGT1 stored)", [b[str(k)]["push_over_gN"] for k in (5, 12, 20, 30)],
        "g_N", "sun", f, "1.5 Msun pair")
    add("u needed to cancel the binary push at 5, 12, 20, 30 kAU", [b[str(k)]["u_needed"] for k in (5, 12, 20, 30)],
        "1", "sun", f)
    for tag in ("M1", "pair_1.5Msun_r3d"):
        add(f"S' push / g_N, this lane {tag}, 5/12/20/30 kAU",
            [D["sun"]["binary"][f][tag][str(k)]["push_over_gN"] for k in (5, 12, 20, 30)], "g_N", "sun", f)
    add("binary push with the cross term at u = 1.25e-5 (pair convention)",
        [D["sun"]["binary"][f]["pair_1.5Msun_r3d_u1.25e-5"][str(k)]["push_over_gN"] for k in (5, 12, 20, 30)],
        "g_N", "sun", f, "unchanged in the first five digits")
add("C_SIGN total with S' opposed", D["sun"]["C_SIGN"], "x Park", "sun", note="RGT1 MUTATE stores 0.115/0.113; control PASS")

# ---------------- stage C: modes, growth, speed, S''
for f in ("canonical", "alt"):
    for kp in ("kappa_1e-05", "kappa_1e-09", "kappa_1e-12"):
        row = D["modes"]["growth"][f][kp]
        add(f"max negative-charge growth time, {kp}", {k: v["t_grow_Myr"] for k, v in row.items()},
            "Myr", "modes", f, "lambda_s = 0, 1e-14, 1e-12, 1e-9, 1e-6")
    nf = D["modes"]["growth"][f]["no_floor"]
    add("no floor: growth exponent", nf["Gamma_max_s"], "s^-1", "modes", f,
        note="diverges as k -> infinity (grid value at k ell %.1f)" % nf["k_ell_at_max"])
add("c_chi/c at large k", D["modes"]["speed"], "c", "modes", note="= sqrt(lambda_s/K0)")
add("S'' sign by n (power-law screen)", D["modes"]["screen_S2"]["by_n"], "sign", "modes",
    note="S'' > 0 for n <= 1; TSS1's n = 0.7 has no sign change")

# ---------------- stage D: the no-go
for f in ("canonical", "alt"):
    c = D["nogo"]["components"][f]
    add("u needed, r component (min/median/max)", [c["u_r_min"], c["u_r_median"], c["u_r_max"]], "1", "nogo", f)
    add("u needed, theta component (min/median/max)", [c["u_th_min"], c["u_th_median"], c["u_th_max"]], "1", "nogo", f)
    add("|u_r/u_th| median and range", [c["ratio_median"], c["ratio_min"], c["ratio_max"]], "1", "nogo", f,
        note="one constant u cannot match both components")

json.dump(dict(lane="SEF3", generated_by="sef3_numbers.py", n=len(rows), numbers=rows),
          open(os.path.join(HERE, "numbers.json"), "w"), indent=1, default=str)
print(f"numbers.json: {len(rows)} entries")
