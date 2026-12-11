"""DRV1 A13 (FROZEN_CRITERIA_A13.md section 2): the physical well-posed window of the mu_K != 0 static sector.
Cube of side L: lambda_1 = 3 pi^2 / L^2; window iff mu_K^2 < mu_min lambda_1 iff L < L_max = pi sqrt(3 mu_min) / mu_K.
mu_min per row = form B's mu(x) = x/(1+x) at x = g_N/a0 at the row's outer radius (mu is smallest there for a point
mass); box = cube of side 2 R_out. Linear (constant-mu) window read at mu_min: a necessary reading, not a certificate
for form B. Carl's decision (2026-12-10). Information only."""
import json, math
G = 6.674e-11; Msun = 1.989e30; pc = 3.0857e16; AU = 1.495978707e11; Mpc = 1e6 * pc; kpc = 1e3 * pc
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
MUK = {"P9 (adopted, 1e9/Mpc)": 1e9 / Mpc, "RPS1 BBN floor (8.89e6/Mpc)": 8.89e6 / Mpc,
       "RPS1 KiDS-host ceiling (0.063/Mpc)": 0.063 / Mpc}
ROWS = [("solar system (to 50 AU)", 1.0, 50 * AU), ("SPARC disc (1e11 Msun, 30 kpc)", 1e11, 30 * kpc),
        ("HUD (1e9 Msun, 10 kpc)", 1e9, 10 * kpc), ("group (1e13 Msun, 500 kpc)", 1e13, 500 * kpc),
        ("cluster (1e15 Msun, 2 Mpc)", 1e15, 2 * Mpc)]
out = {"note": __doc__.split("\n")[0], "rows": []}
for foot, a0 in A0.items():
    for name, M, R in ROWS:
        x = G * M * Msun / R ** 2 / a0
        mu = x / (1 + x)
        Lbox = 2 * R
        for mk, muK in MUK.items():
            Lmax = math.pi * math.sqrt(3 * mu) / muK
            out["rows"].append({"footing": foot, "row": name, "x_outer": x, "mu_min": mu, "box_m": Lbox,
                                "muK": mk, "Lmax_m": Lmax, "Lmax_pc": Lmax / pc, "Lmax_AU": Lmax / AU,
                                "inside": Lbox < Lmax})
json.dump(out, open("drv1_a13_window.json", "w"), indent=1)
for r in out["rows"]:
    print(f"{r['footing']:9s} | {r['row']:32s} | mu_min {r['mu_min']:.3g} | {r['muK']:36s} | "
          f"L_max {r['Lmax_pc']:.4g} pc ({r['Lmax_AU']:.4g} AU) | box {r['box_m']/pc:.4g} pc | "
          f"{'INSIDE' if r['inside'] else 'OUTSIDE'}")
