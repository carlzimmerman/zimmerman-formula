"""AGE1 bounds (DEPARTURES D2): KMS1's motion screen S = 1/(1 + (v tau / r)^2) for tau = TO = 2 pi (G M / a0^3)^(1/4) at the
DR4 pairs, the Sun's planets and Pal 4 (analytic bound, NOT KMS1's card); and the physical check of the pre-null mover
(alt, M2c / ramp / TO): the assembly times it needs for the lifted HUDs against their own colour ages and orbital times.
Run: python3 -B age1_bounds.py -> age1_bounds.out / .json. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 6.674e-11; MSUN = 1.98892e30; KPC = 3.0857e19; PC = KPC / 1e3; AU = 1.495978707e11; C = 2.99792458e8; YR = 3.15576e7; GYR = 1e9 * YR
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
L = []
def P(s=""): print(s); L.append(s)
def TO(M, a0): return 2 * math.pi * (G * M * MSUN / a0 ** 3) ** 0.25
def S(r, v, tau): return 1.0 / (1.0 + (v * tau / r) ** 2)
OUT = {}
P("AGE1 bounds (D2): KMS1's screen with tau = TO; bound, not KMS1's card. Information only; adopts nothing.")
for f, a0 in A0.items():
    o = {}
    pairs = max(S(1.0 * PC, v * 1e3, TO(m, a0)) for v in (180.0, 229.8, 280.0) for m in (0.5, 1.0, 1.5, 3.0))
    sun = max(S(r * AU, 229.8e3, TO(1.0, a0)) for r in (1.0, 1.524, 9.58, 10.0))
    pal4 = max(S(25 * PC, v * 1e3, TO(3e4, a0)) for v in (50.0, 150.0))
    o.update(S_max_DR4_pairs_r_le_1pc=pairs, S_max_sun_1_10AU=sun, S_max_pal4_r_le_25pc=pal4,
             L_v_pc_1Msun=229.8e3 * TO(1.0, a0) / PC, G2_B="FAILS (bound)" if pairs <= 1e-3 else "not bounded",
             G2_N="PASSES (bound: tau -> infinity reading)" if pairs <= 1e-3 else "not bounded",
             G6="PASSES (bound)" if pal4 <= 0.02 else "not bounded", G1_G3="phantom at the planets x <= %.1e (bound)" % sun)
    OUT[f] = o
    P(f"[{f}] TO(1 Msun) {TO(1.0, a0) / YR:.3g} yr, L_v at 229.8 km/s {o['L_v_pc_1Msun']:.0f} pc; S max: DR4 pairs (r <= 1 pc) {pairs:.1e}, "
      f"planets {sun:.1e}, Pal 4 (r <= 25 pc, v 50-150 km/s) {pal4:.1e} -> G2 (B) {o['G2_B']}, G2 (N) {o['G2_N']}, G6 {o['G6']}")

# the pre-null mover's physics
ROWS = json.load(open(os.path.join(HERE, "age1_rows.json")))
SP = [r for r in ROWS if r["group"] == "SPARC"]; HUD = [r for r in ROWS if r["group"] == "HUD"]
ss = lambda r, rid: r["Ms"] / (2 * math.pi * r["rh"] ** 2) / 10 ** np.polyval(rid, math.log10(r["Mb"]))
rid = np.polyfit(np.log10([r["Mb"] for r in SP]), np.log10([r["Ms"] / (2 * math.pi * r["rh"] ** 2) for r in SP]), 1)
med = float(np.median([ss(r, rid) for r in SP]))
MEAS = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_meas.json")))
col = {}
for m in MEAS.values():
    im = m.get("img") or {}
    if m["kind"] == "hud" and im.get("ok") and im.get("fg", 0) > 0 and im.get("fr", 0) > 0:
        col[m["name"]] = -2.5 * math.log10(im["fg"] / im["fr"]) - (3.214 - 2.165) * m["ebv"]
for f, a0 in A0.items():
    H0 = 5.79 * a0 / C; OM = 0.315; OL = 1 - OM
    tU = 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM))
    ta, x, age, torb, lifted = [], [], [], [], []
    for r in HUD:
        t = tU * min(1.0, (ss(r, rid) / med) ** 2); tau = TO(r["Mb"], a0); xx = t / tau
        fr = 1 - (-math.expm1(-xx)) / xx
        vlaw = (r["gbar"] * (0.5 + math.sqrt(0.25 + a0 / r["gbar"])) * r["R_kpc"] * KPC) ** 0.5
        to = 2 * math.pi * r["R_kpc"] * KPC / vlaw
        ta.append(t / GYR); x.append(xx); torb.append(to / GYR)
        if fr < 0.5:
            lifted.append((r["name"], t / GYR, to / GYR, col.get(r["name"])))
    cl = [c for _, _, _, c in lifted if c is not None]
    ages = [10 ** (math.log10(0.3) + c * (math.log10(10 / 0.3) / 0.6)) for c in cl]
    o = dict(n_hud_f_below_half=len(lifted), lifted_ta_med_gyr=float(np.median([l[1] for l in lifted])) if lifted else None,
             lifted_orbit_med_gyr=float(np.median([l[2] for l in lifted])) if lifted else None,
             lifted_ta_over_orbit_med=float(np.median([l[1] / l[2] for l in lifted])) if lifted else None,
             lifted_colour_age_med_gyr=float(np.median(ages)) if ages else None, lifted_colour_n=len(ages),
             all_hud_ta_med_gyr=float(np.median(ta)))
    OUT[f]["mover_M2c_ramp_TO"] = o
    P(f"[{f}] M2c / ramp / TO: {o['n_hud_f_below_half']} of {len(HUD)} HUDs have f < 0.5; their assembly time t_a median "
      f"{o['lifted_ta_med_gyr']:.3f} Gyr against their own orbital time at R_out {o['lifted_orbit_med_gyr']:.2f} Gyr "
      f"(ratio {o['lifted_ta_over_orbit_med']:.2f}) and colour age (M3 map, n {o['lifted_colour_n']}) {o['lifted_colour_age_med_gyr']:.2f} Gyr")
P("Reading: the only pre-null mover needs the lifted HUDs' baryons to have arrived within a fraction of one orbit at the "
  "radius where their width is measured, and about eight times more recently than their own stellar colours allow; "
  "a disc assembled less than one orbit ago would not show a settled HI width. Information only.")
json.dump(OUT, open(os.path.join(HERE, "age1_bounds.json"), "w"), indent=1)
open(os.path.join(HERE, "age1_bounds.out"), "w").write("\n".join(L) + "\n")
