"""SMD1: the WALLABY discs to weigh: last release of each model, flag 0 or 1, tilt from 35, 3 or more rings, gas (1.33 times hydrogen) below 5e9 suns, not in the ring store of RGO1, away from the Milky Way's plane. No speed is read here.
python3 -B smd1_list.py -> smd1_targets.csv      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import csv, os, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); E = os.path.join(REPO, "..", "_external_data", "wallaby_dr2")
S = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_source_catalogue.csv")))}; used = {str(x) for x in np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True)["name"]}; last = {}; out = []
for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_kinematic_catalogue.csv"))): last[r["name"]] = r
num = lambda s: [float(x) for x in s.strip("[] ").split(",") if x.strip()]
for n, r in sorted(last.items()):
    s = S.get(n); f = 1. if not s else float(s["f_sum_corr"] or s["f_sum"]); z = 1420.40575177e6 / float(r["freq"]); D = float(r["Vsys_model"]) / 70.; M = 1.33 * 49.7 * f * D * D; R = num(r["Rad"])
    if s and n not in used and M < 5e9 and float(r["Inc_model"]) >= 35 and len(R) >= 3 and float(r["QFlag_model"]) in (0, 1) and not r["team_release_kin"].startswith(("Norma", "Vela")): out.append([n, r["RA_model"], r["DEC_model"], "%.1f" % R[-1], "%.2f" % max(.3, 4.5 * R[-1] / 256), "%.2f" % D, "%.3f" % math.log10(M), r["team_release_kin"]])
w = csv.writer(open(os.path.join(H, "smd1_targets.csv"), "w")); w.writerow("name ra dec last_arcsec pixscale D_vsys70 log_gas release".split()); w.writerows(out); print(len(out), "discs")
