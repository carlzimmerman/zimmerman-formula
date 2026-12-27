"""SMD3: the WALLABY pilot discs no gas-share lane has read: last release of each model, flag 0 or 1, tilt 30 to 85, 3 or more rings, away from the Milky Way's plane, neither in RGO1's ring store nor on SMD1's list. No speed is read here.
python3 -B smd3_list.py -> smd3_targets.csv      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import csv, os, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); E = os.path.join(REPO, "..", "_external_data", "wallaby_dr2"); num = lambda s: [float(x) for x in s.strip("[] ").split(",") if x.strip()]
S = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_source_catalogue.csv")))}; K = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_kinematic_catalogue.csv")))}
used = {str(x) for x in np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True)["name"]} | {r["name"] for r in csv.DictReader(open(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_targets.csv")))}; out = []
for n, r in sorted(K.items()):
    s = S[n]; f = float(s["f_sum_corr"] or s["f_sum"]); D = float(r["Vsys_model"]) / 70.; M = 1.33 * 49.7 * f * D * D; R = num(r["Rad"])
    if n not in used and 30 <= float(r["Inc_model"]) <= 85 and len(R) >= 3 and float(r["QFlag_model"]) in (0, 1) and not r["team_release_kin"].startswith(("Norma", "Vela")): out.append([n, r["RA_model"], r["DEC_model"], "%.1f" % R[-1], "%.2f" % max(.3, 4.5 * R[-1] / 256), "%.2f" % D, "%.3f" % math.log10(M), r["team_release_kin"]])
w = csv.writer(open(os.path.join(H, "smd3_targets.csv"), "w")); w.writerow("name ra dec last_arcsec pixscale D_vsys70 log_gas release".split()); w.writerows(out); print(len(out), "discs")
