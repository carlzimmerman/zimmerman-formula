"""DFE1 after both programs, no votes: the listed galaxies whose tilt is known from hydrogen maps (FMX1's own fits to Gault et al.'s maps; published tilts gathered by HRC1), read with that tilt in place of the picture's.
python3 -W ignore -B dfe1_maps.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dfe1 as D, numpy as np; P = lambda s="": print(s, flush=True)
F = {int(r["name"].split()[1]): (float(r["i_med"]), float(r["i_lo"]), float(r["i_hi"])) for r in csv.DictReader(open(os.path.join(D.REPO, "closure_2026_12_09", "FMX1_controlled_hud_forward_model", "fmx1_table.csv"))) if len(r["name"].split()) == 2}; F2 = {114905: 33., 122966: 34., 219533: 42., 248945: 66., 334315: 45., 749290: 39., 242019: 70.2}
for ft in D.A0:
    t = dict(np.load(os.path.join(D.W_, f"law_{ft}.npz"))); idx = {int(a): j for j, a in enumerate(t["agc"])}; P(f"== {ft}")
    def lev(j, inc, sig=8.):
        """level that makes the width seen, at this tilt"""
        T = t["T"][0][2][j]; g = np.linspace(-.9, .4, 521); u = g + .5 * np.log10(np.maximum(1 - t["adc"][j] * sig ** 2 * 10 ** (-2 * g), .05)) + np.log10(np.sin(np.radians(inc))); return float(g[np.argmin(abs(np.interp(u, D.UG, T) - np.log10(t["W"][j])))])
    for lab, I in (("FMX1's tilts", {a: v[0] for a, v in F.items()}), ("published tilts", F2)):
        k = [a for a in I if a in idx]; o = []; miss = [a for a in I if a not in idx]
        for a in k: j = idx[a]; q = t["ba"][j]; pic = np.degrees(np.arccos(np.sqrt(np.clip((q * q - .09) / .91, 0, 1)))); o.append((lev(j, max(pic, 12)), lev(j, I[a]), pic)); P(f"   {lab:16s} AGC {a}: W50 {t['W'][j]:.0f} km/s, law edge-on {10 ** np.interp(0, D.UG, t['T'][0][2][j]):.0f}; tilt from the picture {pic:.0f}, from the map {I[a]:.0f}; level {o[-1][0]:+.2f} with the picture's, {o[-1][1]:+.2f} with the map's")
        o = np.array(o); rg = np.random.default_rng(1); b = [np.median(o[rg.integers(0, len(o), len(o))], 0) for _ in range(2000)]; P(f"   {lab}, n {len(k)} (not in the box: {miss}): middle tilt {np.median([I[a] for a in k]):.0f} by map, {np.median(o[:, 2]):.0f} by picture; middle level {np.median(o[:, 0]):+.3f} by picture, {np.median(o[:, 1]):+.3f} +- {np.std(b, 0)[1]:.3f} by map")
P(D.END)
for ft in D.A0:      # the same reading, one galaxy at a time, for all 92 listed ones with the picture's tilt
    t = D.load(ft); U, _, _ = D.groups(t); T = t["T"][0][2]; g = np.linspace(-.9, .4, 521); o = {}
    for j in np.flatnonzero(U):
        q = t["ba"][j]; pic = max(np.degrees(np.arccos(np.sqrt(np.clip((q * q - .09) / .91, 0, 1)))), 12); u = g + .5 * np.log10(np.maximum(1 - t["adc"][j] * 64 * 10 ** (-2 * g), .05)) + np.log10(np.sin(np.radians(pic))); o[int(t["agc"][j])] = float(g[np.argmin(abs(np.interp(u, D.UG, T[j]) - np.log10(t["W"][j])))])
    m = [o[a] for a in o if a in F]; r = [o[a] for a in o if a not in F]; P(f"   {ft}: middle level with the picture's tilt, one at a time: {len(m)} mapped ones in the sample {np.median(m):+.3f}; the {len(r)} not mapped {np.median(r):+.3f}")
