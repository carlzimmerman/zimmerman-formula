#!/usr/bin/env python3
"""SSC1: one friction factor C and one stopping radius per world, from the wake runs only (never from the data). K2, K3, K4.
Reads runs/*.json (0.1 kpc grid, softening 0.07 kpc), writes ssc1_calibration.json (first 15 runs)
or, for a later check with all runs, the file named. The spin J of the cluster is compared, because it falls smoothly.
  stopping radius: the smallest smoothed radius of the 3e6 Msun run of that world (it has had time to arrive), 0 if it is still sinking at the end."""
import glob, json, os, sys
import numpy as np, torch
from ssc1_fast import Fast, HERE, RR
R = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(HERE, "runs", "*.json")))]; out = {}; SOFT = 0.07; GRID = np.geomspace(0.3, 3.0, 24)
smooth = lambda y, k: np.convolve(np.pad(y, k, mode="edge"), np.ones(2 * k + 1) / (2 * k + 1), "valid")
def tracks(w, foot, q, gyr, C, stop):
    F = Fast(w, foot, torch.tensor(np.asarray(C, dtype=np.float32))[:, None], stop, bsoft=SOFT, trunc=True); vc = np.sqrt(np.interp(q["r0"], RR, F.M.g * RR)); n = len(C)
    _, _, o = F.run(np.tile([[[q["r0"], 0, 0.0]]], (n, 1, 1)), np.tile([[[0, vc * np.sqrt(1 - q["ecc"]), 0.0]]], (n, 1, 1)), np.array([q["mc"]]), gyr, dt=0.002, pair=False, keep=30); o = np.array(o)[:, :, 0]; t = (np.arange(len(o)) * 30 + 1) * 0.002 * 0.9777922
    return t, np.linalg.norm(o[..., :3], axis=2), np.linalg.norm(np.cross(o[..., :3], o[..., 3:]), axis=2)
half = lambda t, d, r0: next((float(a) for a, b in zip(t, d) if b < r0 / 2), None)
for foot in ("canonical", "alt"):
    for w in "LHS":
        A = [q for q in R if q["world"] == w and q["foot"] == foot and "masses" not in q and q["n"] == 160 and q["half"] == 8 and q["dt"] == 0.003]
        for q in A:
            if q["mc"] == 1: L = np.array(q["log"]); print(f"K2 {w} {foot}: half-mass radius {L[0, 2]:.3f} -> {L[-1, 2]:.3f} kpc in {L[-1, 0]:.1f} Gyr, inner tenth {L[0, 1]:.3f} -> {L[-1, 1]:.3f}: {'PASS' if abs(L[:, 2] / L[0, 2] - 1).max() < 0.05 else 'FAILS'}")
        Q = [q for q in A if q["mc"] > 1]
        if not Q: continue
        big = [smooth(np.array(q["log"])[:, 3], 8) for q in Q if q["mc"] == 3e6]; stop = 0.0
        if big and big[0][-1] > 0.9 * np.min(big[0]) and np.min(big[0]) < 1.0: b = big[0]; stop = float(np.min(b)) if b[-1] > b[int(0.8 * len(b))] * 0.9 else 0.0
        E = []; keepers = []
        for q in Q:
            L = np.array(q["log"]); t, d, J = tracks(w, foot, q, L[-1, 0], GRID, stop); good = smooth(L[:, 3], 8) > max(stop * 1.15, 0.3); JJ = np.array([np.interp(L[:, 0], t, J[:, i]) for i in range(len(GRID))]); E.append((((np.log(L[None, good, 4]) - np.log(JJ[:, good]))) ** 2).mean(1)); keepers.append((q, L, t, d, J))
        c = np.mean(E, 0); i = int(np.clip(c.argmin(), 1, len(GRID) - 2)); p = np.polyfit(np.log(GRID[i - 1:i + 2]), c[i - 1:i + 2], 2); C = float(np.exp(np.clip(-p[1] / 2 / p[0], np.log(GRID[i - 1]), np.log(GRID[i + 1])))); each = [float(GRID[e.argmin()]) for e in E]
        print(f"{w} {foot}: factor C = {C:.2f} (each run alone: {', '.join('%.2f' % e for e in each)}), rms in ln spin {c.min() ** .5:.3f}, stopping radius {stop:.2f} kpc" + ("" if w == "L" else f"; K3 (within 1.5 of the usual formula) {'PASS' if 1 / 1.5 <= C <= 1.5 else 'FAILS'}")); out[f"{w}_{foot}"] = dict(C=C, stop=stop, rms=float(c.min() ** .5), each=each, runs=len(Q))
        j = int(abs(np.log(GRID / C)).argmin())
        for q, L, t, d, J in keepers:
            a, b = half(L[:, 0], smooth(L[:, 3], 8), q["r0"]), half(t, smooth(d[:, j], 8), q["r0"]); k4 = "neither gets there" if a is None and b is None else ("only one gets there" if None in (a, b) else f"ratio {b / a:.2f} {'PASS' if 0.75 <= b / a <= 1.25 else 'FAILS'}")
            print(f"   m {q['mc']:.0e} r0 {q['r0']} e {q['ecc']}: spin left at the end {L[-1, 4] / L[0, 4]:.3f} simulation, {J[-1, j] / L[0, 4]:.3f} formula; radius {smooth(L[:, 3], 8)[-1]:.2f} / {smooth(d[:, j], 8)[-1]:.2f}; K4 time to half the radius: {a if a is None else round(a, 2)} / {b if b is None else round(b, 2)} Gyr, {k4}")
json.dump(out, open(os.path.join(HERE, "ssc1_calibration.json" if len(sys.argv) < 2 else sys.argv[1]), "w"), indent=1)      # with a name: a later check, the settings in use stay
