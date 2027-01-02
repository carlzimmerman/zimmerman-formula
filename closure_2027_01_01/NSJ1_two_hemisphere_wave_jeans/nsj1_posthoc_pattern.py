#!/usr/bin/env python3
"""NSJ1, POST_HOC information (DEPARTURES D2): the calibrated bending mock (family A, seed 11, V0 2 and 4 km/s, 0.3 Gyr)
against the data's north/south count ratio and bending velocity in 0.1-0.4 kpc. Cannot turn a word.
    python3 -I -B nsj1_posthoc_pattern.py  -> nsj1_posthoc_pattern.out"""
import os, sys, json, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location("nsj1", os.path.join(HERE, "nsj1.py")); m = importlib.util.module_from_spec(s)
sys.modules["nsj1"] = m; sys.argv = ["x", "none"]; s.loader.exec_module(m)
cfg = dict(m.BASE); sel = slice(4, 16); out = []
for V0 in (2.0, 4.0):
    S = m.make_mock(300.0, 0.2, 11, cfg, ("bend", V0, 0.3))
    mN = m.hemi_moments(S, cfg, "north"); mS = m.hemi_moments(S, cfg, "south")
    b = 0.5 * (mN["m1"] - mS["m1"])[sel]
    out.append(f"mock V0 {V0}: N/S count ratio {np.round(mN['Nd'][sel] / mS['Nd'][sel], 3).tolist()}; m1_bend rms {np.sqrt(np.mean(b ** 2)):.2f} km/s")
L = [l for l in open(os.path.join(HERE, "nsj1.out")) if l.startswith("      0.")][sel]
N = np.array([float(l.split("|")[1].split()[0]) for l in L]); Sd = np.array([float(l.split("|")[2].split()[0]) for l in L])
bd = np.array([float(l.split("|")[3].split()[1]) for l in L])
out.append(f"data: N/S count ratio {np.round(N / Sd, 3).tolist()}; m1_bend rms {np.sqrt(np.mean(bd ** 2)):.2f} km/s")
print("\n".join(out)); open(os.path.join(HERE, "nsj1_posthoc_pattern.out"), "w").write("\n".join(out) + "\n")
