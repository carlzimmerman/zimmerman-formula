#!/usr/bin/env python3
"""DWP1: why the wide links do not choose. For each model: true distance today, share still moving apart, rms speed at a given true distance. No real speed is read."""
from dwp1_lib import *; rng = np.random.default_rng(3)
for foot in ("canonical", "alt"):
    for m in ("L0", "L1", "B", "H", "N"):
        o = []
        for lo, hi in ((0, 30), (30, 100), (100, 250), (250, 700)):
            a, d = [], []
            for k in LINKS:
                if not lo <= k["Rp_kpc"] < hi: continue
                z = znodes(k, OPT, rng, 3000); r = np.sqrt(k["Rp_kpc"] ** 2 + z * z); lr, vr, vt, w = cloud(m, k, foot, rng, OPT); q = np.clip(np.searchsorted(lr, np.log(r)) + rng.integers(-6, 6, len(r)), 0, len(lr) - 1); a.append(np.mean(vr[q] > 0)); d.append(np.median(r))
            o.append(f"{np.mean(d):4.0f} kpc {100 * np.mean(a):3.0f}%")
        print(f"[{foot}] {m}: median true distance and share moving apart, links at 0-30, 30-100, 100-250, 250-700 kpc: " + " | ".join(o))
    for r0 in (50, 150, 300, 600):
        s = {}
        for m in ("L0", "L1", "B", "H", "N"):
            v = []
            for k in LINKS: lr, vr, vt, w = cloud(m, k, foot, rng, OPT); g = np.abs(lr - math.log(r0)) < 0.15; v.append(np.sqrt(np.average(vr[g] ** 2 + vt[g] ** 2, weights=w[g])) if g.sum() > 3 else np.nan)
            s[m] = np.nanmedian(v)
        print(f"[{foot}] speed in space at a true distance of {r0} kpc, median link: " + ", ".join(f"{m} {x:.0f}" for m, x in s.items()) + " km/s")
    for m in ("L0", "L1", "B", "H", "N"):
        v = [np.mean(speeds(m, k, foot, rng, OPT) ** 2) for k in LINKS]; print(f"[{foot}] {m}: spread along the line of sight, orbits only, no errors: " + ", ".join(f"{math.sqrt(np.mean([x for x, k in zip(v, LINKS) if lo <= k['Rp_kpc'] < hi])):.0f}" for lo, hi in ((0, 30), (30, 100), (100, 250), (250, 700))) + " km/s")
