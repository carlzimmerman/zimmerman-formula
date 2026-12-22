#!/usr/bin/env python3
"""LDR3 halo-line check: how far the star masses of the published relations sit from DESI's scale, by number: the same number of galaxies per volume must lie above both masses. Published count: Li & White 2009 (arXiv 0901.0706) Table 1, SDSS, Blanton & Roweis (kcorrect) masses, h^-2; the lane's side: UniverseMachine's galaxies on DESI's scale. MPA/JHU masses lie 0.07 to 0.11 dex above kcorrect ones (Mandelbaum et al. 2016 Table 1; Li & White appendix A). python3 -W ignore -B hl_scale.py -> hl_scale.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; HC = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HC))
from ldr3_core import *; import wfi2_lib as W2, ldr1_a4 as A4
c, p, h = data(); raw = W2.cat(); raw[3] = h["lmD"]; W2.cat = lambda: raw; W2.AREA = float(AREA3); A4.lower(W2, AREA3); g = W2.simcat(); lm = W2.remap(np.log10(g["obs_sm"].astype(float)), W2.scales(g)["far"]); x = np.arange(9.4, 12.6, .001); H = np.log10(.7)
f = lambda m, P, a, M: np.log(10) * P * 10 ** ((m - M) * (a + 1)) * np.exp(-10 ** (m - M)); hx = x + 2 * H; phi = np.where(hx < 9.33, f(hx, .0146, -1.13, 9.61), np.where(hx < 10.67, f(hx, .0132, -.90, 10.37), f(hx, .0044, -1.99, 10.71))); n = np.cumsum(phi[::-1])[::-1] * .001 * .7 ** 3; O = [__doc__.split("python3")[0]]
for lab, k in (("h of the box as it is", (250 / .678) ** 3), ("box in h = 0.7 units", (250 / .7) ** 3)):
    s = np.sort(lm); O.append(f"{lab}: DESI scale less kcorrect, at DESI star mass " + ", ".join(f"{m:g}: {m - np.interp(-np.log10((len(s) - np.searchsorted(s, m)) / k), -np.log10(n), x):+.3f}" for m in (10.3, 10.6, 11., 11.2, 11.4, 11.6)))
print("\n".join(O)); open(os.path.join(HC, "hl_scale.out"), "w").write("\n".join(O) + "\n")
