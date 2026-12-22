#!/usr/bin/env python3
"""SSC1 figure: the 33 clusters and what each world expects (canonical, each at its best start size). kappa = 1/2 FITTED. Adopts nothing."""
import json, os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from ssc1_compare import load, HERE
d = json.load(open(os.path.join(HERE, "ssc1_data.json"))); m, R = 2 * np.array(d["L_1e5"]) * 1e5, np.array(d["R_kpc"]); fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.9), sharey=True, dpi=160); ink, mute = "#1f1f1e", "#6b6a66"
for a, (w, s, col, t, sub) in zip(ax, (("S", 1, "#257de0", "Stiff field", "fails by the rule, because of two clusters"), ("H", 1.5, "#00b894", "Cold halo that can move", "fits"), ("L", 2, "#f47230", "The law on stars alone", "fits"))):
    P = load(w, "canonical", "base")[s]; lm = np.log(P["m"]); x = np.geomspace(1.25e5, 1.5e6, 14); q = []
    for u in x: z = P["P"][abs(lm - np.log(u)) < 0.3].ravel(); z = z[z < 2] * 1.9; q.append(np.quantile(z, [0.1, 0.5, 0.9]))
    q = np.array(q); k = np.ones(3) / 3; q = np.array([np.convolve(np.pad(c, 1, mode="edge"), k, "valid") for c in q.T]).T
    a.fill_between(x, q[:, 0], q[:, 2], color=col, alpha=0.20, lw=0); a.plot(x, q[:, 1], color=col, lw=2); a.scatter(m, R, s=26, color=ink, edgecolor="white", lw=0.7, zorder=3); a.set_xscale("log"); a.set_xlim(8e4, 2.6e6); a.set_ylim(0, 4); a.set_title(t, loc="left", fontsize=11, color=ink, fontweight="bold", pad=20); a.text(0, 1.025, sub, transform=a.transAxes, fontsize=9, color=mute)
    a.set_xlabel("mass of the cluster (Suns)", fontsize=9, color=mute); a.tick_params(labelsize=8, colors=mute, length=0); a.grid(axis="y", color="#e6e5e1", lw=0.7); a.set_axisbelow(True); [a.spines[k].set_visible(False) for k in ("top", "right", "left")]; a.spines["bottom"].set_color("#c9c8c3")
ax[0].set_ylabel("distance from the centre on the sky (kpc)", fontsize=9, color=mute); ax[0].text(1.32e6, 0.42, "the two\nheaviest", fontsize=8, color=ink, linespacing=1.1)
fig.tight_layout(rect=(0, 0.045, 1, 1)); fig.text(0.055, 0.015, "Dots: the 33 bright clusters of NGC 5846-UDG1 (Bar, Danieli and Blum 2022). Line: middle value expected after 10 billion years. Band: 8 of 10 clusters.", fontsize=8, color=mute); fig.savefig(os.path.join(HERE, "ssc1_figure.png")); print("ok")
