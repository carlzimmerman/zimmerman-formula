#!/usr/bin/env python3
"""MFG1 figure: share of clusters seen inside a given distance, light, middle and heavy clusters, against the three worlds at their best start size.
  python3 -B mfg_figure.py mfg_sample.json canonical        writes mfg_figure.png. Only clusters beyond 0.15 effective radii. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import mfg_compare as mc
sample = json.load(open(os.path.join(mc.HERE, sys.argv[1]))); foot = sys.argv[2]; out, t, idx = mc.verdict(sample, foot, show=False); J = np.arange(t.n); x = np.exp(t.x); g = np.geomspace(0.15, 12, 200)
INK, GREY = "#191919", "#666666"; COL = dict(L="#257de0", H="#f47230", S="#00b894"); NAME = dict(L="law on stars alone", H="movable halo", S="stiff field"); plt.rcParams.update({"font.family": "Helvetica Neue", "font.size": 11, "text.color": INK, "axes.edgecolor": "#c2c2c2", "xtick.color": GREY, "ytick.color": GREY})
fig, ax = plt.subplots(1, 3, figsize=(11, 4.1), sharey=True); fig.subplots_adjust(left=0.07, right=0.985, top=0.76, bottom=0.15, wspace=0.07)
for b, (a, nm) in enumerate(zip(ax, ("Light: below 150,000 Suns", "Middle: to 400,000 Suns", "Heavy: above 400,000 Suns"))):
    j = np.flatnonzero(t.mb == b)
    for w in "SHL":
        p = np.exp(t.T[w][:, out["detail"][w]["k"]]); y = np.mean([np.interp(g, x[i], np.cumsum(p[i]) / p[i].sum()) for i in j], 0); a.plot(g, y, color=COL[w], lw=2, label=NAME[w], solid_capstyle="round", zorder=2)
    d = np.sort(x[j, idx[j]]); a.step(np.r_[0.15, d, 12], np.r_[0, np.arange(1, len(d) + 1) / len(d), 1], where="post", color=INK, lw=2.4, label="real clusters", zorder=3)
    a.set_xscale("log"); a.set_xlim(0.15, 12); a.set_ylim(0, 1.02); a.set_xticks([0.2, 0.5, 1, 2, 5, 10]); a.set_xticklabels(["0.2", "0.5", "1", "2", "5", "10"]); a.minorticks_off(); a.grid(color="#e7e7e7", lw=0.7); a.set_axisbelow(True); a.tick_params(length=0); a.set_title(f"{nm} ({len(j)} clusters)", fontsize=11, loc="left", color=INK, pad=6)
    for s in ("top", "right", "left"): a.spines[s].set_visible(False)
ax[0].set_ylabel("share of clusters inside this distance", color=GREY); ax[1].set_xlabel("distance from the galaxy's centre on the sky, in half-light radii", color=GREY); ax[0].set_yticks([0, 0.25, 0.5, 0.75, 1]); ax[0].set_yticklabels(["0", "25%", "50%", "75%", "100%"])
h, l = ax[0].get_legend_handles_labels(); fig.legend(h[::-1], l[::-1], loc="upper left", bbox_to_anchor=(0.062, 0.915), ncol=4, frameon=False, fontsize=10.5, handlelength=1.6, columnspacing=1.8)
fig.text(0.07, 0.94, f"Have star clusters sunk in faint galaxies? {t.n} clusters in {len(set(t.gal))} galaxies ({foot} footing)", fontsize=13.5, weight="bold"); fig.savefig(os.path.join(mc.HERE, "mfg_figure.png"), dpi=170); print("written")
