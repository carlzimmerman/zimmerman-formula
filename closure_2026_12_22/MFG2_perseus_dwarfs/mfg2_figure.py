#!/usr/bin/env python3
"""MFG2: one figure, canonical footing: measured spread of the clusters over the galaxy's size against stellar mass, and what the best fit of each world expects (median in bins of mass). Adopts nothing."""
import json, os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import mfg2_words as m
d = json.load(open(m.DATA)); os.environ["ERR"] = "table"; err = m.errors(); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in m.S]); F = m.Fit(y, err); x = m.A("logM"); o = np.argsort(x); bins = np.array_split(o, 7)
fig, ax = plt.subplots(figsize=(7.2, 4.4)); ax.errorbar(x, np.exp(y), yerr=[np.exp(y) - np.exp(y - err), np.exp(y + err) - np.exp(y)], fmt="o", ms=4, color="0.55", ecolor="0.8", lw=1, label="59 dwarfs (Euclid, Saifollahi et al. 2025)", zorder=1)
for w, c, mk, nm in (("L", "#c44e00", "o", "L: law on stars alone"), ("E", "#e8a33d", "s", "E: the same with the outside pull"), ("H", "#1f5fa8", "^", "H: movable cold halo"), ("S", "#5fa8d3", "v", "S: stiff field")):
    P = m.forecast(w, "canonical", "base"); b = F.best(F.terms(P)); q = np.clip(b[1] @ F.X, m.QG[0], m.QG[-1]); t = m.TAU[b[2]]; z = np.linspace(-2, 2, 21); g = np.exp(-z * z / 2); e = np.array([(np.interp(np.clip(a + t * z, m.QG[0], m.QG[-1]), m.QG, p) * g).sum() / g.sum() for a, p in zip(q, P)]); ax.plot([np.median(x[k]) for k in bins], [np.exp(np.median(e[k])) for k in bins], "-", marker=mk, ms=6, color=c, lw=1.8, label=nm, zorder=3)
ax.set_yscale("log"); ax.set_yticks([0.25, 0.5, 1, 2, 4]); ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"]); ax.minorticks_off(); ax.set_xlabel("stellar mass of the galaxy, log10 (Msun)"); ax.set_ylabel("spread of the clusters / size of the galaxy"); ax.set_title("Star clusters of Perseus dwarfs: best fits of four pictures of the pull", fontsize=11, loc="left"); ax.set_ylim(0.12, 11); ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper left"); [ax.spines[s].set_visible(False) for s in ("top", "right")]
fig.tight_layout(); fig.savefig(os.path.join(m.HERE, "mfg2_figure.png"), dpi=150)
