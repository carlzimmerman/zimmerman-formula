#!/usr/bin/env python3
"""MBF3 figures: f(w) at 10 Gyr per reading (canonical, mu_K 0, point mass), and the stripping front r_strip(t)."""
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
runs = [json.load(open(p)) for p in glob.glob(os.path.join(HERE, "runs", "*.json")) if not p.endswith("_MUTATE.json")]
STY = {"held2": ("#1f77b4", "multi-stream (held start)"), "held1": ("#d62728", "single-stream clock HJ (held start)"),
       "held1m": ("#2ca02c", "single-stream sticky momentum (held start)"), "unheld": ("#7f7f7f", "unheld start")}

fig, axes = plt.subplots(2, 2, figsize=(9, 6.5), sharex=True, sharey=True)
for i, M in enumerate([1e10, 1e11]):
    for j, r in enumerate(["30.0", "100.0"]):
        ax = axes[i, j]
        for st, (col, lab) in STY.items():
            pts = sorted((d["args"]["w"], d["final"]["f"][r]["avg"]) for d in runs
                         if d["args"]["M"] == M and d["args"]["start"] == st and d["args"]["footing"] == "canonical"
                         and d["args"]["muK"] == 0 and d["args"]["res"] == "lo" and d["args"]["rout"] == 20000
                         and d["args"]["body"] == "point" and not d["args"]["gext_a0"] and not d["args"].get("tagx")
                         and r in d["final"]["f"])
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], "o-", color=col, label=lab, ms=3)
        ax.axhline(0.9, ls=":", c="k", lw=0.8)
        ax.axhline(0.5, ls="--", c="k", lw=0.8)
        ax.set_title(f"M = {M:.0e} Msun, r = {r[:-2]} kpc (canonical, 10 Gyr)", fontsize=9)
        ax.set_ylim(-0.3, 1.5)
        if i == 1:
            ax.set_xlabel("w (km/s)")
        if j == 0:
            ax.set_ylabel("f (direction-averaged)")
axes[0, 0].legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "mbf3_f_vs_w.png"), dpi=90)

fig, ax = plt.subplots(figsize=(6, 4))
for d in runs:
    a = d["args"]
    if a["start"] != "held1" or a["footing"] != "canonical" or a["muK"] != 0 or a["res"] != "lo" or a["gext_a0"]:
        continue
    if a["body"] != "point" or a["w"] not in (46, 230, 600, 1000) or a["rout"] != 20000:
        continue
    ts = [s["t"] for s in d["series"] if s.get("r_strip_up")]
    rs = [s["r_strip_up"] for s in d["series"] if s.get("r_strip_up")]
    ls = "-" if a["M"] == 1e11 else "--"
    lab = f"{a['M']:.0e}, {a['w']:g} km/s" + (" (r_eq 300)" if a.get("tagx") else "")
    ax.semilogy(ts, rs, ls, label=lab)
ax.set_xlabel("t (Gyr)")
ax.set_ylabel("stripped front on the upstream axis (kpc)")
ax.legend(fontsize=6)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "mbf3_front.png"), dpi=90)
print("figures written")
