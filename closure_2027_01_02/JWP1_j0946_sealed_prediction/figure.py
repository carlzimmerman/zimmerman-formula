"""JWP1 figure: the sealed cap Q_max on lensing mass / normal mass, read from the sealed CFG667 JSON (no new numbers)."""
import json, sys; from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = Path(__file__).resolve().parent; R = H.parents[1]
S = json.loads((R / "campaign_fresh_gravity/CFG667_j0946_jwst_prereg/cfg667_predictions.json").read_text())
fig, ax = plt.subplots(figsize=(6.2, 3.9))
col = {"0.3": "#1f4e79", "0.6": "#2e8b57", "1.0": "#b8860b"}
for Rk, c in col.items():
    for foot, ls in (("canonical", "-"), ("alt", "--")):
        g = S["grid"][foot][Rk]; xs = sorted(g, key=float)
        ax.plot([float(x) for x in xs], [g[x] for x in xs], ls, color=c, lw=1.6, label=f"inside {Rk} kpc" if foot == "canonical" else None)
for name, m, rk, off in (("Vegetti+2010, 0.3 kpc", 8.763, "0.3", (-100, 7)), ("Vegetti+2010, 0.6 kpc", 9.041, "0.6", (8, 10)), ("He+2025, 1 kpc", 8.9, "1.0", (8, 6))):
    p = [v for k, v in S["points"]["canonical"].items() if abs(v["R_kpc"] - float(rk)) < 1e-9 and abs(__import__("math").log10(v["M_lens"]) - m) < 0.01][0]
    ax.plot(m, p["Q_max"], "o", color=col[rk], ms=6, mec="k", mew=0.6); ax.annotate(name, (m, p["Q_max"]), xytext=off, textcoords="offset points", fontsize=7.5)
ax.axhline(1, color="0.5", lw=0.8)
ax.set_yscale("log"); ax.set_ylim(0.95, 40); ax.set_xlim(7, 10)
ax.set_xlabel(r"lensing mass inside the radius, $\log_{10}(M_{\rm lens}/M_\odot)$"); ax.set_ylabel(r"largest $Q=M_{\rm lens}/M_{\rm normal}$ the law allows")
ax.legend(fontsize=8, frameon=False, title="solid: canonical $a_0$, dashed: alt", title_fontsize=7.5)
fig.tight_layout(); fig.savefig(H / "figure.pdf"); print("figure.pdf written")
