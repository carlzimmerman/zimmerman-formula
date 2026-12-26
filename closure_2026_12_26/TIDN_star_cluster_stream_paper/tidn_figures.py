"""TIDN figures, from stored outputs only. python3 -B -W ignore tidn_figures.py [folder for .png copies] -> tidn_fig1.pdf, tidn_fig2.pdf, tidn_figures.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, os, re, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(H, "..", "TID1_does_the_tide_move_small_star_clusters"); BIG = os.path.join(H, "..", "..", "_external_data", "tid1"); INK, SOFT, GRID, BLUE, ORANGE = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230"; OUT = []
plt.rcParams.update({"font.family": "serif", "font.serif": ["CMU Serif", "DejaVu Serif"], "font.size": 8.5, "axes.edgecolor": SOFT, "axes.linewidth": .6, "xtick.color": SOFT, "ytick.color": SOFT, "axes.labelcolor": INK, "text.color": INK, "pdf.fonttype": 42})
def say(s): print(s); OUT.append(s)
def out(fig, n):
    fig.savefig(os.path.join(H, n + ".pdf"), metadata=dict(CreationDate=None))
    if len(sys.argv) > 1: fig.savefig(os.path.join(sys.argv[1], n + ".png"), dpi=220)
bare = lambda a: [a.spines[s].set_visible(False) for s in ("top", "right")]
hand, J = (json.load(open(os.path.join(H, f))) for f in ("tidn_hand.json", "tidn_slopes.json")); T, G, PC = hand["T"], 4.30091e-3, 3.0856776e13; a0 = 9.3603e-11 * PC / 1e3; M = 250.
# ---- figure 1
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.78), gridspec_kw=dict(width_ratios=[1.18, 1, 1]), constrained_layout=True); a = ax[0]; r = np.geomspace(.3, 90, 6000)
def pot(law): g = G * M / r ** 2; g = .5 * (g + np.sqrt(g * g + 4 * a0 * g)) if law else g; return np.r_[0, np.cumsum(.5 * (g[1:] + g[:-1]) * np.diff(r))]
X, Y = np.meshgrid(np.linspace(-46, 46, 921), np.linspace(-46, 46, 921)); R = np.hypot(X, Y)
for law, d, col in ((0, hand["250"]["newton"], BLUE), (1, hand["250"]["canonical"], ORANGE)):
    P = pot(law); F = np.interp(R, r, P) - .5 * T * X ** 2; top = np.interp(d, r, P) - .5 * T * d * d; F = np.where((R < .3) | (abs(X) > d * 1.0005), np.nan, F); a.contour(X, Y, F - top, [-1e-6 * abs(top)], colors=[col], linewidths=1.8, linestyles="solid", zorder=4)
best = None        # a made-up cluster of Newton's gravity that holds about 250 suns at about 200 million years: the first of the births with 650 stars that comes nearest
for f in sorted(glob.glob(os.path.join(BIG, "lib_[0-9]*.npz"))):
    z = np.load(f)
    if z["birth"][0] != 650: continue
    k = int(np.argmin(abs(z["t"] - 200))); o = z["o"][k].astype(float); c = np.zeros(3); m = z["m"]
    for q in (25., 12., 6., 4., 3., 3.): i = np.linalg.norm(o[:, :3] - c, axis=1) < q; c = (m[i, None] * o[i, :3]).sum(0) / m[i].sum()
    x = o[:, :3] - c; s = np.linalg.norm(x, axis=1); u = np.argsort(s); w = np.flatnonzero(s[u] ** 3 * T < G * np.cumsum(m[u])); held = np.cumsum(m[u])[w[-1]] if len(w) else 0.
    if best is None or abs(held - 250) < abs(best[1] - 250): best = (os.path.basename(f), held, x, z["t"][k], z["birth"])
x = best[2]; say(f"map: made-up cluster {best[0]}, {best[3]:.0f} million years old, holds {best[1]:.0f} suns; births {best[4]}; {len(x)} stars, {(np.linalg.norm(x, axis=1) > hand['250']['newton']).sum()} beyond the doors, {(abs(x[:, :2]) > 46).any(1).sum()} outside the frame")
a.plot(x[:, 0], x[:, 1], "o", ms=1.7, mfc="#8f8f8f", mec="none", zorder=2); d = hand["250"]["newton"]
for s in (-1, 1): a.annotate("", (s * (d + 9), 0), (s * (d + .5), 0), arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.6, shrinkA=0, shrinkB=0, mutation_scale=9), zorder=5)
a.set_xlim(-46, 46); a.set_ylim(-46, 46); a.set_aspect("equal"); a.set_xticks([-40, -20, 0, 20, 40]); a.set_yticks([-40, -20, 0, 20, 40]); a.set_xlabel("$\\leftarrow$ to the Galaxy's centre   (pc)"); a.set_ylabel("along the turning of the Galaxy  (pc)", labelpad=1)
lab = lambda s, xy, at, **k: a.annotate(s, xy, at, fontsize=7.5, linespacing=1.15, arrowprops=dict(arrowstyle="-", color=SOFT, lw=.6, shrinkA=1, shrinkB=1), zorder=7, **k); lab("held by Newton's\npull (250 suns)", (-3.4, -5.4), (-43, -38), va="center"); lab("held by the\ngalaxies' law", (17.5, 15.2), (9, 38.5), va="center")
a.set_title("a. How far a cluster holds its stars", fontsize=8.5, loc="left")
bins = ["0", "15", "30", "45", "60", "75"]
for a, nm, t in ((ax[1], "l", "b. Slope along the disc"), (ax[2], "b", "c. Slope out of the disc")):
    B = [J["bins"][f"{nm} {b}"] for b in bins]; g = J["growth"]; xx = np.array([b["x"] for b in B]); a.axhline(0, color=SOFT, lw=.6, zorder=1)
    n1, n2, lw = np.array([b["newton"] for b in B]) + g["newton"], np.array([b["newton2"] for b in B]) + g["newton2"], np.array([b["law"] for b in B]) + g["law"]; a.fill_between(xx, np.minimum(n1, n2), np.maximum(n1, n2), color=BLUE, alpha=.22, lw=0, zorder=2); a.plot(xx, n1, color=BLUE, lw=1.4, zorder=3); a.plot(xx, n2, color=BLUE, lw=1.4, ls=(0, (4, 2)), zorder=3); a.plot(xx, lw, color=ORANGE, lw=1.8, zorder=3)
    a.errorbar(xx - 1.1, [b["first"][0] for b in B], [b["first"][1] for b in B], fmt="o", ms=5.2, color=INK, elinewidth=1, mec="white", mew=.8, zorder=6); a.errorbar(xx + 1.6, [b["second"][0] for b in B], [b["second"][1] for b in B], fmt="s", ms=4.4, color=INK, mfc="white", elinewidth=1, mew=1, zorder=5)
    a.set_xlim(0, 90); a.set_ylim(-7, 15.5); a.set_xticks([0, 30, 60, 90]); a.set_yticks([-5, 0, 5, 10, 15]); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); bare(a); a.set_title(t, fontsize=8.5, loc="left")
ax[1].text(2, -6.55, "from the side", fontsize=7.2, color=SOFT); ax[1].text(88.5, -6.55, "end on", fontsize=7.2, color=SOFT, ha="right"); ax[1].set_ylabel("km/s per kpc", labelpad=1); fig.supxlabel("angle between the $l$ direction and the line to the centre (degrees)", x=.70, fontsize=8.5)
from matplotlib.lines import Line2D
k = [(Line2D([], [], color=INK, marker="o", ms=5.2, mec="white", lw=0), "read, first program"), (Line2D([], [], color=INK, marker="s", ms=4.4, mfc="white", lw=0), "read, second program"), (Line2D([], [], color=BLUE, lw=1.6), "Newton and the tide"), (Line2D([], [], color=ORANGE, lw=1.8), "the galaxies' law")]
ax[2].legend(*zip(*k), loc="upper right", bbox_to_anchor=(1.03, 1.03), fontsize=7.2, frameon=False, handlelength=1.6, labelspacing=.25, borderpad=0)
out(fig, "tidn_fig1")
# ---- figure 2
kn, rd = open(os.path.join(L, "tid1_flow_known.out")).read(), json.load(open(os.path.join(L, "tid1_flow_read.json"))); k2, r2 = open(os.path.join(L, "BLIND", "OUT_known.txt")).read(), open(os.path.join(L, "BLIND", "OUT_read.txt")).read(); F1 = lambda k: [float(x) for x in re.findall(rf"^  {k} +\d: F ([+-][\d.]+)", kn, re.M)]; F2 = lambda k: [float(x) for x in re.findall(rf"^{k}_\d +F ([+-][\d.]+)", k2, re.M)]
q = re.search(r"mean ([+-][\d.]+), scatter ([\d.]+), highest ([+-][\d.]+)", r2); s2 = [float(x) for x in q.groups()]; q = re.search(r"MAIN \d+ clusters: F ([+-][\d.]+) \+- ([\d.]+)", r2); f2 = [float(x) for x in q.groups()] + [float(re.search(r"total error e ([\d.]+)", r2)[1])]; f1 = [rd["main"]["b"][0], rd["main"]["d"][0], rd["main"]["e"][0]]; s1 = rd["shuffle"][:3]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 1.95), sharey=True, constrained_layout=True)
for a, (nm, tide, still, law, s, f) in zip(ax, (("first program", F1("tide"), F1("still"), F1("law"), s1, f1), ("second program", F2("tide"), F2("round"), F2("law"), s2, f2))):
    say(f"{nm}: made-up skies {len(tide)}, {len(still)}, {len(law)}; F real {f}; mixed {s}"); a.axvline(0, color=SOFT, lw=.7, zorder=1); a.axvline(1, color=SOFT, lw=.7, ls=(0, (3, 2)), zorder=1)
    for y, v, c in ((4, tide, BLUE), (3, law, ORANGE), (2, still, "#8f8f8f")): a.plot(v, [y] * len(v), "o", ms=5.4, color=c, mec="white", mew=.7, zorder=4)
    a.plot([s[0] - 2 * s[1], s[0] + 2 * s[1]], [1, 1], color="#8f8f8f", lw=4, alpha=.5, solid_capstyle="butt", zorder=3); a.plot([s[2]], [1], "|", ms=9, mew=1.6, color="#8f8f8f", zorder=4)
    a.errorbar([f[0]], [0], xerr=[f[2]], fmt="none", ecolor=INK, elinewidth=.9, zorder=4); a.errorbar([f[0]], [0], xerr=[f[1]], fmt="o", ms=6.5, color=INK, elinewidth=2.6, mec="white", mew=.8, zorder=5); a.set_xlim(-.6, 1.75); a.set_ylim(-.6, 4.6); a.set_xticks([-.5, 0, .5, 1, 1.5]); a.set_yticks([4, 3, 2, 1, 0]); a.set_yticklabels(["made-up skies: Newton and the tide", "made-up skies: the galaxies' law", "made-up skies: round, no drift", "real clusters, patterns mixed up", "the real clusters"], color=INK); a.tick_params(axis="y", length=0); a.set_title(nm, fontsize=8.5, loc="left"); a.grid(axis="x", color=GRID, lw=.5); a.set_axisbelow(True); bare(a); a.spines["left"].set_visible(False)
fig.supxlabel("strength of the drift, $F$  (0 none, 1 as Newton and the tide ask)", fontsize=8.5, x=.63); out(fig, "tidn_fig2")
open(os.path.join(H, "tidn_figures.out"), "w").write("\n".join(OUT) + "\n")
