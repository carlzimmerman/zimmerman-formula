"""OCLN figures, from stored outputs only.  python3 -B -W ignore ocln_figures.py -> ocln_fig1.pdf, ocln_fig2.pdf (and .png to look at, in the folder given as first argument)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, re, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); LOS = os.path.join(H, "..", "OCL2_clusters_along_the_line_of_sight"); INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "serif", "font.serif": ["CMU Serif", "DejaVu Serif"], "font.size": 8.5, "axes.edgecolor": SOFT, "axes.linewidth": .6, "xtick.color": SOFT, "ytick.color": SOFT, "axes.labelcolor": INK, "text.color": INK, "pdf.fonttype": 42})
def out(fig, n):
    fig.savefig(os.path.join(H, n + ".pdf"), metadata=dict(CreationDate=None))
    if len(sys.argv) > 1: fig.savefig(os.path.join(sys.argv[1], n + ".png"), dpi=170)
z = np.load(os.path.join(H, "ocln_points_totals.npz")); gd = 1.2e-10; rar = lambda gn: gn / (1 - np.exp(-np.sqrt(gn / gd))); x = np.geomspace(6e-14, 4e-11, 200)
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.75), sharey=True, constrained_layout=True)
for a, k, c, t in ((ax[0], "cat", "#257de0", "a. Listed speeds"), (ax[1], "mid", "#00b894", "b. The middle star,\nonly its error taken off"), (ax[2], "own", "#f47230", "c. Doubles and strays\nmodelled, taken out")):
    a.loglog(x, rar(x), "-", color=INK, lw=1.5, zorder=3); a.loglog(x, x, "--", color=INK, lw=1.1, zorder=3); a.plot(z["gb"], z[k], "o", ms=3.5, mfc=c, mec="white", mew=.4, alpha=.85, zorder=2); a.set_title(t, fontsize=8.5, loc="left", color=INK, linespacing=1.15); a.grid(color=GRID, lw=.5, zorder=0); a.set_axisbelow(True); a.set_xlim(x[0], x[-1]); a.set_ylim(4e-14, 3e-9); [a.spines[s].set_visible(False) for s in ("top", "right")]
    q = np.quantile(z["gb"], np.linspace(0, 1, 6)); m = np.array([(np.median(z["gb"][(z["gb"] >= u) & (z["gb"] <= v)]), np.median(z[k][(z["gb"] >= u) & (z["gb"] <= v)])) for u, v in zip(q[:-1], q[1:])]); a.plot(*m.T, "D", ms=5.5, mfc=INK, mec="white", mew=.9, zorder=5)
    a.annotate("relation", (1.3e-13, rar(1.3e-13)), (8e-14, 5e-11), fontsize=7.5, arrowprops=dict(arrowstyle="-", color=SOFT, lw=.7)); a.annotate("Newton", (1.5e-13, 1.5e-13), (3e-13, 6e-14), fontsize=7.5, arrowprops=dict(arrowstyle="-", color=SOFT, lw=.7))
ax[1].set_xlabel("pull of the visible stars, $GM/2R^2$  (m s$^{-2}$)"); ax[0].set_ylabel("pull asked for by the speeds,\n$3\\sigma^2/R$  (m s$^{-2}$)")
print("points outside the frame", [int(((z[k] < 4e-14) | (z[k] > 3e-9) | (z["gb"] < x[0]) | (z["gb"] > x[-1])).sum()) for k in ("cat", "mid", "own")]); out(fig, "ocln_fig1")
R = {1.: [], .5: []}
for l in open(os.path.join(LOS, "ocl2_mock_random.out")):
    q = re.search(r"put in A ([\d.]+), errors x.*log ratio law/half ([+-][\d.]+)", l)
    if q: R[float(q[1])].append(float(q[2]))
real = [float(re.search(r"^MAIN.*law against OCL1's speed ([+-][\d.]+)", open(os.path.join(LOS, f"ocl2_main_{f}.out")).read(), re.M)[1]) for f in ("canonical", "alt")]; print({k: (len(v), sum(np.array(v) <= -2)) for k, v in R.items()}, real); assert len(R[1.]) == len(R[.5]) == 100
fig, a = plt.subplots(figsize=(5.6, 2.75), constrained_layout=True); b = np.arange(-11, 11.1, 1.)
for A, c, n, x0, h_ in ((.5, "#6a4ce2", "made-up clusters\nat the slow speed", -10.6, 15.5), (1., "#00b894", "made-up clusters\non the relation", 6.3, 15.5)): h, _ = np.histogram(R[A], b); print(A, h); a.stairs(h, b, fill=True, color=c, alpha=.28); a.stairs(h, b, color=c, lw=1.8); a.plot([x0], [h_ + 2.6], "s", color=c, ms=5); a.text(x0 + .4, h_, n, fontsize=8, linespacing=1.15)
a.set_ylim(0, 30); a.vlines(real, 0, 23, color=INK, lw=1.6); a.text(np.mean(real), 23.6, "the real clusters\n(two values of $a_0$)", ha="center", fontsize=8, linespacing=1.15); a.vlines(-2, 0, 21, color=SOFT, lw=1.2, ls=":"); a.text(-1.8, 19.4, "line set\nbeforehand", fontsize=7.5, color=SOFT, linespacing=1.1, va="center"); a.set_xticks(range(-10, 11, 2)); a.set_xlabel("score $S$: natural log of the odds, relation against slow speed"); a.set_ylabel("made-up samples"); a.set_xlim(-11, 11); a.grid(axis="y", color=GRID, lw=.5); a.set_axisbelow(True); [a.spines[s].set_visible(False) for s in ("top", "right")]; out(fig, "ocln_fig2")
