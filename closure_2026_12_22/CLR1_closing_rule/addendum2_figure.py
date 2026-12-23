"""CLR1 addendum 2, picture: what speaks against the clock that is soft where it is held, at each stiffness, without any lone pair.
  python3 -W ignore -B addendum2_figure.py -> addendum2_figure.png   (from ../KWH2_light_on_a_second_sky/kwh2_sum.json and ../KWH3_clusters_by_light/kwh3_outer.json)
Light of lone galaxies on both skies. "Plain errors": one degree of freedom for each test. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, math; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); Q = json.load(open(UP + "/KWH2_light_on_a_second_sky/kwh2_sum.json")); O = json.load(open(UP + "/KWH3_clusters_by_light/kwh3_outer.json"))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D; from scipy.stats import norm, chi2
def nsig(x2, k): p = chi2.logsf(x2, k) - math.log(2); return max(0., float(norm.isf(math.exp(p)))) if p > -600 else math.sqrt(-2 * p)
INK, SOFT, GRID, BLUE, ORANGE, AQUA = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230", "#00b894"; plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"]})
fig, ax = plt.subplots(1, 2, figsize=(13.2, 6.1), dpi=150, sharey=True); fig.subplots_adjust(left=.055, right=.985, top=.75, bottom=.17, wspace=.06)
for a, f in zip(ax, ("canonical", "alt")):
    T = Q[f]["table"]; M = sorted({q["mu"] for q in T}); best = {m: min((q for q in T if q["mu"] == m), key=lambda q: q["x"]) for m in M}
    rest = {m: min(nsig(q["light"] ** 2 + q["other"] ** 2, 3) for q in T if q["mu"] == m) for m in M}; tot = {m: nsig(best[m]["x"] ** 2, 5) for m in M}; key = lambda q: "light|1|%s|%g|%g" % (f, q["th"], q["mu"])
    six = {m: min(nsig(q["x"] ** 2 + O[key(q)]["C"] ** 2, 6) for q in T if q["mu"] == m and key(q) in O) for m in M if any(q["mu"] == m and key(q) in O for q in T)}
    a.axhspan(0, 3, color="#f4f4f4", lw=0); a.axhline(5, color=INK, lw=1, ls=(0, (4, 3)))
    for v, c, lw in ((rest, BLUE, 2.2), ({m: best[m]["bullet"] for m in M}, ORANGE, 2.2), ({m: best[m]["mw"] for m in M}, AQUA, 2.2), (tot, INK, 3.6)): a.plot(M, [v[m] for m in M], color=c, lw=lw, marker="o", ms=8, mec="white", mew=1.6, zorder=4 if c == INK else 3, solid_capstyle="round")
    k = sorted(six); a.plot(k, [six[m] for m in k], color=INK, lw=1.8, ls=(0, (3, 2)), marker="o", ms=8, mfc="white", mec=INK, mew=1.8, zorder=5)
    b, c = min(M, key=lambda m: tot[m]), min(k, key=lambda m: six[m]); [a.text(10.45, y, t, fontsize=11.5, color=INK, ha="right", va="center") for y, t in ((14.6, "least, all together: %.2f, at %g per Mpc" % (tot[b], b)), (13.5, "least, with both kinds of clusters: %.2f, at %g per Mpc" % (six[c], c)))]
    print(f, "all together", {m: round(tot[m], 2) for m in M}, "with both kinds of clusters", {m: round(six[m], 2) for m in k}, "light, clusters, rotation", {m: round(rest[m], 2) for m in M})
    a.set_xscale("log"); a.set_xticks(M); a.set_xticklabels(["%g" % m for m in M], fontsize=11); a.minorticks_off(); a.set_xlim(3.3, 10.6); a.set_ylim(0, 16.5); a.set_title(f, loc="left", fontsize=13, color=INK, pad=8); a.grid(axis="y", color=GRID, lw=.8); a.set_axisbelow(True); a.tick_params(length=0, labelsize=11, colors=SOFT); [a.spines[s].set_visible(False) for s in ("top", "right", "left")]; a.spines["bottom"].set_color("#bbbbbb"); a.set_xlabel("stiffness of the clock, per Mpc  (higher = smaller halos)", fontsize=11.5, color=SOFT)
    a.text(3.36, 5.14, "5: shut from here up", fontsize=10.5, color=INK, va="bottom", ha="left"); a.text(3.36, 2.42, "below 3: open", fontsize=10.5, color=SOFT)
ax[0].set_ylabel("errors against the clock", fontsize=11.5, color=SOFT)
for u, s, c, k in ((.06, "light of lone galaxies, clusters by gas, rotation curves", BLUE, 1), (.372, "the Bullet, kindest pass", ORANGE, 1), (.527, "the Milky Way", AQUA, 1), (.63, "all together", INK, 1), (.728, "all, and clusters by light bending", INK, 0)): fig.add_artist(Line2D([u], [.86], marker="o", ms=8, mfc=c if k else "white", mec="white" if k else c, mew=1.8, ls="none")); fig.text(u + .01, .86, s, fontsize=11.5, color=INK, va="center")
fig.text(.055, .945, "No stiffness suits every test. At its best place the last candidate stands close to the line of shut", fontsize=15.5, color=INK, weight="bold")
fig.text(.055, .035, "The clock that is soft only where it holds a halo; light of lone galaxies on two skies; no lone pair counted; after the fact, no vote. At each stiffness the kindest of all settings and passes.", fontsize=10.5, color=SOFT)
fig.savefig(H + "/addendum2_figure.png", facecolor="white"); print("written")
