"""CXC4 picture: two halos in the Bullet's scene, once as the clock that is soft where it is held, once as streams that cross.
  python3 -W ignore -B cxc4_figure.py run    the two cases once more with their maps kept (start speeds from the stored cases)
  python3 -W ignore -B cxc4_figure.py draw   writes cxc4_figure.png
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import cxc4 as Q
PAN = (("mu5_th0.5_canonical_b300_v2700", "The clock lone galaxies would allow: mass stays with the gas"), ("twin_b300", "Crossing streams: mass goes with the galaxies"))
if sys.argv[1] == "run":
    for n, _ in PAN:
        o = json.load(open(Q.BIG + "/cases/%s.json" % n)); q = min(o["reads"], key=lambda q: abs(q["v"] - 2700)); r = Q.one(o["set"], q["vf"]); S = r["S"]; w, tot = Q.look(S); g = S.fl[-1][0][:S.N].reshape(S.sh).astype(float)
        np.savez_compressed(Q.BIG + "/figure_%s.npz" % n, mass=tot.astype(np.float32), xray=((g * g).sum(2) * S.dx).astype(np.float32), gal=np.array(w["gal"]), gas=np.array(w["gas"]), dx=S.dx, k=np.array(w["maps"]["50"]["k"]), v=1000 * r["v"], sep=1000 * r["sep"]); print(n, "again: %.0f km/s, %.0f kpc; stored %.0f km/s; mass at galaxies less gas %+.2f %+.2f" % (1000 * r["v"], 1000 * r["sep"], q["v"], (w["maps"]["50"]["k"][0] - w["maps"]["50"]["k"][2]) / 31, (w["maps"]["50"]["k"][1] - w["maps"]["50"]["k"][3]) / 31), flush=True)
    sys.exit()
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.colors import LinearSegmentedColormap; from scipy.ndimage import gaussian_filter
INK, SOFT, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"; CM = LinearSegmentedColormap.from_list("one_hue", ["#ffffff", "#d6e6fa", "#9cc4f3", "#5a9ee9", "#257de0", "#1557a8", "#0b3266"]); plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"], "text.color": INK, "axes.labelcolor": INK, "xtick.color": SOFT, "ytick.color": INK})
fig = plt.figure(figsize=(13.6, 5.2), dpi=150); fig.patch.set_facecolor("white"); ax = [fig.add_axes([.015 + .35 * i, .10, .33, .72]) for i in range(2)]; ab = fig.add_axes([.815, .17, .17, .56]); Z = []
for n, _ in PAN: z = np.load(Q.BIG + "/figure_%s.npz" % n); dx = float(z["dx"]); Z.append((gaussian_filter(z["mass"].astype(float), .05 / dx) / 31, gaussian_filter(z["xray"].astype(float), .05 / dx), z["gal"], z["k"] / 31, dx, float(z["v"])))
top = max(z[0].max() for z in Z)
for a, (n, title), (m, x, gal, k, dx, v) in zip(ax, PAN, Z):
    e = [-m.shape[0] / 2 * dx, m.shape[0] / 2 * dx, -m.shape[1] / 2 * dx, m.shape[1] / 2 * dx]; c = .5 * (gal[0] + gal[1]); a.imshow(m.T, origin="lower", extent=e, cmap=CM, vmin=0, vmax=top, interpolation="bilinear"); X = (np.arange(m.shape[0]) + .5 - m.shape[0] / 2) * dx; Y = (np.arange(m.shape[1]) + .5 - m.shape[1] / 2) * dx
    a.contour(X, Y, x.T, levels=[x.max() * q for q in (.12, .4, .75)], colors=ORANGE, linewidths=1.6); a.scatter(gal[:, 0], gal[:, 1], s=95, facecolor="white", edgecolor=INK, linewidth=1.8, zorder=5); a.set_xlim(c[0] - .8, c[0] + .8); a.set_ylim(c[1] - .56, c[1] + .56); a.set_xticks([]); a.set_yticks([]); [s.set_visible(False) for s in a.spines.values()]; a.plot([c[0] - .72, c[0] - .22], [c[1] - .47] * 2, color=INK, lw=2); a.text(c[0] - .47, c[1] - .445, "500 kpc", ha="center", va="bottom", fontsize=10, color=INK); a.set_title(title, fontsize=11.5, loc="left", pad=8, color=INK, fontweight="bold")
fig.text(.015, .045, "Computed, not observed. White circles: central galaxies. Orange: hot gas in X-rays. Blue: all mass, as lensing would show it. Clock: 5 per Mpc, canonical. Measured: Clowe et al. 2006.", fontsize=10.5, color=SOFT); fig.text(.015, .93, "Two clusters after they flew through each other, in the scene of the Bullet Cluster: galaxies 721 kpc apart", fontsize=14, color=INK, fontweight="bold")
d = [(z[3][0] - z[3][2], z[3][1] - z[3][3]) for z in Z]; rows = [("Measured, big half", .31, .085, INK), ("Crossing streams", d[1][0], 0, BLUE), ("The clock", d[0][0], 0, BLUE), None, ("Measured, small half", .18, .078, INK), ("Crossing streams", d[1][1], 0, BLUE), ("The clock", d[0][1], 0, BLUE)]; ab.axvline(0, color="#b5b5b5", lw=1); lab = []
for y, r in enumerate(rows):
    if r: ab.errorbar(r[1], -y, xerr=r[2] or None, fmt="o", ms=9, color=r[3], capsize=0, lw=2, mec="white", mew=1.); ab.text(r[1], -y + .3, "%+.2f" % r[1], ha="center", va="bottom", fontsize=9.5, color=INK); lab.append((-y, r[0]))
ab.set_yticks([q for q, _ in lab]); ab.set_yticklabels([t for _, t in lab], fontsize=10.5); ab.set_ylim(-6.7, .9); ab.set_xlim(-.9, .9); ab.tick_params(axis="y", length=0); ab.tick_params(axis="x", labelsize=9.5); [ab.spines[s].set_visible(False) for s in ("top", "right", "left")]; ab.spines["bottom"].set_color("#b5b5b5"); ab.set_title("Mass at galaxy minus mass at gas", fontsize=11.5, loc="left", pad=8, x=-.5, color=INK, fontweight="bold"); ab.set_xlabel("in units of 3.1e9 Msun per square kpc", fontsize=9.5, color=SOFT)
fig.savefig(H + "/cxc4_figure.png", facecolor="white"); print("written; speeds %.0f and %.0f km/s; differences: clock %+.2f %+.2f, streams %+.2f %+.2f" % (Z[0][5], Z[1][5], *d[0], *d[1]))
