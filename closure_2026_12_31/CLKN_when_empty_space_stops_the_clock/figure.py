"""CLKN: the figure.  Numbers from figure_data.json (figure_data.py)."""
import json, numpy as np, matplotlib; matplotlib.use("pdf"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"], "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "axes.edgecolor": "#b5b5b5", "axes.linewidth": .7, "xtick.color": "#b5b5b5", "ytick.color": "#b5b5b5", "xtick.labelcolor": "#666666", "ytick.labelcolor": "#666666", "axes.labelcolor": "#191919"})
BLUE, ORANGE, AQUA, VIOLET, INK, SOFT = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#191919", "#666666"
D = json.load(open("figure_data.json")); r = np.array(D["r"])
f, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.95), gridspec_kw=dict(width_ratios=[1, 1.08]))
# (a) flat space, exact
m = np.linspace(0, 3.75, 50)
a.fill_between(m, m, 3.75, color="#f4f4f4", lw=0, zorder=0)
a.plot(m, m, color="#9a9a9a", lw=1.2, zorder=1)
for T in (1, 2, 3):
    h = np.array(D["hang"][str(T)]); a.plot(r, 0*r+T, color=BLUE, lw=1.8, zorder=3, solid_capstyle="round"); a.plot(r, h, color=ORANGE, lw=1.8, zorder=2, solid_capstyle="round")
a.plot([0], [0], "o", color=INK, ms=6, zorder=5, clip_on=False, mec="white", mew=1.2)
a.set_xlim(0, 6); a.set_ylim(0, 3.75); a.set_xticks(range(0, 7, 2)); a.set_yticks(range(0, 4))
a.set_xlabel("distance from the event (light seconds)"); a.set_ylabel("time (seconds)")
a.annotate("singular event", (0.06, 0.05), (.85, .16), fontsize=7.5, color=INK, va="center", arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=.6, shrinkB=4))
a.text(3.42, 3.55, "its first light", fontsize=7.5, color=SOFT, ha="right", va="center")
a.text(4.0, 3.36, "even, no pull:\nlargest volume", fontsize=7.5, color=INK, va="center")
a.annotate("even, but hangs on the event", (3.3, float(np.interp(3.3, r, D["hang"]["3"]))), (3.05, 1.42), fontsize=7.5, color=INK, va="center", ha="left", arrowprops=dict(arrowstyle="-", color="#9a9a9a", lw=.6, shrinkB=2))
a.set_title("(a) Evenness alone leaves two slices", loc="left", fontsize=8.5, color=INK)
# (b) the centre's clock
h, g = np.array(D["hole"]), np.array(D["light"]); Tp = D["light_Tp"]
h = h[h[:, 0] >= 0]; g = g[g[:, 0] >= 0]
b.plot(h[:, 0], h[:, 1], color=VIOLET, lw=1.8, zorder=3, solid_capstyle="round")
b.plot(np.append(g[:, 0], Tp), np.append(g[:, 1], 1e-9), color=AQUA, lw=1.8, zorder=4)
b.set_yscale("log"); b.set_xlim(0, 32); b.set_ylim(1e-7, 1.6); b.set_yticks([1, 1e-2, 1e-4, 1e-6]); b.minorticks_off()
b.set_xlabel("time far away ($GM/c^3$)"); b.set_ylabel("rate of the clock at the centre")
b.text(23.0, 2.6e-2, "black hole:\nslows for ever", fontsize=7.5, color=INK, va="center")
b.text(14.5, 3.2e-6, "end seen\nfrom far:\nstops", fontsize=7.5, color=INK, va="center", ha="right")
b.set_title("(b) What the clock does", loc="left", fontsize=8.5, color=INK)
f.tight_layout(w_pad=2.0); f.savefig("figure.pdf", metadata={"CreationDate": None, "ModDate": None}); f.savefig("/private/tmp/claude-501/s/089507741346/scratchpad/clk_fig.png", dpi=170)
