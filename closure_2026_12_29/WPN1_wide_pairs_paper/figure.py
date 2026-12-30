"""WPN1: the figure. Numbers are those of the result pages (checked by wpn1_check.py)."""
import matplotlib; matplotlib.use("pdf"); import matplotlib.pyplot as plt, numpy as np
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42}); C, A, G = "#1f5fa8", "#c4601d", "#666666"
f, (a, b, c) = plt.subplots(1, 3, figsize=(8.6, 3.1), gridspec_kw=dict(width_ratios=[1.1, 1.1, 1]))
R = [("older line", (.30, .25), (.24, .22)), ("white dwarfs,\nvery light stars", (.01, .277), (.01, .244)), ("widest pairs", (.03, .220), (.08, .190)), ("triples", (.98, .56), (.81, .45)), ("all joined", (.16, .22), (.16, .19))]
for i, (n, x, y) in enumerate(R):
    a.errorbar(x[0], 4 - i + .12, xerr=x[1], fmt="o", c=C, ms=4, capsize=2, label="canonical" if not i else None); a.errorbar(y[0], 4 - i - .12, xerr=y[1], fmt="s", c=A, ms=4, capsize=2, label="alt" if not i else None)
a.set_yticks([4, 3, 2, 1, 0], [r[0] for r in R]); a.set_xlim(-.4, 1.75); a.set_ylim(-.5, 4.75); a.axvline(0, c=G, lw=.8); a.axvline(1, c=G, lw=.8, ls="--"); a.text(0, 4.58, "Newton", color=G, ha="center", fontsize=7); a.text(1, 4.58, "the law", color=G, ha="center", fontsize=7); a.set_xlabel("share of the boost"); a.set_title("(a) speeds", loc="left"); a.legend(frameon=False, loc="upper right", fontsize=7, bbox_to_anchor=(1.06, .9))
S = [("our\nformula", 1.21), ("eclipsing\nbinaries", 1.20), ("Gaia's\nbinaries", 1.29)]
b.bar(range(3), [np.sqrt(s[1]) * 100 - 100 for s in S], color=["#8fb3d9", C, "#cfcfcf"], width=.6); b.axhline(15.5, c=C, ls="--", lw=1); b.axhline(18.2, c=A, ls="--", lw=1); b.text(2.45, 15.75, "law asks, canonical", color=C, ha="right", fontsize=7); b.text(2.45, 18.45, "law asks, alt", color=A, ha="right", fontsize=7)
b.set_xticks(range(3), [s[0] for s in S], fontsize=7); b.set_ylim(0, 21); b.set_ylabel("most extra speed allowed (%)"); b.set_title("(b) hidden stars left free", loc="left")
E = [(.007, .020), (-.014, .015), (-.053, .022), (-.093, .030)]; Q = [(-.031, .016), (-.092, .030), (-.064, .022), (.013, .028)]
c.axhline(0, c=G, lw=.8)
for D, d, m, k, n in ((E, -.1, "o", C, "error in per cent"), (Q, .1, "D", "#8a8a8a", "absolute error")): c.errorbar(np.arange(4) + d, [e[0] * 100 for e in D], yerr=[e[1] * 100 for e in D], fmt=m, c=k, ms=4, capsize=2, label=n)
c.set_xticks(range(4), ["best", "2nd", "3rd", "worst"]); c.set_xlabel("group, split by"); c.set_ylabel("Gaia against eclipsing (%)"); c.set_xlim(-.5, 3.5); c.set_ylim(-14, 9); c.legend(frameon=False, loc="upper left", fontsize=7); c.set_title("(c) masses", loc="left")
f.tight_layout(w_pad=1.2); f.savefig("figure.pdf", metadata={"CreationDate": None, "ModDate": None})
