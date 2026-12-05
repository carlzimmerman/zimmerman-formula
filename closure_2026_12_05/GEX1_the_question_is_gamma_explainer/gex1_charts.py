#!/usr/bin/env python3
"""gex1_charts.py -- draw every chart of "The Question Is gamma" from data/*.csv only.

    python3 gex1_charts.py

Needs Python 3, numpy and matplotlib. Reads only data/*.csv (written by gex1_sources.py from the project's committed
files, and by gamma_toy.py for the toy chart). Writes charts/chart1..chart5 (numbered as in the explainer; the brief's ids: chart1 = C1, chart2 = C3, chart3 = C5,
chart4 = C2, chart5 = C4) as PDF (vector, no creation date, so a re-run gives the same bytes) and PNG (for a quick look).
One colour per thing in every chart (colourblind-checked palette): canonical footing blue, alt footing orange, the
data (footing-free statistics) near-black, Newton grey, planted boost aqua, hidden companions violet.
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, OUT = os.path.join(HERE, "data"), os.path.join(HERE, "charts")
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3de"
CAN, ALT, BOOST, COMP = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
FOOT = {"canonical": CAN, "alt": ALT}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.5, "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
})


def rows(name):
    with open(os.path.join(DATA, name)) as fh:
        return [r for r in csv.DictReader(l for l in fh if not l.startswith("#"))]


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name + ".pdf"), metadata={"CreationDate": None}); fig.savefig(os.path.join(OUT, name + ".png"), dpi=130)
    plt.close(fig)


def c1():
    R = rows("c1_headline.csv")
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    ys = {"canonical": 1.0, "alt": 0.0}
    for r in R:
        f, y = r["footing"], ys[r["footing"]]
        lo, hi, g, sb = float(r["band_lo"]), float(r["band_hi"]), float(r["gamma_hat"]), float(r["sigma_b"])
        ax.add_patch(plt.Rectangle((lo, y - 0.28), hi - lo, 0.56, color=FOOT[f], alpha=0.22, lw=0))
        ax.text(hi + 0.004, y + 0.17, "registered band\n(unscreened law)", fontsize=8, color=INK2, va="center")
        ax.errorbar(g, y, xerr=sb, fmt="o", ms=6.5, color=FOOT[f], ecolor=FOOT[f], elinewidth=1.6, capsize=3,
                    mec="white", mew=1.2, label=f"Gaia DR4, {f} footing (label UNDECIDED)")
        ax.text(g, y - 0.38, f"{g:.4f} ± {sb:.4f}", ha="center", va="top", fontsize=8.5, color=INK)
    ax.axvline(1.0, color=INK2, lw=1.2, ls="--")
    ax.text(1.003, 1.55, "Newton: γ = 1\n(also the screened theory)", fontsize=8, color=INK2, va="center")
    ax.set_yticks([1.0, 0.0]); ax.set_yticklabels(["canonical\nfooting", "alt\nfooting"])
    ax.set_ylim(-0.85, 1.85); ax.set_xlim(0.95, 1.31)
    ax.set_xlabel("γ (registered pipeline: the boost at the weakest pulls); bars: ±1 total σ")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, -0.4), ncol=2, fontsize=8)
    save(fig, "chart1_headline")


def c2():
    R = rows("c2_splits.csv")
    labels = [r["group"] for r in R]; x = [float(r["excess_rb"]) for r in R]; e = [float(r["err"]) for r in R]
    y = [3.6, 2.6, 1.0, 0.0]
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    ax.axvline(0, color=INK2, lw=1.2, ls="--")
    ax.text(0.003, 5.0, "Newton + Gaia noise (Newtonian mock pairs with Gaia's errors)", fontsize=8.5, color=INK2, va="center")
    ax.errorbar(x, y, xerr=e, fmt="o", ms=6, color=INK, elinewidth=1.3, capsize=3, mec="white", mew=1.0)
    for xi, ei, yi in zip(x, e, y):
        ax.text(xi + ei + 0.004, yi, f"{xi:+.3f} ± {ei:.3f}", va="center", fontsize=8.5)
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.text(0.005, 4.35, "split by total mass", fontsize=8.5, color=INK, weight="bold", bbox=dict(fc="white", ec="none", pad=0.6), zorder=5)
    ax.text(0.005, 1.75, "split by RUWE (Gaia's fit-quality number)", fontsize=8.5, color=INK, weight="bold", bbox=dict(fc="white", ec="none", pad=0.6), zorder=5)
    ax.set_xlim(-0.06, 0.2); ax.set_ylim(-0.6, 5.3)
    ax.set_xlabel("excess speed ratio over Newton + noise (r_b, all seven separation bins)")
    ax.grid(axis="y", visible=False)
    save(fig, "chart4_splits")


def c3():
    R = rows("toy_hist.csv")
    lo = np.array([float(r["lo"]) for r in R]); hi = np.array([float(r["hi"]) for r in R])
    S = rows("toy_summary.csv"); G = {r["case"]: float(r["gamma_read"]) for r in S}
    spec = [("newton", "Newton", INK2, "-"), ("boost", "planted boost", BOOST, "-"), ("companions", "Newton + hidden companions", COMP, "-")]
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    for key, name, col, ls in spec:
        h = np.array([float(r[key]) for r in R])
        ax.stairs(h, np.r_[lo, hi[-1]], color=col, lw=1.6, ls=ls, label=f"{name} (reads γ = {G[key]:.3f})")
    ax.annotate("Newton", xy=(0.42, 1.36), xytext=(0.06, 1.48), fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    ax.annotate("planted boost", xy=(1.12, 0.53), xytext=(1.25, 1.05), fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    ax.annotate("hidden companions:\nmore pairs far out in the tail", xy=(1.55, 0.06), xytext=(1.6, 0.5), fontsize=8.5, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    ax.set_xlim(0, 2.5); ax.set_ylim(0, 1.75)
    ax.set_xlabel("one mock pair's speed across the sky ÷ Newton's speed (TOY)")
    ax.set_ylabel("how common")
    ax.legend(loc="upper right", fontsize=8)
    save(fig, "chart2_toy")


def c4():
    P = rows("c4_precision.csv"); M = rows("c4_mock_skies.csv")
    fig, axs = plt.subplots(3, 1, figsize=(6.4, 6.6), gridspec_kw=dict(height_ratios=[1.0, 1.25, 1.25], hspace=0.95))
    ax = axs[0]
    vals = [float(P[0]["canonical"]), float(P[1]["canonical"]), float(P[2]["canonical"])]
    names = ["information limit, ±\n(49,612 pairs)", "registered fit error, ±\n(7,416 pairs)", "companion bias, earlier estimator\n(converted from A = +0.57)"]
    cols = [INK, CAN, COMP]
    for i, (v, c) in enumerate(zip(vals, cols)):
        ax.barh(2 - i, v, height=0.5, color=c, lw=0)
        ax.text(v + 0.0012, 2 - i, f"{v:.4f}" if i < 2 else f"+{v:.3f}", va="center", fontsize=8.5)
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels(names, fontsize=8.5); ax.set_xlim(0, 0.06)
    ax.set_xlabel("size in γ (canonical footing)"); ax.grid(axis="y", visible=False)
    ax.set_title("A  Counting is not the problem", loc="left", fontsize=9.5, color=INK)

    lab = [f"fitted for: {m['shape']} ({m['footing']})" for m in M]; y = np.arange(len(M))[::-1]
    labc = [f"planted: {m['shape']} ({m['footing']})" for m in M]
    ax = axs[1]
    ax.axvline(0, color=INK2, lw=1.2, ls="--"); ax.axvline(2, color=MUTED, lw=0.8, ls=":")
    ax.text(0.08, 3.55, "truth (no boost)", fontsize=8, color=INK2)
    ax.text(2.06, 3.55, "2 σ", fontsize=8, color=INK2)
    ax.plot([float(m["old_L2_sigma"]) for m in M], y, "o", ms=6, color=INK2, mec="white", mew=1.0, label="earlier estimator")
    ax.plot([float(m["new_LC_sigma"]) for m in M], y, "D", ms=6, color=COMP, mec="white", mew=1.0, label="per-pair companion model")
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=8.5); ax.set_xlim(-1.2, 5.2); ax.set_ylim(-0.6, 3.9)
    ax.set_xlabel("boost read, in errors (σ): Newton pairs with hidden companions")
    ax.grid(axis="y", visible=False); ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.42), ncol=2, fontsize=8.5)
    ax.set_title("B  Mock skies with companions, no boost", loc="left", fontsize=9.5, color=INK)

    ax = axs[2]
    ax.axvline(1, color=INK2, lw=1.2, ls="--"); ax.text(0.995, 3.55, "truth", fontsize=8, color=INK2, ha="right")
    r_ = [float(m["planted_read_over_truth"]) for m in M]
    ax.plot(r_, y, "s", ms=6, color=BOOST, mec="white", mew=1.0, label="per-pair companion model")
    for v, yi in zip(r_, y):
        ax.text(v - 0.006, yi, f"{v:.3f}", ha="right", va="center", fontsize=8.5)
    ax.set_yticks(y); ax.set_yticklabels(labc, fontsize=8.5); ax.set_xlim(0.72, 1.03); ax.set_ylim(-0.6, 3.9)
    ax.set_xlabel("boost read ÷ boost planted: planted boost, no companions")
    ax.grid(axis="y", visible=False)
    ax.set_title("C  Mock skies with a planted boost", loc="left", fontsize=9.5, color=INK)
    save(fig, "chart5_precision")


def c5():
    B = rows("c5_bins.csv"); K = rows("c5_constant.csv")[0]
    lo = np.array([float(b["s_lo_kau"]) for b in B]); hi = np.array([float(b["s_hi_kau"]) for b in B])
    xc = np.sqrt(lo * hi)
    m = np.array([float(b["measured_rb"]) for b in B]); e = np.array([float(b["err"]) for b in B])
    nn = np.array([float(b["newton_noise_rb"]) for b in B])
    fig, ax = plt.subplots(figsize=(6.2, 3.5))
    ax.axhline(0, color=GRID, lw=0.8)
    ax.plot(xc, nn, "-", color=INK2, lw=1.2, marker="o", ms=3.5, label="Newton + Gaia noise (prediction)")
    c = float(K["c_minus_1"])
    ax.axhline(c, color=INK2, lw=1.0, ls="--", label=f"one constant, +{c:.3f}, for all bins")
    ax.errorbar(xc, m, yerr=e, fmt="o", ms=6, color=INK, elinewidth=1.2, capsize=2.5, mec="white", mew=1.0,
                label="Gaia DR4 pairs (measured)")
    for col, f, yl in ((CAN, "canonical", "registered_law_rb_canonical"), (ALT, "alt", "registered_law_rb_alt")):
        law = np.array([float(b[yl]) for b in B])
        ax.plot(xc, law, "-", color=col, lw=1.6, marker="s", ms=3.5, label=f"registered unscreened law, {f} (prediction)")
        ax.text(31.5, law[-1], f"law, {f}", fontsize=8, color=INK, va="center")
    ax.text(31.5, c + 0.012, "one constant", fontsize=8, color=INK2, va="center")
    ax.text(31.5, nn[-1], "Newton\n+ noise", fontsize=8, color=INK2, va="center")
    ax.set_xscale("log"); ax.set_xticks([2, 3, 5, 7, 10, 15, 20, 30]); ax.set_xticklabels(["2", "3", "5", "7", "10", "15", "20", "30"])
    ax.minorticks_off(); ax.set_xlim(1.8, 48); ax.set_ylim(-0.04, 0.3)
    ax.set_xlabel("projected separation (thousands of AU)"); ax.set_ylabel("excess speed ratio, r_b")
    ax.legend(loc="upper left", fontsize=8.5, ncol=2)
    save(fig, "chart3_separation")


if __name__ == "__main__":
    c1(); c2(); c3(); c4(); c5()
    print("CHARTS: chart1-chart5 written to charts/ (PDF + PNG)")
