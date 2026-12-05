#!/usr/bin/env python3
"""wbn1_charts.py -- draw the four charts of the WBN1 note from data/*.csv only.

    python3 wbn1_charts.py

Needs Python 3, numpy and matplotlib. Reads only data/*.csv (written by wbn1_sources.py from the project's committed
files). Writes charts/chart1..chart4 as PDF (vector, no creation date, so a re-run gives the same bytes) and PNG.
Colours: canonical footing dark blue (circles, solid), alt footing orange (squares, dashed), data near-black, Newton and
boost-alone predictions grey. Every pair of series also differs by marker or line style, so the charts read in greyscale.
"""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, OUT = os.path.join(HERE, "data"), os.path.join(HERE, "charts")
INK, INK2, GRID = "#1a1a1a", "#4a4a4a", "#e2e2de"
CAN, ALT, GREY, LGREY = "#1f4e8c", "#d9730d", "#6e6e6e", "#b9b9b4"
STY = {"canonical": dict(color=CAN, marker="o", ls="-"), "alt": dict(color=ALT, marker="s", ls="--")}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.edgecolor": GREY, "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.titlecolor": INK,
    "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.3, "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.06,
})


def rows(name):
    with open(os.path.join(DATA, name)) as fh:
        return list(csv.DictReader(fh))


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name + ".pdf"), metadata={"CreationDate": None})
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=140)
    plt.close(fig)


def chart1():
    """DR4TIA1: gamma-hat over injected skies (mean +- sd over skies) per population, per footing, against the registered value."""
    R = rows("c1_injection.csv")
    order = ["P0", "TB", "PLO", "PDR4", "PC", "PHI", "T2"]
    lab = {r["population"]: r["label"] for r in R}
    fig, ax = plt.subplots(figsize=(6.6, 3.7))
    for f, dy in (("canonical", 0.17), ("alt", -0.17)):
        reg = float([r for r in R if r["footing"] == f][0]["registered_gamma_hat"])
        ax.axvline(reg, color=STY[f]["color"], ls=STY[f]["ls"], lw=1.3, label=f"registered DR4 reading, {f} ({reg:.4f})")
        for i, p in enumerate(order):
            r = [x for x in R if x["population"] == p and x["footing"] == f][0]
            y = len(order) - 1 - i + dy
            nw = r["word"].startswith("NO WORD")
            ax.errorbar(float(r["gamma_mean"]), y, xerr=float(r["gamma_sd_over_skies"]), fmt=STY[f]["marker"], ms=6,
                        color=STY[f]["color"], mfc="white" if nw else STY[f]["color"], mec=STY[f]["color"], mew=1.4,
                        elinewidth=1.3, capsize=2.5, label=f"injected skies, {f} footing" if i == 0 else None)
    ax.axvline(1.0, color=GREY, lw=1.0, ls=":", label="Newton (1.000)")
    ax.errorbar([], [], xerr=[], fmt="o", mfc="white", mec=GREY, color=GREY, label="hollow: veto counts fail (NO WORD)")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([lab[p] for p in reversed(order)], fontsize=8.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0.92, 1.29)
    ax.set_xlabel("gamma-hat read by the registered pipeline (mean over skies; bars: sd over skies)")
    ax.set_title("Injected skies against the registered reading (DR4TIA1, post hoc)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.17), ncol=2)
    save(fig, "chart1_injection")


def chart2():
    """DR4TS1: data against the companion and boost-alone predictions for the four tests with power."""
    R = rows("c2_fingerprints.csv")
    fig, ax = plt.subplots(figsize=(6.6, 3.3))
    n = len(R)
    for i, r in enumerate(R):
        y = n - 1 - i
        blo, bhi = float(r["boost_lo"]), float(r["boost_hi"])
        ax.plot([blo, bhi], [y - 0.22, y - 0.22], color=GREY, lw=5, solid_capstyle="butt", alpha=0.85,
                label="boost alone, four templates (range)" if i == 0 else None)
        ax.plot([float(r["companions_LO"]), float(r["companions_HI"])], [y + 0.22, y + 0.22], color=ALT, lw=1.3, ls="--",
                label="companions, LO to HI corner" if i == 0 else None)
        ax.plot(float(r["companions_C"]), y + 0.22, "D", color=ALT, ms=6, mec="white", mew=0.8,
                label="companions, central population C" if i == 0 else None)
        ax.errorbar(float(r["data"]), y, xerr=float(r["data_err"]), fmt="o", ms=6, color=INK, elinewidth=1.3, capsize=2.5,
                    label="Gaia DR4 data (bars: 1 sigma)" if i == 0 else None)
    ax.axvline(0, color=LGREY, lw=1.0)
    short = {"T1": "T1 ridge split", "T2": "T2 strict veto\n(0.3-2 kAU)", "T4": "T4 tail minus core", "T5": "T5 DR3-DR4\nmotion change"}
    ax.set_yticks(range(n)); ax.set_yticklabels([short[r["test"]] for r in reversed(R)], fontsize=8.8)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("difference in excess speed ratio r_b between the two groups")
    ax.set_title("Companion fingerprints: data against the two predictions (DR4TS1, post hoc)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=2)
    save(fig, "chart2_fingerprints")


def chart3():
    """DR4RW1: blend response (excess over each star's isolated cell) against the angle to the neighbour."""
    R = rows("c3_blend.csv")
    mid = [(float(r["theta_lo_arcsec"]) + float(r["theta_hi_arcsec"])) / 2 for r in R]
    fig, ax = plt.subplots(figsize=(6.6, 3.3))
    ax.axvspan(0.35, 1.0, color=GRID, alpha=0.7, lw=0)
    ax.text(0.37, 0.215, f"below 1 arcsec:\npurity {R[0]['purity']},\nnot a blend\ncalibration", fontsize=7.3,
            color=INK2, va="top")
    for col, ecol, lab, st in (("missing_excess", "missing_err", "RUWE missing", dict(color=INK, marker="o", ls="-")),
                               ("ipd_gt0_excess", "ipd_gt0_err", "ipd_frac_multi_peak > 0", dict(color=CAN, marker="s", ls="--")),
                               ("ruwe_ge_1p4_excess", "ruwe_ge_1p4_err", "RUWE >= 1.4", dict(color=ALT, marker="^", ls=":"))):
        y = [float(r[col]) for r in R]
        e = [float(r[ecol]) if r[ecol] else 0.0 for r in R]
        ax.errorbar(mid, y, yerr=e, ms=5.5, lw=1.6, capsize=2, label=lab, **st)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xscale("log"); ax.set_xlim(0.35, 30)
    ax.set_xticks([0.5, 1, 2, 3, 5, 10, 20]); ax.set_xticklabels(["0.5", "1", "2", "3", "5", "10", "20"])
    ax.set_ylim(-0.08, 1.02)
    ax.set_xlabel("angle to the nearest neighbour, arcsec (bin centre; log scale)")
    ax.set_ylabel("excess share over isolated stars")
    ax.set_title("What a close neighbour does to RUWE and ipd in the DR4 extract (DR4RW1)")
    ax.legend(loc="upper right")
    save(fig, "chart3_blend")


def chart4():
    """DR4RVV1 forecast: gamma-hat on the RV-quiet pairs per hypothesis (mock skies), per footing."""
    R = rows("c4_forecast.csv")
    S = {r["footing"]: float(r["S_boost_vs_PDR4"]) for r in rows("c4_separation.csv")}
    order = ["P0", "PLO", "PDR4", "PC", "PHI", "TB", "TR"]
    lab = {r["hypothesis"]: r["label"] for r in R}
    fig, ax = plt.subplots(figsize=(6.6, 3.6))
    ax.axvline(1.0, color=GREY, lw=1.0, ls=":", label="Newton (1.000)")
    for f, dy in (("canonical", 0.17), ("alt", -0.17)):
        for i, h in enumerate(order):
            r = [x for x in R if x["hypothesis"] == h and x["footing"] == f][0]
            y = len(order) - 1 - i + dy
            key = h in ("PDR4", "TR")
            ax.errorbar(float(r["gamma_quiet_mean"]), y, xerr=float(r["sd_over_skies"]), fmt=STY[f]["marker"], ms=6.5 if key else 5,
                        color=STY[f]["color"], mfc=STY[f]["color"] if key else "white", mec=STY[f]["color"], mew=1.3,
                        elinewidth=1.6 if key else 1.0, capsize=2.5,
                        label=f"{f} footing: mean over 24 mock skies, bars sd (S = {S[f]:.2f} between H_B and H_N)" if i == 0 else None)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([lab[h] for h in reversed(order)], fontsize=8.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0.9, 1.27)
    ax.set_xlabel("forecast gamma-hat on RV-quiet pairs (mock skies only; central scanning case)")
    ax.set_title("Pre-registered epoch-RV veto: what each hypothesis predicts (DR4RVV1)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.17), ncol=1)
    save(fig, "chart4_rv_forecast")


if __name__ == "__main__":
    chart1(); chart2(); chart3(); chart4()
    print("CHARTS: chart1_injection, chart2_fingerprints, chart3_blend, chart4_rv_forecast (PDF and PNG)")
