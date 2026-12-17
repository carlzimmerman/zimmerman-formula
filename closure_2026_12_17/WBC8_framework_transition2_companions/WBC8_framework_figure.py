#!/usr/bin/env python3
"""Framework gravity confirmation figure for uncatalogued wide-binary companions.

Panel A: v_rel vs projected separation with Newtonian (grey) and Zimmerman a0-line (orange)
curves (M_tot = 1.5 Msun) and vtilde_N vs y (Panel B) against the framework gamma(y) curve.
"""
import argparse
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

G = 6.67430e-11
MSUN = 1.98892e30
AU = 1.495978707e11
A0 = 9.36e-11          # canonical footing
GAM_INF = 1.1614       # in-force framework asymptote
GEXT = 1.9 * A0
Y_EXT = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 * (GEXT / A0) ** 2))


def place_labels(ax, xs, ys, labels, colors, fontsize=8.0, taken=None):
    """Greedy non-overlapping label placement in display coordinates."""
    fig = ax.figure
    fig.canvas.draw()
    trans = ax.transData.transform
    inv = ax.transData.inverted().transform
    boxes = [] if taken is None else list(taken)
    pts = [trans((x, y)) for x, y in zip(xs, ys)]
    for px, py in pts:
        boxes.append((px - 4, py - 4, px + 4, py + 4))
    cand = [(9, 7, "left", "bottom"), (9, -10, "left", "top"),
            (-9, 7, "right", "bottom"), (-9, -10, "right", "top"),
            (0, 11, "center", "bottom"), (0, -14, "center", "top"),
            (14, 0, "left", "center"), (-14, 0, "right", "center"),
            (16, 12, "left", "bottom"), (16, -14, "left", "top"),
            (-16, 12, "right", "bottom"), (-16, -14, "right", "top")]
    for (x, y), (px, py), lab, col in zip(zip(xs, ys), pts, labels, colors):
        w = max(len(str(lab)), 2) * fontsize * 0.62
        h = fontsize * 1.3
        chosen = None
        for dx, dy, ha, va in cand:
            if ha == "left":
                x0 = px + dx
            elif ha == "right":
                x0 = px + dx - w
            else:
                x0 = px + dx - w / 2
            if va == "bottom":
                y0 = py + dy
            elif va == "top":
                y0 = py + dy - h
            else:
                y0 = py + dy - h / 2
            box = (x0, y0, x0 + w, y0 + h)
            if not any(not (box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3]) for b in boxes):
                chosen = (dx, dy, ha, va, box)
                break
        if chosen is None:
            dx, dy, ha, va = cand[0]
            x0 = px + (dx if ha == "left" else dx - w)
            y0 = py + dy
            box = (x0, y0, x0 + w, y0 + h)
            chosen = (dx, dy, ha, va, box)
        dx, dy, ha, va, box = chosen
        boxes.append(box)
        tx, ty = inv((px + dx, py + dy))
        ax.annotate(str(lab), xy=(x, y), xytext=(tx, ty),
                    textcoords="data", ha=ha, va=va, fontsize=fontsize, color=col,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=col, alpha=0.55) if (abs(dx) > 12 or abs(dy) > 10) else None)


def curves(M, s_au):
    s = s_au * AU
    vN = np.sqrt(G * M * MSUN / s) / 1000.0
    y = (G * M * MSUN / s ** 2) / A0
    vFw = vN * (1.0 + 1.0 / y) ** 0.25
    return vN, np.sqrt(2) * vN, vFw, np.sqrt(2) * vFw, y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="")
    a = ap.parse_args()
    D = pd.read_csv(a.table)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.2))
    for ax in (ax1, ax2):
        ax.set_facecolor("#f7f7f9")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    # ---- Panel A ----
    s = np.geomspace(50, 6e4, 500)
    vN, vEN, vF, vEF, yv = curves(1.5, s)
    ax1.plot(s, vN, color="#8a8f98", lw=1.3, ls="-", label="Newtonian $v_{circ}$ (1.5 $M_\\odot$)")
    ax1.plot(s, vEN, color="#8a8f98", lw=1.1, ls="--", label="Newtonian $v_{esc}$")
    ax1.plot(s, vF, color="#e07b00", lw=2.1, label="a0-line $v_{circ}$ (framework)")
    ax1.plot(s, vEF, color="#e07b00", lw=1.6, ls="--", label="a0-line $v_{esc}$ (framework)")
    s0 = np.interp(1.0, yv[::-1], s[::-1])
    ax1.axvspan(s0, 6e4, color="#e07b00", alpha=0.07)
    ax1.text(s0 * 1.15, 0.062, "a0-line regime\n$a_N<a_0$", color="#b25f00", fontsize=8.5)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(50, 6e4)
    ax1.set_ylim(0.05, 8)
    ax1.set_xlabel("projected separation (AU)")
    ax1.set_ylabel("relative velocity (km/s)")
    ax1.set_title("A. Bound companions on the gravity curves")

    for tier, marker, color, edge, lab in [
        ("clean", "o", "#1f6fb4", "#0c3f6e", "clean uncatalogued candidates"),
        ("candidate", "^", "#e07b00", "#8a4a00", "candidate-tier (flagged quality)"),
        ("flagged", "s", "#ffffff", "#6b6f77", "flagged candidates"),
        ("known", "*", "#222222", "#222222", "BD+17 3346 C (known reference)"),
    ]:
        sub = D[D.tier == tier]
        if not len(sub):
            continue
        yerr = np.where(sub.sdmu.values > 0, 4.74047e-3 * sub.sdmu.values * sub.d_pc.values, np.nan)
        ax1.errorbar(
            sub.sep_AU, sub.v_rel_kms, yerr=yerr, xerr=None, fmt=marker, ms=7.5,
            color=color, markeredgecolor=edge, elinewidth=0.9, capsize=2,
            label=lab, zorder=5 if tier == "clean" else 4,
        )
    ax1.legend(fontsize=7.6, loc="lower left", frameon=False)
    labrows = D[D.tier.isin(["clean", "candidate", "known"])]
    place_labels(ax1, labrows.sep_AU.values, labrows.v_rel_kms.values, [str(v) for v in labrows.label],
                 ["#123c5e" if r.tier == "clean" else ("#8a4a00" if r.tier == "candidate" else "#222") for r in labrows.itertuples()], fontsize=7.6)

    # ---- Panel B ----
    ygrid = np.geomspace(0.05, 1e4, 400)
    gam = 1.0 + (GAM_INF - 1.0) * Y_EXT / (Y_EXT + ygrid)
    ax2.plot(ygrid, gam, color="#e07b00", lw=2.1,
             label="framework $\\gamma(y)$ ($\\gamma_\\infty$=1.1614, $g_{ext}$=1.9$a_0$)")
    ax2.axhline(1.0, color="#8a8f98", lw=1.2, ls="--", label="Newtonian (no boost)")
    ax2.axvspan(0.05, 1.0, color="#e07b00", alpha=0.07)
    ax2.text(0.07, 1.6, "a0-line regime\n$y<1$", color="#b25f00", fontsize=8.5)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.05, 1e4)
    ax2.set_ylim(0.08, 2.5)
    ax2.set_xlabel("$y_{fw} = g_N / a_0$ at companion separation")
    ax2.set_ylabel("$\\tilde v_N = v_{rel} / v_{circ,N}$")
    ax2.set_title("B. Framework boost relation $\\gamma(y)$")
    for tier, marker, color, edge, lab in [
        ("clean", "o", "#1f6fb4", "#0c3f6e", "clean uncatalogued"),
        ("candidate", "^", "#e07b00", "#8a4a00", "candidate-tier"),
        ("flagged", "s", "#ffffff", "#6b6f77", "flagged"),
        ("known", "*", "#222222", "#222222", "known reference"),
    ]:
        sub = D[D.tier == tier]
        if not len(sub):
            continue
        vcN = 29.7847 * np.sqrt(sub.Mtot / sub.sep_AU)
        vt = sub.v_rel_kms / vcN
        sv = np.where(sub.sdmu.values > 0, 4.74047e-3 * sub.sdmu.values * sub.d_pc.values / vcN.values, np.nan)
        yfw = (G * sub.Mtot * MSUN / (sub.sep_AU * AU) ** 2) / A0
        ax2.errorbar(yfw, vt, yerr=sv, fmt=marker, ms=7.5, color=color,
                     markeredgecolor=edge, elinewidth=0.9, capsize=2, label=lab,
                     zorder=5 if tier == "clean" else 4)
    ax2.legend(fontsize=7.6, loc="lower left", frameon=False)
    yfw_all = (G * D.Mtot * MSUN / (D.sep_AU * AU) ** 2) / A0
    vcN_all = 29.7847 * np.sqrt(D.Mtot / D.sep_AU)
    labrows = D[(D.tier == "clean") | (D.tier == "known")]
    place_labels(ax2, yfw_all.loc[labrows.index].values, (D.v_rel_kms / vcN_all).loc[labrows.index].values,
                 [str(v) for v in labrows.label],
                 ["#123c5e" if r.tier == "clean" else "#222" for r in labrows.itertuples()], fontsize=7.6)

    if a.title:
        fig.suptitle(a.title, fontsize=11.5, y=1.0)
    fig.tight_layout()
    fig.savefig(a.out, dpi=170, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
