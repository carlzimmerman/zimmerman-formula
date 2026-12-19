#!/usr/bin/env python3
"""r8g — one figure: the two binned curves and the normalisation sweep."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import r8lib as R

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    rows = R.build_table(nmin=2)
    T = R.arr(rows, "T")
    SB = R.arr(rows, "logSBeff")
    la = R.arr(rows, "la_rec")
    lm = R.arr(rows, "la_med")

    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.1))
    # (a) T bins
    tb = json.load(open(os.path.join(HERE, "r8d_bins.json")))["tbin"]
    for k, col, lab in [("la_rec", "C0", "record (outermost point)"), ("la_med", "C3", "median over radii")]:
        v = tb[k]
        x = [0.5 * (b["lo"] + b["hi"]) for b in v]
        m = [b["mean"] for b in v]
        e = [b["se"] for b in v]
        off = -0.12 if k == "la_rec" else 0.12
        ax[0].errorbar(np.array(x) + off, m, e, fmt="o", ms=5, color=col, label=lab, capsize=2)
    iso = json.load(open(os.path.join(HERE, "r8c_pairs.json")))
    ax[0].axhline(0.0, color="0.7", lw=0.8, ls=":")
    ax[0].set_xlabel("morphological type T")
    ax[0].set_ylabel(r"$\log_{10}(a_0^{\rm eff}/a_0)$  [dex]")
    ax[0].set_title("(a) binned in T: not monotone, carried by the T$\\geq$8 tail")
    ax[0].legend(fontsize=8, frameon=False)

    # (b) SBeff quintiles
    sb = json.load(open(os.path.join(HERE, "r8d_bins.json")))["sbbin"]
    for key, col, lab, off in [("rec", "C0", "record", -0.04), ("med", "C3", "median", 0.04)]:
        v = sb[key]
        x = [0.5 * (b["lo"] + b["hi"]) for b in v]
        m = [b["mean"] for b in v]
        e = [b["se"] for b in v]
        ax[1].errorbar(np.array(x) + off, m, e, fmt="o", ms=5, color=col, label=lab, capsize=2)
    ax[1].axhline(0.0, color="0.7", lw=0.8, ls=":")
    ax[1].set_xlabel(r"$\log_{10} \Sigma_{\rm eff}$  [L$_\odot$/pc$^2$]")
    ax[1].set_title("(b) binned in $\\Sigma_{\\rm eff}$: same step at the faint end")
    ax[1].legend(fontsize=8, frameon=False)

    # (c) normalised slopes vs stellar scale
    ud = json.load(open(os.path.join(HERE, "r8e_ud.json")))["scans"]["common_scale"]
    for yk, ls_ in [("la_rec", "-"), ("la_med", "--")]:
        for k, col in [("logSBeff", "C0"), ("T", "C2")]:
            b = np.array([f["fit"][yk][k][0] for f in ud])
            s = np.array([f["s"] for f in ud])
            b0 = b[np.argmin(np.abs(s - 1.0))]
            ax[2].plot(s, b / b0, ls_, color=col, marker="o", ms=4,
                       label="%s, %s" % ("record" if yk == "la_rec" else "median",
                                         "$\\Sigma_{\\rm eff}$" if k == "logSBeff" else "T"))
    ax[2].axhline(0, color="0.3", lw=0.8)
    ax[2].axvline(1.0, color="0.7", lw=0.8, ls=":")
    ax[2].set_xlabel("stellar-normalisation scale s  ($\\Upsilon_d=0.5s$, $\\Upsilon_b=0.7s$)")
    ax[2].set_ylabel("slope / slope(s=1)")
    ax[2].set_title("(c) both carriers die at the same stellar mass")
    ax[2].legend(fontsize=7, frameon=False)

    fig.tight_layout()
    p = os.path.join(HERE, "r8_figure.png")
    fig.savefig(p, dpi=150)
    print("wrote", p)


if __name__ == "__main__":
    main()
