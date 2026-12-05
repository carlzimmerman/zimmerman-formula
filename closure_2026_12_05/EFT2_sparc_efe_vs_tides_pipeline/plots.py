"""Plots for sparc_efe_vs_tides.py (data run only). POST HOC, information only.
(a) Delta_i against log10 e_i, one sequential single-hue colour scale for log10 T_i, members a different marker shape;
(b) the bootstrap cloud of (b_EFE, b_tidal), 68 % and 95 % contours, zero lines, planted expectations labelled;
(c) stacked residual curves against R / R_max: high-e (T < 0.05) quartile vs bottom-e quartile, bootstrap bands."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK = "#222222"; GRID = "#d0d0d0"
DARK = "#1d3557"; LIGHT = "#e09f3e"
LABELS = {"a_angle_average": "(a) angle average", "b_actual_1d": "(b) 1-D, actual fields", "c_chae2020_fit": "(c) Chae+2020 eq. 6"}
plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
                     "font.size": 10, "axes.titlesize": 10.5})


def save(fig, out, name):
    fig.savefig(os.path.join(out, name + ".png"), dpi=200, bbox_inches="tight"); fig.savefig(os.path.join(out, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_a(P, out, title):
    S, le, lT, y = P["S"], P["le"], P["lT"], P["y"]; mem = np.array([r["member"] for r in S])
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    vmin, vmax = np.percentile(lT, [2, 98])
    for m, mk, lab in ((False, "o", f"not a group member ({int((~mem).sum())})"), (True, "^", f"group member ({int(mem.sum())})")):
        sel = mem == m
        sc = ax.scatter(le[sel], y[sel], c=lT[sel], cmap="Blues", vmin=vmin, vmax=vmax, marker=mk, s=42, edgecolors="#444444", linewidths=0.6, label=lab)
    ax.axhline(0, color="#777777", lw=0.8, ls=":")
    cb = fig.colorbar(sc, ax=ax, pad=0.02); cb.set_label(r"$\log_{10} T_i$ (tidal / internal acceleration at $R_{\max}$)")
    ax.set_xlabel(r"$\log_{10} e_i$  (catalogue field, baryons, units of $a_0$)")
    ax.set_ylabel(r"$\Delta_i$ = outer $\langle\log_{10}(g_{\rm obs}/g_{\rm iso})\rangle$  [dex]")
    ax.set_title(title); ax.grid(color=GRID, lw=0.5); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False, fontsize=8.5)
    save(fig, out, "plot_a_delta_vs_e")


def hpd_levels(H, fracs):
    h = np.sort(H.ravel())[::-1]; c = np.cumsum(h) / h.sum()
    return [h[np.searchsorted(c, f)] for f in fracs]


def plot_b(P, fc, out, title):
    B = P["B"]; x, y = B[:, 1], B[:, 2]
    fig, ax = plt.subplots(figsize=(6.6, 4.8))
    ax.scatter(x[::5], y[::5], s=3, color="#b8c4d6", alpha=0.6, lw=0, label="bootstrap resamples (every 5th)")
    H, xe, ye = np.histogram2d(x, y, bins=50)
    from scipy.ndimage import gaussian_filter
    Hs = gaussian_filter(H, 1.0); l95, l68 = hpd_levels(Hs, [0.95, 0.68])
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    cs = ax.contour(xc, yc, Hs.T, levels=sorted([l95, l68]), colors=[DARK, DARK], linewidths=[1.0, 1.8], linestyles=["--", "-"])
    ax.axvline(0, color="#777777", lw=0.9, ls=":"); ax.axhline(0, color="#777777", lw=0.9, ls=":")
    ax.plot([P["b"][1]], [P["b"][2]], "o", color=DARK, ms=5)
    ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1] + 0.35 * (ax.get_ylim()[1] - ax.get_ylim()[0]))
    ax.annotate("data", (P["b"][1], P["b"][2]), xytext=(8, 6), textcoords="offset points", color=INK, fontsize=8.5)
    xr = ax.get_xlim(); yr = ax.get_ylim()
    for i, (k, d) in enumerate(fc["formulas"].items()):
        ax.plot([d["b_EFE"]], [d["b_tidal"]], marker="x", color=INK, ms=7, mew=1.6)
        tx = xr[0] + 0.36 * (xr[1] - xr[0]); ty = yr[1] - (0.10 + 0.08 * i) * (yr[1] - yr[0])
        ax.annotate(f"planted, bare law {LABELS[k]}: ({d['b_EFE']:+.4f}, {d['b_tidal']:+.4f})", (d["b_EFE"], d["b_tidal"]), xytext=(tx, ty),
                    textcoords="data", fontsize=7.5, color=INK, va="center", arrowprops=dict(arrowstyle="-", color="#777777", lw=0.5))
    ax.plot([], [], color=DARK, lw=1.8, label="68 % contour"); ax.plot([], [], color=DARK, lw=1.0, ls="--", label="95 % contour")
    ax.set_xlabel(r"$b_{\rm EFE}$  [dex per dex of $e$]"); ax.set_ylabel(r"$b_{\rm tidal}$  [dex per dex of $T$]")
    ax.set_title(title); ax.grid(color=GRID, lw=0.5); ax.legend(loc="lower left", frameon=False, fontsize=8)
    save(fig, out, "plot_b_bootstrap_contours")


def stack(curves, edges, rng, nb=2000):
    M = np.full((len(curves), len(edges) - 1), np.nan)
    for i, (x, r) in enumerate(curves):
        for k in range(len(edges) - 1):
            s = (x >= edges[k]) & (x < edges[k + 1]) if k < len(edges) - 2 else (x >= edges[k]) & (x <= edges[k + 1])
            if s.any(): M[i, k] = np.mean(r[s])
    mean = np.nanmean(M, 0); bs = []
    for _ in range(nb):
        ii = rng.integers(0, len(curves), len(curves)); bs.append(np.nanmean(M[ii], 0))
    lo, hi = np.nanpercentile(bs, [16, 84], axis=0)
    return mean, lo, hi


def plot_c(P, out, title, outer_points, T_LOW):
    S, le, lT = P["S"], P["le"], P["lT"]; q1, q3 = np.quantile(le, [0.25, 0.75])
    hi = [r for r, e, t in zip(S, le, lT) if e >= q3 and 10 ** t < T_LOW]; lo = [r for r, e in zip(S, le) if e <= q1]
    edges = np.linspace(0.3, 1.0, 8); xm = 0.5 * (edges[1:] + edges[:-1]); rng = np.random.default_rng(20261205)
    def curves(G):
        out_ = []
        for r in G:
            x, res, sig, ok = outer_points(r); out_.append((x[ok], res[ok]))
        return out_
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    for G, col, ls, lab in ((hi, DARK, "-", f"high e (top quartile), T < {T_LOW}: {len(hi)} galaxies"), (lo, LIGHT, "--", f"low e (bottom quartile): {len(lo)} galaxies")):
        m, a, b = stack(curves(G), edges, rng)
        ax.fill_between(xm, a, b, color=col, alpha=0.22, lw=0); ax.plot(xm, m, color=col, ls=ls, lw=2.0, marker="o" if ls == "-" else "s", ms=4, label=lab)
    ax.axhline(0, color="#777777", lw=0.9, ls=":", label="isolated law")
    ax.set_xlabel(r"$R / R_{\max}$"); ax.set_ylabel(r"stacked $\log_{10}(g_{\rm obs}/g_{\rm iso})$  [dex]")
    ax.set_title(title); ax.grid(color=GRID, lw=0.5); ax.legend(loc="best", frameon=False, fontsize=8.5)
    save(fig, out, "plot_c_stacked_outer_curves")


def make_all(P, fc, out, T_LOW, g_iso, outer_points):
    n = len(P["S"]); a0 = P["a0"]
    t = f"{n} SPARC galaxies (pasted cuts), canonical footing a$_0$ = {a0:.3e} m/s$^2$"
    plot_a(P, out, "(a) " + t); plot_b(P, fc, out, "(b) joint bootstrap (5,000)\n" + t); plot_c(P, out, "(c) stacked outer curves\n" + t, outer_points, T_LOW)
