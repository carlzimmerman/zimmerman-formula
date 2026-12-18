#!/usr/bin/env python3
"""WBC16 figures: one two-panel JPEG (<= 150 KB) per NEW companion, and an overview figure.

Per star: (left) the system on the sky, offsets from host A in arcsec, with each star's DR4 proper motion as an
arrow (co-motion shows as parallel arrows of equal length); (right) relative velocity against projected separation,
with the Newtonian escape-speed curve 42.1 sqrt(M_tot/s) and the a0-line curve sqrt2 29.7847 sqrt(M_tot/s) (1+1/y)^(1/4)
for this system's mass, the companion as a star and every other NEW companion as grey dots (scaled to their own masses).
Overview: separation vs v_rel/v_esc for every target, NEW highlighted, named ones labelled; sky positions.

Usage: python3 WBC16_figures.py STAGE_A.npz MASSES.csv OUT_DIR [--v1.1]
--v1.1: the list after addendum B (WBC16_new_v1_1.csv): withdrawn stars drawn as red crosses, overview to WBC16_overview_v1_1.png.
(MASSES.csv: third_sid, M_A, M_B, M_C, M_tot from the WBC13+ uncatalogued tables)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

GSI, MSUN, AU, A0 = 6.67430e-11, 1.98892e30, 1.495978707e11, 9.36e-11
BLUE, ORANGE, GREY, INK = "#2563eb", "#ea580c", "#9ca3af", "#111827"


def vcurves(M, s):
    y = GSI * M * MSUN / (s * AU) ** 2 / A0
    return 42.1 * np.sqrt(M / s), np.sqrt(2) * 29.7847 * np.sqrt(M / s) * (1 + 1 / y) ** 0.25


def offsets(ra, dec, ra0, dec0):
    return (ra - ra0) * np.cos(np.radians(dec0)) * 3600, (dec - dec0) * 3600


def slug(name, sid):
    return f"wbc16-gaia-dr4-{sid}"


def star_figure(r, H, N, out):
    A, B = H.loc[r.sid_A], H.loc[r.sid_B]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), dpi=110)
    a = ax[0]
    pts = [("A", A.ra, A.dec, A.pmra, A.pmdec, A.phot_g_mean_mag, INK), ("B", B.ra, B.dec, B.pmra, B.pmdec, B.phot_g_mean_mag, INK),
           ("C (new)", r.ra, r.dec, r.pmra, r.pmdec, r.G, ORANGE)]
    if r.sid_A == r.sid_B:  # WBC16: single acceleration-solution host
        pts = [("host (accel.)", A.ra, A.dec, A.pmra, A.pmdec, A.phot_g_mean_mag, INK), pts[2]]
    xy = [offsets(p[1], p[2], A.ra, A.dec) for p in pts]
    span = max(5.0, max(np.hypot(*v) for v in xy) * 1.25)
    pm_max = max(np.hypot(p[3], p[4]) for p in pts)
    k = 0.35 * span / pm_max if pm_max > 0 else 1
    for (lab, _, _, pmra, pmde, g, c), (x, y) in zip(pts, xy):
        a.scatter([x], [y], s=max(20, 260 - 12 * g), color=c, zorder=3, edgecolor="white", linewidth=0.8)
        a.annotate("", xy=(x + pmra * k, y + pmde * k), xytext=(x, y), arrowprops=dict(arrowstyle="->", color=c, lw=1.6))
        a.text(x, y - 0.07 * span, f"{lab}\nG {g:.1f}", ha="center", va="top", fontsize=8, color=c)
    a.set_xlim(span, -span); a.set_ylim(-span, span); a.set_aspect("equal")
    a.set_xlabel("east offset from host (arcsec)"); a.set_ylabel("north offset from host (arcsec)")
    a.set_title(f"{r['name']}: {r.th_min:.1f}\" = {r.sep_AU:,.0f} AU at {1000 / r.plx:.0f} pc", fontsize=10)
    a.text(0.02, 0.02, "arrows: Gaia DR4 proper motion (same scale)", transform=a.transAxes, fontsize=7, color="#4b5563")
    a.grid(alpha=0.25)
    b = ax[1]
    s = np.logspace(np.log10(max(50, r.sep_AU / 30)), np.log10(min(60000, r.sep_AU * 30)), 200)
    vN, vF = vcurves(r.M_tot, s)
    b.plot(s, vN, color=INK, lw=1.6, label=f"Newtonian escape speed (M = {r.M_tot:.2f} Msun)")
    b.plot(s, vF, color=BLUE, lw=1.4, ls="--", label="a0-line escape speed (a0 = 9.36e-11 m/s$^2$)")
    o = N[N.third_sid != r.third_sid]
    b.scatter(o.sep_AU, o.v_rel, s=8, color=GREY, alpha=0.6, label="other new companions (this search)")
    b.scatter([r.sep_AU], [r.v_rel], marker="*", s=260, color=ORANGE, edgecolor=INK, zorder=4, label=f"{r['name']}: v_rel/v_esc = {r.v_ratio:.2f}")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlabel("projected separation (AU)"); b.set_ylabel("sky-plane relative velocity (km/s)")
    b.set_title("bound test", fontsize=10); b.legend(fontsize=7, loc="upper right", framealpha=0.85); b.grid(alpha=0.25, which="both")
    fig.suptitle(f"Gaia DR4 {r.third_sid}: uncatalogued co-moving companion", fontsize=11)
    fig.tight_layout()
    f = out / f"{slug(r['name'], r.third_sid)}.jpg"
    for q in (85, 75, 65, 55):
        fig.savefig(f, format="jpg", pil_kwargs=dict(quality=q, optimize=True))
        if f.stat().st_size <= 150_000:
            break
    plt.close(fig)
    return f


def overview(F, N, out, W=None, fname="WBC16_overview.png", title="118 WBC15 candidates after WBC16 checks"):
    fig, ax = plt.subplots(1, 2, figsize=(12, 5), dpi=120)
    a = ax[0]
    o = F[~F.NEW & ~F.third_sid.isin([] if W is None else W.third_sid)]
    a.scatter(o.sep_AU, o.v_ratio, s=10, color=GREY, label=f"dropped by a check ({len(o)})")
    if W is not None:
        a.scatter(W.sep_AU, W.v_ratio, s=22, color="#dc2626", marker="x", label=f"withdrawn in v1.1, parallax ({len(W)})")
    for t, c, m in (("clean_pending_simbad", BLUE, "o"), ("framework_only", ORANGE, "^")):
        n = N[N.tier == t]
        a.scatter(n.sep_AU, n.v_ratio, s=18, color=c, marker=m, label=f"new, {'Newtonian-bound' if t != 'framework_only' else 'bound only on the a0 line'} ({len(n)})")
    for r in N.iloc[0:0].itertuples():  # WBC16: no names
        a.annotate(r.name, (r.sep_AU, r.v_ratio), xytext=(6, 6), textcoords="offset points", fontsize=9, weight="bold")
    a.axhline(1, color=INK, lw=1); a.set_xscale("log")
    a.set_xlabel("projected separation (AU)"); a.set_ylabel("v_rel / v_esc (Newtonian)")
    a.set_title(title); a.legend(fontsize=8); a.grid(alpha=0.25)
    b = ax[1]
    ra = np.radians(np.where(N.ra > 180, N.ra - 360, N.ra))
    b.remove(); b = fig.add_subplot(1, 2, 2, projection="mollweide")
    b.scatter(-ra, np.radians(N.dec), s=10, color=BLUE)
    b.grid(alpha=0.3); b.set_xticklabels([]); b.set_title("sky positions of the new companions (RA increases left)")
    fig.tight_layout()
    fig.savefig(out / fname)
    plt.close(fig)


def main():
    Z = np.load(sys.argv[1])
    H = pd.DataFrame({k: Z[k] for k in ("ra", "dec", "pmra", "pmdec", "phot_g_mean_mag")}, index=Z["source_id"].astype(np.int64))
    H = H[~H.index.duplicated()]
    M = pd.read_csv(sys.argv[2])
    out = Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
    F = pd.read_csv("WBC16_final.csv").merge(M, on="third_sid", how="left")
    F["name"] = "Gaia DR4 " + F.third_sid.astype(str)
    F["NEW"] = F.NEW.astype(bool)
    if "--v1.1" in sys.argv:
        V = pd.read_csv("WBC16_new_v1_1.csv")[["third_sid", "name"]]
        W = F[F.NEW & ~F.third_sid.isin(V.third_sid)].copy()
        F = F.drop(columns="name").merge(V, on="third_sid", how="left")
        F["NEW"] = F.name.notna()
        N = F[F.NEW].copy()
        overview(F, N, Path("."), W, "WBC16_overview_v1_1.png", "354 WBC13+ candidates after WBC16 checks and addendum B")
        print(f"withdrawn: {len(W)}; new: {len(N)}")
    else:
        N = F[F.NEW].copy()
        overview(F, N, Path("."))
    for _, r in N.iterrows():
        star_figure(r, H, N, out)
    print(f"{len(N)} star figures in {out}")


if __name__ == "__main__":
    main()
