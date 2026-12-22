"""From the grid to the 86 clusters: errors of mass and radius, centring error, camera field, stray objects.

Usage: bsp_sample.py canonical|alt     writes the forecast tables of that footing. Needs BSP_CACHE.
Information only: adopts nothing. No cluster distance is read here.
"""
import csv
import hashlib
import json
import os
import sys
import bsp_model as B
import bsp_grid as GR
import numpy as np
from scipy.special import ndtr
from scipy.stats import ncx2

HERE = os.path.dirname(os.path.abspath(__file__))
SIG_C = 0.1
XO = np.r_[0, 0.05, 0.1, np.geomspace(0.15, 0.5, 9), np.geomspace(0.5, 1, 6)[1:], np.geomspace(1, 2, 6)[1:], np.geomspace(2, 60, 19)[1:]]
IN = 3                       # the first three bins are inside 0.15
XC = np.sqrt(np.maximum(XO[:-1], 1e-3) * XO[1:])
GHX, GHW = np.polynomial.hermite_e.hermegauss(5)
GHW = GHW / GHW.sum()
_d = json.load(open(os.path.join(HERE, "..", "mfg_sample_blind.json")))
GAL, CL = _d["galaxies"], _d["clusters"]
NAMES = list(GAL)
IG = np.array([NAMES.index(c["gal"]) for c in CL])
MASS = np.array([c["m"] for c in CL])
MV = np.array([c["V"] for c in CL])
FAINT = MV > -7.5


def blur_matrix():
    """Chance to be seen in each observed bin for a true projected distance at the middle of each fine bin."""
    mid = np.r_[0.005, np.sqrt(B.X_EDGES[1:] * B.X_EDGES[:-1])]
    cum = np.empty((len(XO), len(mid)))
    near = mid < 1.5
    cum[:, near] = ncx2.cdf((XO[:, None] / SIG_C) ** 2, 2, (mid[near] / SIG_C) ** 2)
    far = mid[~near]
    cum[:, ~near] = ndtr((XO[:, None] - far - SIG_C ** 2 / (2 * far)) / SIG_C)
    cum[0] = 0
    return np.diff(cum, axis=0)


BLUR = blur_matrix()


def coverage(arcsec, src):
    """Share of the circle of this radius inside the camera's field, galaxy at the middle (ACS) or in the middle of chip WF3 (WFPC2)."""
    t = np.asarray(arcsec)
    if src == "G":
        a = 101.0
        w = np.where(t <= a, 1.0, np.clip(1 - 4 / np.pi * np.arccos(np.minimum(a / np.maximum(t, 1e-9), 1)), 0, 1))
        corner = a * np.sqrt(2)
    else:
        ph = (np.arange(720) + 0.5) * np.pi / 360
        x, y = t[..., None] * np.cos(ph), t[..., None] * np.sin(ph)
        box = lambda x0, x1, y0, y1: (x > x0) & (x < x1) & (y > y0) & (y < y1)
        w = (box(-40, 40, -40, 40) | box(40, 120, -40, 40) | box(-40, 40, 40, 120) | box(40, 76, 40, 76)).mean(-1)
        corner = np.hypot(120, 40)
    return np.where(t < 1.5 * corner, np.maximum(w, 0.02), 0.0)


def tables(grid, it=1, dM=0.0, fR=1.0, hydrogen=False, mass=None, born=False):
    """P[world, start, cluster, bin] seen inside the field, stray[cluster, bin], reached[world, start, cluster], share inside 0.15."""
    m = MASS if mass is None else mass
    cdf, mid = grid["cdf"][..., it, :], grid["mid"][..., it]
    lx = np.log(B.X_EDGES)
    P = np.zeros((3, 6, len(CL), len(XC)))
    reach = np.zeros((3, 6, len(CL)))
    stray = np.zeros((len(CL), len(XC)))
    for ig, g in enumerate(NAMES):
        who = np.where(IG == ig)[0]
        v = GAL[g]
        lM = v["logM"] + dM
        if hydrogen and v["HI"] == v["HI"]:
            lM = np.log10(10 ** lM + 1.33 * 10 ** v["HI"])
        lR = np.log10(v["Re"] * fR)
        am = np.clip((np.log10(m[who]) - GR.LOGm[0]) / 0.3, 0, len(GR.LOGm) - 1.000001)
        jm = am.astype(int)
        am = am - jm
        acc = np.zeros((3, 6, len(who), len(lx)))
        for a, wa in zip(GHX, GHW):
            for b, wb in zip(GHX, GHW):
                u = np.clip((lM + a * v["eM"] - GR.LOGM[0]) / 0.3, 0, len(GR.LOGM) - 1.000001)
                w = np.clip((lR + b * v["eR"] - GR.LOGRE[0]) / 0.15, 0, len(GR.LOGRE) - 1.000001)
                i, j = int(u), int(w)
                u, w = u - i, w - j
                c = np.zeros((3, 6, len(who), len(lx)))
                r = np.zeros((3, 6, len(who)))
                for di, dj, q in ((0, 0, (1 - u) * (1 - w)), (0, 1, (1 - u) * w), (1, 0, u * (1 - w)), (1, 1, u * w)):
                    t = cdf[i + di, j + dj]
                    c += q * ((1 - am)[:, None] * t[:, :, jm] + am[:, None] * t[:, :, jm + 1])
                    t = mid[i + di, j + dj]
                    r += q * ((1 - am) * t[:, :, jm] + am * t[:, :, jm + 1])
                sh = np.clip((lx - b * v["eR"] * np.log(10) - lx[0]) / (lx[1] - lx[0]), 0, len(lx) - 1.000001)
                k = sh.astype(int)
                sh = sh - k
                acc += wa * wb * ((1 - sh) * c[..., k] + sh * c[..., k + 1])
                reach[:, :, who] += wa * wb * r
        pt = np.diff(np.concatenate([np.zeros(acc.shape[:-1] + (1,)), acc], -1), axis=-1)
        if born:                      # start size shrinking as mass^-0.2, information only
            ls = np.log(B.S_GRID)
            new = np.empty_like(pt)
            for c_ in range(len(who)):
                tgt = np.clip(ls - 0.2 * np.log(m[who[c_]] / 2e5), ls[0], ls[-1])
                q = np.interp(tgt, ls, np.arange(6.0))
                k = np.minimum(q.astype(int), 4)
                q = (q - k)[None, :, None]
                new[:, :, c_] = (1 - q) * pt[:, k, c_] + q * pt[:, k + 1, c_]
            pt = new
        cov = coverage(XC * v["Re"] * fR / (v["D"] * 1e3) * 206264.8, v["src2"])
        P[:, :, who] = np.maximum(pt @ BLUR.T, 1e-14) * cov
        stray[who] = np.diff(XO ** 2) * cov
    if not np.isfinite(P).all():
        raise RuntimeError("the grid does not reach a galaxy")
    inside_all = P[..., :IN].sum(-1) / P.sum(-1)
    P /= P.sum(-1, keepdims=True)
    stray /= stray.sum(-1, keepdims=True)
    return P, stray, reach, inside_all


def load(foot, n=0.8, stall="main"):
    z = np.load(GR.name(foot, n, stall))
    return {"cdf": z["cdf"], "mid": z["mid"]}


if __name__ == "__main__":
    foot = sys.argv[1]
    P, stray, reach, ins = tables(load(foot))
    cuts = [0.15, 0.5, 1.0, 2.0]
    q = [0.16, 0.5, 0.84]
    cum = np.concatenate([np.zeros(P.shape[:-1] + (1,)), np.cumsum(P, -1)], -1)
    path = os.path.join(HERE, f"bsp_forecast_{foot}.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["galaxy", "cluster", "mass_Msun", "world", "start_size", "reached_middle", "seen_inside_0.15", "0.15_to_0.5", "0.5_to_1", "1_to_2",
                    "above_2", "x16", "x50", "x84"])
        for c, k in enumerate(CL):
            for iw, wd in enumerate(B.WORLDS):
                for i, s in enumerate(B.S_GRID):
                    y = cum[iw, i, c]
                    at = np.interp(cuts, XO, y)
                    w.writerow([k["gal"], k["id"], f"{k['m']:.4g}", wd, s, f"{reach[iw, i, c]:.3f}", f"{at[0]:.3f}"]
                               + [f"{d:.3f}" for d in np.diff(np.r_[at, 1.0])] + [f"{np.interp(z, y, XO):.3f}" for z in q])
    full = os.path.join(HERE, f"bsp_forecast_full_{foot}.npz")
    np.savez_compressed(full, P=P.astype(np.float32), stray=stray.astype(np.float32), edges=XO, start=B.S_GRID, worlds=np.array(B.WORLDS))
    print("Information only: adopts nothing. No cluster distance was read.")
    print(f"{foot}: {len(CL)} clusters, {len(NAMES)} galaxies; sha256 of the csv {hashlib.sha256(open(path, 'rb').read()).hexdigest()[:16]}")
    for lab, sel in (("below 1.5e5", MASS < 1.5e5), ("1.5e5 to 4e5", (MASS >= 1.5e5) & (MASS < 4e5)), ("above 4e5", MASS >= 4e5)):
        for iw, wd in enumerate(B.WORLDS):
            print(f"{lab:13s} {wd}: mean share seen inside 0.15 by start size " + " ".join(f"{x:.2f}" for x in ins[iw][:, sel].mean(1))
                  + " | reached the middle " + " ".join(f"{x:.2f}" for x in reach[iw][:, sel].mean(1)))
