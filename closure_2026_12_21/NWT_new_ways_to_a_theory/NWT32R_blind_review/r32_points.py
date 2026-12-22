#!/usr/bin/env python3
"""NWT32R step 4: does the rule "keep a point only if one source of every third lies within 0.5 arcmin" lean towards galaxies?
Even points in the covered sky (own definition: cells of 3 arcmin holding at least half the usual number of sources), bright
galaxies within 1 arcmin of points that pass and fail. Control: sources moved at random by up to 1.5 arcmin each way, which keeps
holes and density but breaks any link between single galaxies.
  nice -n 10 python3 -B r32_points.py   -> r32_points.out
Source positions: NWT32's compact copy of the KiDS-1000 gold catalogue, checked here against the raw file. Information only."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); DD = os.path.join(REPO, "real_research", "data", "lensing_rar")
T0 = time.time(); OUT = []; rng = np.random.default_rng(32032)


def P(s):
    print(s, flush=True); OUT.append(s)


unit = lambda r, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))], -1)
chord = lambda am: 2 * np.sin(np.radians(am / 60) / 2)
q = np.load(os.path.join(HERE, "..", "NWT32_random_points", "cache", "src_D.npz")); ra, dec = q["ra"] / 1e7, q["dec"] / 1e7; n = len(ra)
fn = os.path.join(DD, "KiDS_DR4.1_SOM_gold_WL_cat.fits"); bad = 0
with fits.open(fn, memmap=True, lazy_load_hdus=True) as h:
    off, rl, N, dt = h.fileinfo(1)["datLoc"], h[1].header["NAXIS1"], h[1].header["NAXIS2"], h[1].columns.dtype.newbyteorder(">")
with open(fn, "rb") as f:
    for i in (0, N // 3, N // 2, N - 20000):
        f.seek(off + i * rl); a = np.frombuffer(f.read(20000 * rl), dt, 20000); bad += int((np.abs(a["RAJ2000"] - ra[i:i + 20000]) > 1e-6).sum() + (np.abs(a["DECJ2000"] - dec[i:i + 20000]) > 1e-6).sum())
P(f"sources {n:,} (raw file {N:,} rows); 80,000 positions checked against the raw file, {bad} differ")
# covered sky: equal-area cells of 3 arcmin
H = 0.05; row = np.floor((dec + 90) / H).astype(int); nc = np.maximum(1, np.floor(360 * np.cos(np.radians(-90 + (np.arange(3600) + 0.5) * H)) / H)).astype(int); off_ = np.concatenate([[0], np.cumsum(nc)])
cell = lambda r, d: (lambda w: off_[w] + np.minimum((np.mod(r, 360) / 360 * nc[w]).astype(int), nc[w] - 1))(np.floor((d + 90) / H).astype(int))
cnt = np.bincount(cell(ra, dec), minlength=off_[-1]); usual = np.median(cnt[cnt > 0]); good = cnt >= 0.5 * usual; ok = np.nonzero(good)[0]
P(f"cells of 3 arcmin: usual count {usual:.0f}; covered {len(ok):,} cells = {len(ok) * H * H:.0f} deg^2; {np.mean(cnt[cnt > 0] < 0.5 * usual):.2f} of the touched cells left out")
M = 2000000; c = ok[rng.integers(0, len(ok), M)]; w = np.searchsorted(off_, c, side="right") - 1; pr = (c - off_[w] + rng.random(M)) / nc[w] * 360; lo, hi = np.sin(np.radians(-90 + w * H)), np.sin(np.radians(-90 + (w + 1) * H)); pd = np.degrees(np.arcsin(lo + (hi - lo) * rng.random(M))); X = unit(pr, pd)
b = fits.open(os.path.join(DD, "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; z = np.array(b["zphot_ANNz2"], "f8"); g = (np.array(b["masked"]) == 0) & (z > 0.1) & (z < 0.5)
gt = cKDTree(unit(np.array(b["RAJ2000"], "f8")[g], np.array(b["DECJ2000"], "f8")[g])); ng = np.concatenate([gt.query_ball_point(X[i:i + 250000], chord(1.0), return_length=True) for i in range(0, M, 250000)]).astype(float)
P(f"{M:,} even points; bright galaxies (unmasked, 0.1 < z < 0.5, {g.sum():,}) within 1 arcmin: mean {ng.mean():.4f}  [{time.time() - T0:.0f} s]")
# full cells only: the point's own cell and the eight around it all hold at least 80 per cent of the usual count
full = np.ones(M, bool)
for da in (-H, 0, H):
    for dd in (-H, 0, H):
        full &= cnt[cell(pr + da / np.cos(np.radians(pd)), pd + dd)] >= 0.8 * usual
pat = (np.floor(pr / 4).astype(int) * 100 + np.floor((pd + 90) / 3).astype(int))


def lean(p, s):
    """mean bright count of passing points over that of all points; error from 4 x 3 degree patches"""
    u, i = np.unique(pat[s], return_inverse=True); a = np.stack([np.bincount(i, x) for x in (ng[s] * p[s], p[s].astype(float), ng[s], np.ones(s.sum()))]); t = a.sum(1); r = t[0] / t[1] / (t[2] / t[3]); L = t[:, None] - a; j = L[0] / L[1] / (L[2] / L[3])
    return r - 1, np.sqrt((len(u) - 1) * np.mean((j - j.mean()) ** 2))


def rule(name, r_, d_):
    p = np.isfinite(cKDTree(unit(r_, d_)).query(X, distance_upper_bound=chord(0.5))[0])
    for t, s in (("all even points", np.ones(M, bool)), ("only where the sky around is full", full)):
        e, de = lean(p, s); P(f"  {name}, {t}: keeps {p[s].mean():.3f}; bright galaxies near kept {ng[s & p].mean():.3f}, near dropped {ng[s & ~p].mean():.3f}, all {ng[s].mean():.3f}; kept over all {100 * e:+.1f} +- {100 * de:.1f} per cent")


P(f"share of points where the sky around is full: {full.mean():.2f}")
rule("every third source, 0.5 arcmin (NWT30's rule)", ra[::3], dec[::3])
J = 0.025; rule("control, the same sources moved at random", ra[::3] + rng.uniform(-J, J, len(ra[::3])) / np.cos(np.radians(dec[::3])), dec[::3] + rng.uniform(-J, J, len(ra[::3])))
rule("every source, 0.5 arcmin", ra, dec)
# the same rule on NWT32's own even points (kept there if any source lies within 1 arcmin), its galaxy count (0 < z < 0.5), and only under the lenses' mask
f_ = np.load(os.path.join(HERE, "..", "NWT32_random_points", "cache", "points.npz")); M = 1500000; pr, pd, mk = f_["ra"][:M], f_["dec"][:M], f_["mask"][:M]; X = unit(pr, pd); g = (np.array(b["masked"]) == 0) & (z > 0) & (z < 0.5)
gt = cKDTree(unit(np.array(b["RAJ2000"], "f8")[g], np.array(b["DECJ2000"], "f8")[g])); ng = np.concatenate([gt.query_ball_point(X[i:i + 250000], chord(1.0), return_length=True) for i in range(0, M, 250000)]).astype(float)
pat = np.floor(pr / 4).astype(int) * 100 + np.floor((pd + 90) / 3).astype(int); p = np.isfinite(cKDTree(unit(ra[::3], dec[::3])).query(X, distance_upper_bound=chord(0.5))[0])
for t, s_ in (("all", np.ones(M, bool)), ("only under the lenses' mask", mk)):
    e, de = lean(p, s_); P(f"  NWT30's rule on NWT32's even points, {t}: keeps {p[s_].mean():.3f}; bright galaxies near kept {ng[s_ & p].mean():.3f}, near dropped {ng[s_ & ~p].mean():.3f}, all {ng[s_].mean():.3f}; kept over all {100 * e:+.1f} +- {100 * de:.1f} per cent")
P(f"done [{time.time() - T0:.0f} s]. Information only."); open(os.path.join(HERE, "r32_points.out"), "w").write("\n".join(OUT) + "\n")
