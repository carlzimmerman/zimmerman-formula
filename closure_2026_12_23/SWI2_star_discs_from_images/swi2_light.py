#!/usr/bin/env python3
"""SWI2: where the star mass of each disc sits, from its g, r, z image. No speed is read here.
python3 -B swi2_light.py     writes swi2_light.npz (rings in units of the 26 mag semi-major axis; r light, colour g - r, z light, their errors)
Rings are ellipses of the atlas's place, angle and axis ratio, 0.05 of the 26 mag axis wide, out to 1.5. Sky: middle value between 1.6 and 1.95. Stars and neighbours: pixels far above their ring's middle are left out, the same pixels in all bands. Light ends where a ring falls below 3 sky errors; beyond, it goes on as the exponential of the last third. Colour: middle of three rings, held where either band falls below 5 sky errors.
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os, csv, warnings
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); IM = os.path.join(HERE, "..", "..", "_external_data", "swi2"); EXT = dict(g=3.214, r=2.165, z=1.211)
T = list(csv.DictReader(open(os.path.join(HERE, "swi2_targets.csv")))); EDGES = np.arange(0, 1.5001, 0.05); MID = 0.5 * (EDGES[1:] + EDGES[:-1])
def profile(k, sky_shift=0.0):
    q = T[k]; p = os.path.join(IM, "%03d.fits" % k)
    if not os.path.exists(p): return None
    with fits.open(p) as h: d = np.asarray(h[0].data, float)
    if d.shape != (3, 256, 256): return None
    pa, ba, px, sma = np.radians(float(q["pa"])), max(float(q["ba"]), 0.15), float(q["pixscale"]), float(q["d26_arcmin"]) * 30; yy, xx = np.mgrid[:256, :256] - 127.5; east, north = -xx * px, yy * px
    a = east * np.sin(pa) + north * np.cos(pa); b = east * np.cos(pa) - north * np.sin(pa); r = np.hypot(a, b / ba) / sma; good = np.all(d != 0, 0) & np.isfinite(d).all(0)
    if good[r < 1].mean() < 0.95: return None
    out, err = np.zeros((3, len(MID))), np.zeros((3, len(MID))); sk = good & (r > 1.6) & (r < 1.95); keep = np.ones_like(good); sec = ((np.arctan2(b, a) + np.pi) / (np.pi / 4)).astype(int) % 8; sky, es = [], []
    for c in range(3):
        v = d[c]; m = sk.copy()
        for _ in range(8): med = np.median(v[m]); s = 1.4826 * np.median(abs(v[m] - med)); m = sk & (v < med + 2.5 * s) & (v > med - 4 * s)
        sky.append(np.median(v[m])); u = [np.median(v[m & (sec == i)]) for i in range(8) if (m & (sec == i)).sum() > 20]; es.append(1.4826 * np.median(abs(np.array(u) - np.median(u))) / np.sqrt(max(len(u), 1)) + 1e-9)
    ref = d[1] - sky[1]; idx = np.digitize(r, EDGES) - 1
    for i in range(len(MID)):
        m = good & (idx == i); v = ref[m]; ok = np.ones(len(v), bool)
        if len(v) < 4: ok[:] = True
        else:
            for _ in range(6): med = np.median(v[ok]); s = max(1.4826 * np.median(abs(v[ok] - med)), 1e-9); ok = (v < med + 3.5 * s) & (v > med - 5 * s)
        for c in range(3): w = (d[c] - sky[c] - sky_shift * es[c])[m][ok]; out[c, i] = w.mean() if len(w) else 0.0; err[c, i] = np.hypot(w.std() / max(len(w), 1) ** 0.5 if len(w) else 1, es[c])
    e = float(q["ebv"]); out = out * 10 ** (0.4 * np.array([EXT[b] * e for b in "grz"]))[:, None]; err = err * 10 ** (0.4 * np.array([EXT[b] * e for b in "grz"]))[:, None]; sn = out / err
    end = next((i for i in range(4, len(MID)) if sn[1, i] < 3), len(MID)); lr = np.log(np.maximum(out[1], 1e-12)); f = np.arange(max(2, int(end * 2 / 3)), end); sl = min(np.polyfit(MID[f], lr[f], 1)[0], -1.0) if len(f) > 1 else -3.0; I = out[1].copy(); I[end:] = np.exp(lr[end - 1] + sl * (MID[end:] - MID[end - 1]))
    with warnings.catch_warnings(): warnings.simplefilter("ignore"); col = 2.5 * np.log10(np.maximum(out[1], 1e-12) / np.maximum(out[0], 1e-12)); rz = 2.5 * np.log10(np.maximum(out[2], 1e-12) / np.maximum(out[1], 1e-12))
    ce = next((i for i in range(3, len(MID)) if min(sn[0, i], sn[1, i]) < 5), len(MID)); col = np.array([np.median(col[max(0, i - 1):min(ce, i + 2)]) for i in range(ce)] + [np.median(col[ce - 3:ce])] * (len(MID) - ce)); ze = next((i for i in range(3, len(MID)) if min(sn[2, i], sn[1, i]) < 5), len(MID)); rz = np.array([np.median(rz[max(0, i - 1):min(ze, i + 2)]) for i in range(ze)] + [np.median(rz[ze - 3:ze])] * (len(MID) - ze))
    return dict(I=I, col=col, rz=rz, end=end, ce=ce, sma=sma, ba=ba, half=half(I))
def half(I):
    g = np.cumsum(I * (EDGES[1:] ** 2 - EDGES[:-1] ** 2)); return float(np.interp(0.5 * g[-1], np.r_[0, g], EDGES))
if __name__ == "__main__":
    o = {}
    for tag, sh in (("", 0.0), ("_sky", 1.0)):
        R = [profile(k, sh) for k in range(len(T))]; ok = np.array([r is not None for r in R]); z = lambda key: np.array([r[key] if r is not None else np.full(len(MID), np.nan) if key in ("I", "col", "rz") else np.nan for r in R], float); o.update({key + tag: z(key) for key in ("I", "col", "rz", "end", "ce", "half")}); o["ok"] = ok
        if not tag: o["sma"] = z("sma")
    np.savez(os.path.join(HERE, "swi2_light.npz"), mid=MID, edges=EDGES, **o); ok = o["ok"]; s = np.array([q["sample"] for q in T]); print("profiles:", {w: "%d of %d" % ((ok & (s == w)).sum(), (s == w).sum()) for w in ("fresh", "sparc")}, "| no image or holes:", [T[k]["name"] for k in np.where(~ok)[0]][:12])
    A = {}; import pathlib; sys.path.insert(0, os.path.join(HERE, "..", "SWI1_stars_weighed_inside")); import swi1 as S; rows = {(round(float(x["ra"]), 4), round(float(x["dec"]), 4)): x for x in csv.DictReader(open(S.E.LI.SGA))}; x = [rows[(round(float(q["ra"]), 4), round(float(q["dec"]), 4))] for q in T]; a50 = np.array([float(v["r_sma50"] or "nan") for v in x]); gr = np.array([float(v["g_mag_sb26"] or "nan") - float(v["r_mag_sb26"] or "nan") for v in x]) - (EXT["g"] - EXT["r"]) * np.array([float(q["ebv"]) for q in T])
    r26 = np.array([float(v["r_mag_sb26"] or "nan") for v in x]); px = np.array([float(q["pixscale"]) for q in T]); ba = np.array([max(float(q["ba"]), 0.15) for q in T]); tot = (np.nan_to_num(o["I"])[:, :20] * (EDGES[1:21] ** 2 - EDGES[:20] ** 2)).sum(1) * np.pi * ba * o["sma"] ** 2 / px ** 2; dm = 22.5 - 2.5 * np.log10(np.maximum(tot, 1e-9) * (px / 0.262) ** 2) - (r26 - EXT["r"] * np.array([float(q["ebv"]) for q in T])); dm[(r26 < 0) | ~ok] = np.nan; dm -= np.nanmedian(dm); np.savez(os.path.join(HERE, "swi2_light.npz"), mid=MID, edges=EDGES, dmag=dm, **o); print("total light inside the 26 mag axis less the atlas's (mag): 16 to 84 per cent", np.round(np.nanpercentile(dm, (16, 84)), 3), "; off by more than 0.2:", int((abs(dm) > 0.2).sum()))
    w = np.array([np.average(np.nan_to_num(c[:20]), weights=np.maximum(np.nan_to_num(I[:20], nan=1e-9), 1e-12) * (EDGES[1:21] ** 2 - EDGES[:20] ** 2)) for c, I in zip(o["col"], o["I"])]); lh = np.log10(o["half"] * o["sma"] / a50); pc = lambda v: "%.3f (%.3f to %.3f)" % tuple(np.nanpercentile(v, (50, 16, 84)))
    mt = S.P.meta(); hl = np.array([1.678 * mt[q["name"]]["Rd"] / (mt[q["name"]]["D"] * 1e3 / 206264.8) if q["sample"] == "sparc" else np.nan for q in T]); q_ = lambda v: "middle %+.3f, scatter %.3f" % (np.nanmedian(v), 1.4826 * np.nanmedian(abs(v - np.nanmedian(v)))); print("half-light axis over the infrared disc's (SPARC), dex: images", q_(np.log10(o["half"] * o["sma"] / hl)), "; atlas", q_(np.log10(a50 / hl)))
    for n in ("fresh", "sparc"):
        k = ok & (s == n)
        if k.sum() > 2: print(f"[{n}] half-light axis over the atlas's, dex: {pc(lh[k])}; colour less the atlas's: {pc((w - gr)[k])}; light ends at {pc(MID[np.minimum(o['end'][k].astype(int), len(MID)) - 1])} of the 26 mag axis; colour outside (0.8 to 1.0) less inside (0.1 to 0.3): {pc(o['col'][k][:, 16:20].mean(1) - o['col'][k][:, 2:6].mean(1))}; one sky error moves the half-light axis by {pc(np.log10(o['half_sky'] / o['half'])[k])}")
    print("Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed.")
