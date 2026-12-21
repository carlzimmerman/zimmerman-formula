#!/usr/bin/env python3
"""GDL1: radial scale length of the DR4 giants with the selection modelled (FROZEN_CRITERIA.md, b36f3481da).
  python3 -B gdl1.py mocks GIANTS.npz CEH1_GIANTS.npz      known answers and mutations; no real density is read
  python3 -B gdl1.py data  GIANTS.npz CEH1_GIANTS.npz      the measurement, its brackets, slabs, halves, metallicity groups
Both inputs live outside the repository. kappa = 1/2, 5.41, L* FITTED; adopts nothing."""
import importlib.util, json, math, os, sys, time, warnings
from multiprocessing import get_context
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
R0, ZS = 8.122, 0.0208; CT, ST = math.sqrt(1 - (ZS / R0) ** 2), ZS / R0
SLAB = np.array([0, .25, .5, 1, 1.5, 2.0]); SHELL = np.array([.3, 1, 1.5, 2, 3, 4, 99.]); HGRID = (1.25, 1.5, 2., 2.5, 3., 4., 6.); HS = 4.0
OUT = dict(name="OUT", mlo=-2.5, mhi=-1.5, rplim=14.5, k=1.6, snr=5., dfac=1., qual=True, logg=3., wedge=30., edges=np.arange(12, 18.01, 1.), feh=(-.6, 9.), sx=1., cells=True)
INN = dict(OUT, name="INNER", mlo=-1.5, mhi=-.5, wedge=20., edges=np.arange(9, 12.01, .5))
def gal(l, b, d):
    l, b = np.radians(l), np.radians(b); x = d * np.cos(b) * np.cos(l) - R0; y = d * np.cos(b) * np.sin(l); zh = d * np.sin(b); X = CT * x + ST * zh; return np.hypot(X, y), np.degrees(np.arctan2(y, -X)), CT * zh - ST * x
def sky(R, az, z):
    a = np.radians(az); X, y = -R * np.cos(a), R * np.sin(a); x, zh = CT * X - ST * z + R0, ST * X + CT * z; d = np.sqrt(x * x + y * y + zh * zh); return np.degrees(np.arctan2(y, x)) % 360, np.degrees(np.arcsin(zh / d)), d
D = {}
def load(p):
    Z = np.load(p); D.update({k: Z[k] for k in Z.files}); m, q, r = (np.where(D[a + "_all"] >= n, D[a + "_hit"] / np.maximum(D[a + "_all"], 1), np.nan) for a, n in (("m", 30), ("q", 30), ("rv", 30)))
    q1 = D["q_hit"].sum(1) / np.maximum(D["q_all"].sum(1), 1); D["cq"] = np.where(np.isfinite(q), q, q1[:, None, :]); m1 = D["m_hit"].sum(2) / np.maximum(D["m_all"].sum(2), 1); D["cm"] = np.where(np.isfinite(m), m, m1[:, :, None]); D["cr"] = np.nan_to_num(r)
def comp(rp, col, b, l, qual=True):
    i, j, k, n = np.clip(np.searchsorted(D["RPE"], rp, "right") - 1, 0, 35), np.clip(np.searchsorted(D["BE"], np.abs(b), "right") - 1, 0, 3), np.clip(np.searchsorted(D["LE"], l, "right") - 1, 0, 9), np.clip(np.searchsorted(D["CE"], col, "right") - 1, 0, 8)
    return D["cm"][i, j, k] * (D["cq"][i, n, j] if qual else 1) * D["cr"][i, j]
def pix(l, b): return ((np.floor(l).astype(int) - 80) * 30 + np.floor(b).astype(int) + 15)
def dust(c):
    d = c["dfac"] / D["z_w"]; m = (D["z_qf"] < 8) & (D["z_w"] >= 5 * D["z_werr"]) & (d > SHELL[0]); key = pix(D["l"][m], D["b"][m]) * 6 + np.searchsorted(SHELL, d[m], "right") - 1
    g = pd.Series(D["z_E"][m]).groupby(key); n = g.size(); lo, hi = np.full(36000, np.nan), np.full(36000, np.nan); ok = n.index[n >= 10]; lo[ok], hi[ok] = g.quantile(.5)[ok], g.quantile(.84)[ok]; return lo, hi
def cells(l, b, d, c, mp):
    inb = (np.abs(b) < 15) & (l > 80) & (l < 280) & (d > SHELL[0]); key = np.clip(pix(l, b) * 6 + np.searchsorted(SHELL, d, "right") - 1, 0, 35999); e5, e8 = mp[0][key], mp[1][key]; dm = 5 * np.log10(100 * d); ok = inb & np.isfinite(e8)
    return ok & (c["mhi"] + dm + c["k"] * e8 <= c["rplim"]) & (c["mlo"] + dm + c["k"] * e5 >= 9) if c["cells"] else ok
def binned(R, az, z, w, c):
    """Sums of w and w^2 and counts by (region, R bin, slab); region = 6 azimuth sectors x 2 hemispheres."""
    ne = len(c["edges"]) - 1; m = (R >= c["edges"][0]) & (R < c["edges"][-1]) & (np.abs(az) < c["wedge"]) & (np.abs(z) < 2); r = np.clip(((az[m] + c["wedge"]) / (c["wedge"] / 3)).astype(int), 0, 5) + 6 * (z[m] > 0)
    k = (r * ne + np.searchsorted(c["edges"], R[m], "right") - 1) * 5 + np.searchsorted(SLAB, np.abs(z[m]), "right") - 1; w = np.broadcast_to(w, R.shape)[m]; n = 12 * ne * 5
    return [np.bincount(k, v, n).reshape(12, ne, 5) for v in (w, w * w, np.ones(len(k)))]
def volume(c, mp, n=4_000_000, seed=5):
    g = np.random.default_rng(seed); a, b_ = c["edges"][0], c["edges"][-1]; R = np.sqrt(g.uniform(a * a, b_ * b_, n)); az = g.uniform(-c["wedge"], c["wedge"], n); z = g.uniform(-2, 2, n); l, b, d = sky(R, az, z)
    return binned(R, az, z, cells(l, b, d, c, mp).astype(float), c)[0] * (math.radians(2 * c["wedge"]) / 2 * (b_ * b_ - a * a) * 4 / n)
def stars(S, c, mp, w1=False):
    """The tracer cut and the complete-cell rule on a star table (real or mock): binned sums."""
    w = S["z_w"] / c["dfac"]; M = S["rp"] + 5 * np.log10(np.maximum(w, 1e-4) / 100) - c["k"] * S["z_E"]; m = (M >= c["mlo"]) & (M < c["mhi"]) & (S["z_w"] >= c["snr"] * S["z_werr"]) & (w > 0)
    if "z_feh" in S: m &= (S["z_feh"] >= c["feh"][0]) & (S["z_feh"] < c["feh"][1]) & (S["logg"] < c["logg"]) & (S["rp"] < 15.5); m &= (S["z_qf"] < 8) | (not c["qual"])
    i = np.where(m)[0]; d = 1 / w[i]; l, b = S["l"][i], S["b"][i]; q = cells(l, b, d, c, mp); i, d, l, b = i[q], d[q], l[q], b[q]; R, az, z = gal(l, b, d)
    W = S["W"][i] if "W" in S else 1 / comp(S["rp"][i], S["bp"][i] - S["rp"][i], b, l, c["qual"]); return binned(R, az, z, W, c)
def slopes(B, V, c, f, keep=None):
    """1/h per slab and the kinematic-sample weighted mean."""
    k = np.ones(12, bool) if keep is None else keep; S, S2, N, V = (x[k].sum(0) for x in (*B, V)); x = .5 * (c["edges"][1:] + c["edges"][:-1]); out, err = np.full(5, np.nan), np.full(5, np.nan)
    for s in range(5):
        q = (N[:, s] >= 20) & (V[:, s] > 0.002)
        if q.sum() < 3: continue
        y = np.log(S[q, s] / V[q, s]); wt = 1 / (S2[q, s] / S[q, s] ** 2 + .05 ** 2); xb = np.average(x[q], weights=wt); sx = np.sum(wt * (x[q] - xb) ** 2); out[s] = -np.sum(wt * (x[q] - xb) * y) / sx; err[s] = 1 / math.sqrt(sx)
    g = np.isfinite(out); return float(np.sum(f[g] * out[g]) / f[g].sum()) if g.any() else np.nan, out, err
def lf(c, mp):
    """Real stars that give the luminosity function, colours and parallax errors (nearby or by brightness; no density enters)."""
    w = D["z_w"] / c["dfac"]; M = D["rp"] + 5 * np.log10(w / 100) - c["k"] * D["z_E"]; q = (D["z_qf"] < 8) & (D["z_feh"] >= c["feh"][0]) & (D["z_feh"] < c["feh"][1]); lo, hi = ((2, 4.5) if c["mhi"] < -1 else (1.5, 3)); cc = dict(c, mlo=c["mlo"] - 1, mhi=c["mhi"] + 1)
    m = q & (w > 1 / hi) & (w < 1 / lo) & (D["z_w"] > 15 * D["z_werr"]) & (M > c["mlo"] - 1) & (M < c["mhi"] + 1); i = np.where(m)[0]; i = i[cells(D["l"][i], D["b"][i], 1 / w[i], cc, mp)]; W = 1 / comp(D["rp"][i], D["bp"][i] - D["rp"][i], D["b"][i], D["l"][i])
    j = np.where(q & (M > c["mlo"] - 1.5) & (M < c["mhi"] + 1.5))[0]; key = np.clip(((D["rp"][j] - 8) * 4).astype(int), 0, 35) * 20 + np.clip(((M[j] - c["mlo"] + 1.5) * 4).astype(int), 0, 19); o = np.argsort(key, kind="stable"); return M[i], (D["bp"] - D["rp"] - 1.126 * D["z_E"])[i], W, D["z_werr"][j][o] / c["dfac"], np.searchsorted(key[o], np.arange(721))
def inject(c, mp, seed, n=5_000_000, mut=""):
    """Mock stars with a broad radial law, re-weighted later to any h. Returns the binned index and radius of every accepted star, and the true slab laws."""
    g = np.random.default_rng(seed); LF = lf(c, mp); r = np.linspace(8.13, 30, 4000); p = np.cumsum(r * np.exp(-r / HS)); R = np.interp(g.random(n) * p[-1], p, r); az = g.uniform(-c["wedge"] - 15, c["wedge"] + 15, n); hz = .35 + .035 * (R - 8); z = g.exponential(hz) * g.choice((-1, 1), n)
    l, b, d = sky(R, az, z); ok = (np.abs(b) < 15) & (l > 80) & (l < 280) & (d > .3); R, l, b, d = R[ok], l[ok], b[ok], d[ok]; key = pix(l, b) * 6 + np.searchsorted(SHELL, d, "right") - 1; e5, e8 = mp[0][key], mp[1][key]; ok = np.isfinite(e8); R, l, b, d, e5, e8 = (v[ok] for v in (R, l, b, d, e5, e8)); m = len(R)
    s = g.choice(len(LF[0]), m, p=LF[2] / LF[2].sum()); E = np.maximum(e5 + g.standard_normal(m) * (e8 - e5), 0); rp = LF[0][s] + 5 * np.log10(100 * d) + c["k"] * E; col = LF[1][s] + 1.126 * E
    key = np.clip(((rp - 8) * 4).astype(int), 0, 35) * 20 + np.clip(((LF[0][s] - c["mlo"] + 1.5) * 4).astype(int), 0, 19); a, e = LF[4][key], LF[4][key + 1]; ok = (e - a >= 5) & (rp < 15.5) & (rp > 8.01); R, l, b, d, E, rp, col, a, e = (v[ok] for v in (R, l, b, d, E, rp, col, a, e)); m = len(R)
    sw = LF[3][(a + g.random(m) * (e - a)).astype(int)]; w = 1 / d + c["sx"] * sw * g.standard_normal(m); S = dict(l=l, b=b, rp=rp, bp=rp + col, z_w=w, z_werr=sw, z_E=E, W=np.ones(m)); keep = w > 0
    if mut == "M1": keep &= rp < 14.5
    if mut == "M3": S["W"] = comp(rp, col, b, l)
    return {k: v[keep] for k, v in S.items()}, R[keep]
def truth(h, c, f, flat=False):
    """The same straight-line fit on the error-free law of the mock (surface scale h, flaring)."""
    x = np.linspace(c["edges"][0], c["edges"][-1], 1201); n = len(c["edges"]) - 1; hz = .35 + .035 * (x - 8); nu = np.stack([(np.exp(-a / hz) - np.exp(-b / hz)) for a, b in zip(SLAB[:-1], SLAB[1:])], 1) * np.exp(-x / h)[:, None] * x[:, None]
    j = np.clip(((x - x[0]) / (x[-1] - x[0]) * n).astype(int), 0, n - 1); S = np.stack([nu[j == i].mean(0) / x[j == i].mean() for i in range(n)]); one = np.ones((12, 1, 1)); B = [S[None] * one, S[None] * one * 0, S[None] * one * 0 + 99]; return slopes(B, np.ones((12, n, 5)), c, f)
def grid(c, mp, V, f, seed, hs=HGRID, mut="", n=5_000_000):
    S, R = inject(c, mp, seed, n, mut); cc = dict(c, dfac=1., cells=mut != "M1"); 
    if mut == "M1": V = volume(cc, mp)
    out = {}
    for h in hs: T = dict(S); T["W"] = S["W"] * np.exp(-R / h + R / HS); out[h] = (slopes(stars(T, cc, mp), V, c, f), truth(h, c, f))
    return out
def calib(meas, G): x = np.array([G[h][0][0] for h in HGRID]); y = np.array([G[h][1][0] for h in HGRID]); o = np.argsort(x); s = np.polyfit(x, y, 1); return float(np.interp(meas, x[o], y[o])) if x.min() <= meas <= x.max() else float(np.polyval(s, meas))
FEH = ((-.6, -.4), (-.4, -.2), (-.2, 0.), (0., .4))
def kin_weights(p):
    """Star numbers of CEH1's kinematic sample per slab (positions and its cuts only)."""
    s = importlib.util.spec_from_file_location("mwd1_run", os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_run.py")); M = importlib.util.module_from_spec(s); s.loader.exec_module(M); Z = np.load(p); G = {k: Z[k] for k in ("ra", "dec", "plx", "pmra", "pmdec", "rv", "chem", "z_feh")}
    cf = dict(M.CFG, r0=R0, zsun=ZS, vsun=(12.9, 245.6, 7.78)); R, phi, z, _, _, vz = M.to_cyl(G["ra"], G["dec"], G["plx"], G["pmra"], G["pmdec"], G["rv"], M.frame(cf["r0"], cf["zsun"], cf["vsun"])); m, _ = M.cut_masks(G, R, phi, z, vz, cf); az = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
    H = lambda q: np.histogram(np.abs(z[q]), SLAB)[0].astype(float); o = m & (R >= 12) & (R < 18) & (az < 30); return dict(OUT=H(o), INNER=H(m & (R >= 9) & (R < 12) & (az < 20)), **{f"g{i}": H(o & (G["z_feh"] >= a) & (G["z_feh"] < b)) for i, (a, b) in enumerate(FEH)})
def job(a):
    """One configuration: dust map, volume, calibration mocks and (data mode) the real measurement with its jackknife."""
    nm, c, f, mode, seed, mut = a; t = time.time(); mp = dust(c); V = volume(c, mp); f = np.array(f)
    if mode == "mock": return nm, grid(c, mp, V, f, seed, mut=mut), time.time() - t
    G = grid(c, mp, V, f, seed); B = stars(D, c, mp); m, sl, se = slopes(B, V, c, f); jk = [slopes(B, V, c, f, np.arange(12) != i)[0] for i in range(12)]; sj = math.sqrt(11 / 12 * np.sum((np.array(jk) - np.mean(jk)) ** 2)); y = calib(m, G); g = (calib(m + .01, G) - calib(m - .01, G)) / .02
    e = c["edges"]; hv = [slopes([x[:, s] for x in B], V[:, s], dict(c, edges=e[a_:b_ + 1]), f)[0] for s, a_, b_ in ((slice(0, len(e) // 2), 0, len(e) // 2), (slice(len(e) // 2, None), len(e) // 2, len(e) - 1))]
    return nm, dict(raw=m, inv=y, stat=sj * g, slab=sl, slab_err=se, halves=hv, N=int(B[2].sum()), n_bin=B[2].sum((0, 2)).tolist(), nu=(B[0].sum(0) / np.maximum(V.sum(0), 1e-9)).tolist(), V=V.sum(0).tolist(), gain=g, cal={h: (G[h][0][0], G[h][1][0]) for h in HGRID}), time.time() - t
def pool(jobs, n=5):
    with get_context("fork").Pool(n) as p: return p.map(job, jobs, chunksize=1)
if __name__ == "__main__":
    mode, gp, cp = sys.argv[1:4]; t0 = time.time(); LOG = []; BAD = []
    def say(s=""): print(s, flush=True); LOG.append(s)
    def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
    load(gp); F = kin_weights(cp); say(f"GDL1 {mode}. Information; adopts nothing. Kinematic sample per slab of height {SLAB.tolist()}: OUT {F['OUT'].astype(int).tolist()}, INNER {F['INNER'].astype(int).tolist()}"); f = F["OUT"]; O = {}
    if mode == "mocks":
        J = [("cal", OUT, f, "mock", 11, ""), ("new", OUT, f, "mock", 97, ""), ("M1", OUT, f, "mock", 11, "M1"), ("M3", OUT, f, "mock", 11, "M3"), ("inner", INN, F["INNER"], "mock", 11, "")]; Q = {n: g for n, g, _ in pool(J)}
        for n in ("cal", "inner"): say(f"\n  {n}: surface h -> true slab-averaged h, recovered before calibration"); [say(f"    {h:5.2f} -> {1 / g[1][0]:5.2f}, {1 / g[0][0]:5.2f}   (slabs true {np.round(1 / g[1][1], 2).tolist()}, recovered {np.round(1 / g[0][1], 2).tolist()})") for h, g in Q[n].items()]
        say(); O["cal"] = {h: (g[0][0], g[1][0]) for h, g in Q["cal"].items()}
        for h in (1.5, 3.0): y, tr = calib(Q["new"][h][0][0], Q["cal"]), Q["new"][h][1][0]; check(f"KA1 new seed, h {h}: {1 / y:.3f} for a true {1 / tr:.3f}", abs(tr / y - 1) < .1)
        mp = dust(OUT); V = volume(OUT, mp); S, R = inject(OUT, mp, 13); az_z = gal(S["l"], S["b"], 1 / S["z_w"]); hz = .35 + .035 * (R - 8); T = dict(S); zt = None
        T["W"] = 1 / np.exp(-R / HS); m = slopes(stars(T, OUT, mp), V, OUT, f); tr = truth(1e9, OUT, f); O["KA3"] = (m[0], tr[0]); check(f"KA3 flat surface density: 1/h {m[0]:+.3f}, true {tr[0]:+.3f}, difference {m[0] - tr[0]:+.3f} per kpc", abs(m[0] - tr[0]) < .03)
        for n in ("M1", "M3"): r = [Q[n][h][0][0] / Q["cal"][h][0][0] - 1 for h in (1.5, 2., 3.)]; O[n] = r; say(f"  {n}: 1/h moves by " + ", ".join(f"{100 * x:+.1f} %" for x in r) + " at h 1.5, 2, 3"); (check("M1 bites (> 15 %)", max(map(abs, r)) > .15) if n == "M1" else say("  M3: " + ("bites (> 2 %)" if max(map(abs, r)) > .02 else "the completeness weights are irrelevant (< 2 %)")))
    else:
        C = lambda **k: dict(OUT, **k); BR = {"primary": C(), "M -2.5..-2.0": C(mhi=-2.), "M -2.0..-1.5": C(mlo=-2.), "RP limit 14.0": C(rplim=14.), "no quality cut": C(qual=False), "logg <= 2.2": C(logg=2.2), "distances x 0.94": C(dfac=.94), "k 1.4": C(k=1.4), "k 1.8": C(k=1.8), "S/N >= 8": C(snr=8.), "azimuth 20": C(wedge=20.), "errors x 1.2": C(sx=1.2)}
        J = [(n, c, f, "data", 11, "") for n, c in BR.items()] + [("distances x 1.15 (M2)", C(dfac=1.15), f, "data", 11, ""), ("INNER", INN, F["INNER"], "data", 11, "")] + [(f"g{i}", C(feh=x), F[f"g{i}"], "data", 11, "") for i, x in enumerate(FEH)]; Q = {n: g for n, g, _ in pool(J)}; p = Q["primary"]
        say("\n== the profile, OUT (stars per kpc^3, completeness corrected) =="); [say(f"  R {12 + i}-{13 + i}: N {int(n):5d}; density by slab " + " ".join(f"{x:8.1f}" for x in p["nu"][i]) + "; complete volume " + " ".join(f"{v:.2f}" for v in p["V"][i])) for i, n in enumerate(p["n_bin"])]
        say("\n== 1/h (per kpc) and h (kpc), calibrated =="); d = {}
        for n, q in Q.items():
            d[n] = q["inv"] - p["inv"]; say(f"  {n:<22} N {q['N']:6d}  1/h {q['inv']:.3f} +- {q['stat']:.3f}  h {1 / q['inv']:5.2f}   (raw {1 / q['raw']:.2f}; slabs " + " ".join(f"{1 / s:.2f}" if np.isfinite(s) else "-" for s in q["slab"]) + f"; halves {1 / q['halves'][0]:.2f}, {1 / q['halves'][1]:.2f})")
        br = [n for n in BR if n != "primary"]; w = max(br, key=lambda n: abs(d[n])); sy = abs(d[w]); s = math.hypot(p["stat"], sy); y = p["inv"]; hi, lo = 1 / max(y - s, 1e-9), 1 / (y + s); h2 = 1 / max(y - 2 * s, 1e-9); l2 = 1 / (y + 2 * s); O.update(inv=y, stat=p["stat"], syst=sy, worst=w, h=1 / y, h_lo=lo, h_hi=hi, h2_hi=h2, h2_lo=l2, Q=Q)
        say(f"\n  h = {1 / y:.2f} kpc (68 %: {lo:.2f} to {hi:.2f}; 95 %: {l2:.2f} to {h2:.2f}); 1/h {y:.3f} +- {p['stat']:.3f} (stat) +- {sy:.3f} (syst, largest: {w})")
        # the error is taken on the side facing 3, as frozen (DEPARTURES D1)
        word = "3 KPC TOO LONG" if h2 < 3 else ("3 KPC TOO SHORT" if l2 > 3 else ("3 KPC FITS" if (hi - 1 / y if y > 1 / 3 else 1 / y - lo) <= .5 else "UNDECIDED")); O["word"] = word; say(f"  H-WORD: {word}"); tw = max([-(d[n]) for n in br] + [0]); s1 = math.hypot(p["stat"], tw); O["signed"] = (s1, (y - 1 / 3) / s1); say(f"  3 kpc is {(y - 1 / 3) / s:.1f} sigma away by the frozen symmetric error. POST HOC, signed: the largest shift TOWARDS 3 is {tw:.3f}, giving {(y - 1 / 3) / s1:.1f} sigma; all brackets lie between h {1 / max(Q[n]['inv'] for n in br):.2f} and {1 / min(Q[n]['inv'] for n in br):.2f}"); check(f"M2 distances x 1.15 raise h ({1 / Q['distances x 1.15 (M2)']['inv']:.2f})", Q["distances x 1.15 (M2)"]["inv"] < y)
    say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); json.dump(O, open(os.path.join(HERE, f"gdl1_{mode}.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)); open(os.path.join(HERE, f"gdl1_{mode}.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
