#!/usr/bin/env python3
"""GAX1 density: GDL1's scale length of the outer giants (its code, unedited) with DR4's own parallaxes in place of the spectral ones.
  python3 -B gax1_density.py mocks GDL1_GIANTS.npz DENSITY.npz KIN_DR4.npz     known answers; no real density is read
  python3 -B gax1_density.py data  GDL1_GIANTS.npz DENSITY.npz KIN_DR4.npz     the measurement and its variations
Inputs live outside the repository. kappa = 1/2, 5.41, L* FITTED; adopts nothing."""
import importlib.util, json, math, os, sys, time, warnings
from multiprocessing import get_context
import numpy as np
warnings.filterwarnings("ignore"); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import gax1_core as C
_s = importlib.util.spec_from_file_location("gdl1", os.path.join(HERE, "..", "GDL1_giant_density_length", "gdl1.py")); G = importlib.util.module_from_spec(_s); _s.loader.exec_module(G); G.HS = 3.0; HG = (.8, 1., 1.2, 1.4, 1.7, 2.1, 2.7, 4.); D = G.D
OUT = dict(G.OUT, zp=0., law="broken", ruwe=99., sx=1.)
_lf = G.lf
def lf(c, mp): L = _lf(c, mp); k = np.isfinite(L[2]); return L[0][k], L[1][k], L[2][k], L[3], L[4]      # one star with zero completeness in the extra slice M -1.5..-1.0; no frozen setup has any
G.lf = lf
def load(gp, dp): G.load(gp); Z = np.load(dp); D["w0"], D["s0"], D["ruwe"] = Z["wD"], Z["sD"], Z["ruwe"]
def use(c): D["z_w"] = np.where((D["w0"] > -1) & (D["ruwe"] < c["ruwe"]), D["w0"] - c["zp"], -1.); D["z_werr"] = D["s0"]
def kin(p, zp=0.):                               # star numbers per slab of the kinematic sample (positions and cuts only)
    Z = np.load(p); w, e = Z["plx"] - zp, Z["eplx"]; k = (w >= 5 * e) & (Z["logg"] >= 0) & (Z["logg"] <= 2.2); R, az, z = G.gal(Z["l"][k], Z["b"][k], 1 / w[k]); q = (R >= 12) & (R < 18) & (np.abs(az) < 30) & ((np.abs(z) < 1) | (np.abs(z) / R < math.tan(math.radians(6)))); return np.histogram(np.abs(z[q]), G.SLAB)[0].astype(float)
def prof(R, h, law): return -R / h if law == "single" else C.lnnu(R, 1 / h)
def truth(h, c, f):
    x = np.linspace(c["edges"][0], c["edges"][-1], 1201); n = len(c["edges"]) - 1; hz = .35 + .035 * (x - 8); nu = np.stack([np.exp(-a / hz) - np.exp(-b / hz) for a, b in zip(G.SLAB[:-1], G.SLAB[1:])], 1) * np.exp(prof(x, h, c["law"]) - prof(12., h, c["law"]))[:, None] * x[:, None]
    j = np.clip(((x - x[0]) / (x[-1] - x[0]) * n).astype(int), 0, n - 1); S = np.stack([nu[j == i].mean(0) / x[j == i].mean() for i in range(n)]); one = np.ones((12, 1, 1)); return G.slopes([S[None] * one, S[None] * one * 0, S[None] * one * 0 + 99], np.ones((12, n, 5)), c, f)
def grid(c, mp, V, f, seed, hs=HG, n=5_000_000):
    S, R = G.inject(c, mp, seed, n); cc = dict(c, dfac=1.); o = {}
    for h in hs: T = dict(S); T["W"] = S["W"] * np.exp(prof(R, h, c["law"]) - prof(12., h, c["law"]) + (R - 12) / G.HS); o[h] = (G.slopes(G.stars(T, cc, mp), V, c, f), truth(h, c, f))
    return o
def calib(m, g): x = np.array([g[h][0][0] for h in g]); y = np.array([g[h][1][0] for h in g]); o = np.argsort(x); s = np.polyfit(x, y, 1); return float(np.interp(m, x[o], y[o])) if x.min() <= m <= x.max() else float(np.polyval(s, m))
def job(a):
    nm, c, f, mode, seed = a; use(c); mp = G.dust(c); V = G.volume(c, mp); f = np.array(f)
    if mode == "mocks": return nm, grid(c, mp, V, f, seed)
    g = grid(c, mp, V, f, seed); B = G.stars(D, c, mp); m, sl, se = G.slopes(B, V, c, f); jk = np.array([G.slopes(B, V, c, f, np.arange(12) != i)[0] for i in range(12)]); sj = math.sqrt(11 / 12 * np.sum((jk - jk.mean()) ** 2)); y = calib(m, g); gn = (calib(m + .01, g) - calib(m - .01, g)) / .02
    return nm, dict(raw=m, inv=y, stat=sj * gn, slab=sl.tolist(), slab_err=se.tolist(), N=int(B[2].sum()), n_bin=B[2].sum((0, 2)).tolist(), nu=(B[0].sum(0) / np.maximum(V.sum(0), 1e-9)).tolist(), V=V.sum(0).tolist(), gain=gn, cal={h: (g[h][0][0], g[h][1][0]) for h in g})
def pool(J, n=5):
    with get_context("fork").Pool(n) as p: return dict(p.imap_unordered(job, J, chunksize=1))
FEH = ((-.6, -.4), (-.4, -.2), (-.2, 0.), (0., .4)); V_ = lambda **k: dict(OUT, **k)
VAR = {"primary": V_(), "M -2.5..-2.0": V_(mhi=-2.), "M -2.0..-1.5": V_(mlo=-2.), "RP limit 14.0": V_(rplim=14.), "no quality cut": V_(qual=False), "logg <= 2.2": V_(logg=2.2), "zero point +0.010 mas": V_(zp=.010), "zero point -0.010 mas": V_(zp=-.010), "k 1.4": V_(k=1.4), "k 1.8": V_(k=1.8), "S/N >= 8": V_(snr=8.), "azimuth 20": V_(wedge=20.), "errors x 1.1": V_(sx=1.1), "single exponential": V_(law="single"), "RUWE < 1.4": V_(ruwe=1.4)}
if __name__ == "__main__":
    mode, gp, dp, kp = sys.argv[1:5]; t0 = time.time(); LOG, BAD, O = [], [], {}
    def say(s=""): print(s, flush=True); LOG.append(s)
    def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
    load(gp, dp); f = kin(kp); say(f"GAX1 density, {mode}. Information; adopts nothing. Distances = 1 / (DR4 parallax - tentative_parallax_bias). Kinematic sample per slab {G.SLAB.tolist()}: {f.astype(int).tolist()}")
    if mode == "mocks":
        J = [("cal", V_(), f, "mocks", 11), ("new", V_(), f, "mocks", 97), ("bright", V_(mhi=-2.), f, "mocks", 11), ("faint", V_(mlo=-2.), f, "mocks", 11), ("single", V_(law="single"), f, "mocks", 11), ("x1.1", V_(sx=1.1), f, "mocks", 11)]; Q = pool(J)
        for n, q in Q.items(): say(f"\n  {n}: input h -> true slab-averaged h, recovered before calibration"); say("    " + "; ".join(f"{h:.1f} -> {1 / x[1][0]:.2f}, {1 / x[0][0]:.2f}" for h, x in q.items())); O[n] = {h: (x[0][0], x[1][0]) for h, x in q.items()}
        say()
        for h in (1., 1.4, 2.7): y, tr = calib(Q["new"][h][0][0], Q["cal"]), Q["new"][h][1][0]; check(f"KA3 new seed, h {h}: {1 / y:.3f} for a true {1 / tr:.3f}", abs(tr / y - 1) < .1)
        for h in (1., 1.4, 2.7): y, tr = calib(Q["single"][h][0][0], Q["cal"]), Q["single"][h][1][0]; say(f"  a single-exponential disc of h {1 / tr:.2f} read with the broken-disc calibration: {1 / y:.2f}")
    else:
        fz = {z: kin(kp, z) for z in (0., .010, -.010)}; J = [(n, c, fz[c["zp"]], "data", 11) for n, c in VAR.items()] + [(f"g{i}", V_(feh=x), f, "data", 11) for i, x in enumerate(FEH)] + [("M -1.5..-1.0", V_(mlo=-1.5, mhi=-1., edges=np.arange(12, 16.01, 1.)), f, "data", 11)]; Q = pool(J); p = Q["primary"]
        say("\n== the profile (stars per kpc^3, completeness corrected) =="); [say(f"  R {12 + i}-{13 + i}: N {int(n):5d}; by slab " + " ".join(f"{x:8.1f}" for x in p["nu"][i]) + "; complete volume " + " ".join(f"{v:.2f}" for v in p["V"][i])) for i, n in enumerate(p["n_bin"])]
        say("\n== 1/h (per kpc) and h (kpc), calibrated =="); d = {}
        for n in [*VAR, "M -1.5..-1.0", "g0", "g1", "g2", "g3"]: q = Q[n]; d[n] = q["inv"] - p["inv"]; say(f"  {n:<24} N {q['N']:6d}  1/h {q['inv']:.3f} +- {q['stat']:.3f}  h {1 / q['inv']:5.2f}   (raw {1 / q['raw']:.2f}; slabs " + " ".join(f"{1 / x:.2f}" if np.isfinite(x) else "-" for x in q["slab"]) + ")")
        w = max((n for n in VAR if n != "primary"), key=lambda n: abs(d[n])); sy = abs(d[w]); s = math.hypot(p["stat"], sy); y = p["inv"]; b1, b2 = Q["M -2.5..-2.0"], Q["M -2.0..-1.5"]; df = b1["inv"] - b2["inv"]; sd = math.hypot(b1["stat"], b2["stat"]); ok = s <= .10 and (abs(df) < .10 or abs(df) < 2 * sd); L = (.95 - y) / s; lw = "EXCLUDED" if L >= 2 else ("ALLOWED" if L <= 1 else "STRAINED")
        O.update(inv=y, stat=p["stat"], syst=sy, worst=w, total=s, halves=(df, sd), word="MEASURED" if ok else "STILL UNCERTAIN", loophole=lw, loophole_sigma=L, Q=Q); say(f"\n  1/h = {y:.3f} +- {p['stat']:.3f} (stat) +- {sy:.3f} (syst, largest: {w}) = +- {s:.3f}; h {1 / y:.2f} kpc (68 %: {1 / (y + s):.2f} to {1 / max(y - s, 1e-9):.2f})\n  brightness halves differ by {df:+.3f} +- {sd:.3f}\n  T2: {O['word']}. NCM1's loophole value 0.95: {lw} ({L:+.1f} sigma above the result)\n  information: GDL1 with spectral distances 0.670 +- 0.177, halves 0.845 and 0.608")
    say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); json.dump(O, open(os.path.join(HERE, f"gax1_density_{mode}.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)); open(os.path.join(HERE, f"gax1_density_{mode}.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
