#!/usr/bin/env python3
"""GAX1 sim: the correction per cell and its derivatives, from simulated giants only (no real speed is read); known answers KA2 and KA4.
  python3 -B gax1_sim.py GAX1_GIANTS.npz GDL1_GIANTS.npz ONE_OVER_H main|side        writes gax1_sim_main.json (the correction and its derivatives) or gax1_sim_side.json (the rest)"""
import json, math, os, sys, time
from multiprocessing import get_context
import numpy as np
import gax1_core as C
EX = 13.; KEY = ("E", "u")
def rd(o, io, ii=C.IIN): c = C.cells(o, io, ii); return np.stack([c["V"] - C.fb("canonical", c["R"]), c["u"], c["sphi"], c["sR"]])          # rows: V_c minus form B canonical, mean outward speed, forward and outward scatter
def job(a):
    nm, io, ii, ex, seed, kw = a; T = TB[kw.get("logg", "logg")]; S = C.disc(T, io, ex, seed, i_in=ii); t = np.where(C.OUTR, ex, 0.)[None, :, None] * np.array([1., 0., 0., 0.])[:, None, None]; f = lambda k, **q: rd(C.observe(S, k, **q), io, ii) - t
    if kw.get("full"):
        o = C.observe(S, "dr4", zp=kw["zp"]); return nm, seed, {k: v.tolist() for k, v in C.cells(o, io, ii).items()}
    if kw.get("der"): b = f("dr4"); return nm, seed, dict(z=(f("dr4", zp=.005) - f("dr4", zp=-.005)) , s=f("dr4", scale=1.1) - b)            # per 10 microarcsec; per 10 % of the error
    return nm, seed, f(kw.get("kind", "dr4"), snr=kw.get("snr", 5.))
def pool(J, n=5):
    r = {}
    with get_context("fork").Pool(n) as p:
        for nm, sd, v in p.imap_unordered(job, J, chunksize=1): r.setdefault(nm, {})[sd] = v
    return r
def mean(r): v = np.array([r[k] for k in sorted(r)]); return np.nanmean(v, 0)
def jobs(io, tag="", nb=8, nd=3):
    J = [(tag + "base", io, C.IIN, EX, 100 + s, {}) for s in range(nb)] + [(tag + "der", io, C.IIN, EX, 100 + s, dict(der=1)) for s in range(nd)]
    return J + [(tag + n, io + a, C.IIN + b, EX, 100 + s, {}) for s in range(nd) for n, a, b in (("o+", .1, 0), ("o-", -.1, 0), ("i+", 0, .1), ("i-", 0, -.1))]
def pack(r, tag=""):
    d = {"d": mean(r[tag + "base"]), "z": mean({k: v["z"] for k, v in r[tag + "der"].items()}), "s": mean({k: v["s"] for k, v in r[tag + "der"].items()}), "o": (mean(r[tag + "o+"]) - mean(r[tag + "o-"])) / .2, "i": (mean(r[tag + "i+"]) - mean(r[tag + "i-"])) / .2}; b = np.array([r[tag + "base"][k] for k in r[tag + "base"]]); d["e"] = np.nanstd(b, 0, ddof=1) / math.sqrt(len(b)); return d
if __name__ == "__main__":
    t0 = time.time(); C.load(*sys.argv[1:3]); io = float(sys.argv[3]); TB = {k: C.tables(logg=k) for k in ("logg", "z_logg")}; LOG, BAD, O = [], [], dict(inv=io, rings=C.RG.tolist())
    def say(s=""): print(s, flush=True); LOG.append(s)
    def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
    say(f"GAX1 sim. Information; adopts nothing. Simulated giants only. Outer 1/h {io:.3f}, inner {C.IIN}; real scatter of the spectral parallaxes {C.ADD:.4f} mas; excess put in {EX:.0f} km/s beyond 12 kpc")
    part = sys.argv[4]; J = jobs(io) if part == "main" else jobs(1 / 1.2, "ka ", 5, 2) + [("ka obs", 1 / 1.2, C.IIN, 8., 900, dict(full=1, zp=.010))] + [("snr8", io, C.IIN, EX, 200 + s, dict(snr=8.)) for s in range(3)] + [("zlogg", io, C.IIN, EX, 300 + s, dict(logg="z_logg")) for s in range(3)] + [("spec", .670, C.IIN, EX, 400 + s, dict(kind="spec")) for s in range(4)] + [("true", io, C.IIN, EX, 500, dict(kind="true"))]
    r = pool(J, 4); tab = []
    if part == "main": O.update(pack(r)); tab = [("correction for DR4 distances", O["d"]), ("shift per +10 microarcsec of zero point", O["z"])]; say(f"  random error of the corrections: median {np.nanmedian(O['e'][0]):.2f} (V_c), {np.nanmedian(O['e'][1]):.2f} km/s (outward speed)")
    else: O.update({k: mean(r[k]) for k in ("snr8", "zlogg", "spec", "true")}); O["ka"] = pack(r, "ka "); O["ka obs"] = r["ka obs"][900]; tab = [("pattern the spectral distances make", O["spec"])]
    lab = "        " + " ".join(f"{int(a):+6d}" for a in np.arange(12) * 10 - 55)
    for nm, x in tab:
        for j, k in enumerate(("V_c", "mean outward speed", "forward scatter left after noise removal")): say(f"\n== {nm}: {k} (km/s), by azimuth ==\n{lab}"); [say(f"  R {q:2d}  " + " ".join(f"{v:+6.1f}" for v in x[j][i])) for i, q in enumerate(C.RG)]
    if part == "side": say("\n== checks =="); m = O["true"][0][C.RG >= 13]; check(f"KA4 no distance error: largest cell-ring mean of (read - planted) beyond 13 kpc {np.abs(np.nanmean(m, 1)).max():.2f} km/s (within 0.5)", np.abs(np.nanmean(m, 1)).max() < .5)
    json.dump(O, open(os.path.join(C.HERE, f"gax1_sim_{part}.json"), "w"), default=lambda x: np.round(x, 4).tolist() if hasattr(x, "tolist") else str(x)); say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); open(os.path.join(C.HERE, f"gax1_sim_{part}.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
