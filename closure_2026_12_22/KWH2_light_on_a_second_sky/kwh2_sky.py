"""KWH2 step 1: CLF5's lone galaxies on DECADE's sky, and the shear sums round them (FROZEN_CRITERIA.md section 3). Counts only; no tangential signal is printed.
  python3 -W ignore -B kwh2_sky.py known   -> kwh2_sky_known.out: checks (a) and (b), the lens rule and the loop on KiDS
  python3 -W ignore -B kwh2_sky.py lens    -> _external_data/kwh2/blocks.txt, lenses.npz, kwh2_sky_lens.out
  python3 -W ignore -B kwh2_sky.py shear   -> _external_data/kwh2/sums.npz (CLF5's format), kwh2_sky_shear.out
Loop, source table, response, distance bins: WFI7's programs, with CLF5's rings. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import os, sys, time, glob; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); MY = os.path.join(EXT, "kwh2"); os.makedirs(MY, exist_ok=True)
os.environ["WFI7_STORE"] = MY; os.environ["WFI7_CAT"] = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits")
os.environ.setdefault("MGP1_SCRATCH", os.path.join(EXT, "ktp1", "sc")); os.environ.setdefault("WGH1_TREE", os.path.join(EXT, "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"))
import numpy as np; from scipy.spatial import cKDTree; from scipy.cluster.vq import kmeans2
ARG, sys.argv = sys.argv[1:], ["x"]; sys.path[:0] = [os.path.join(UP, "WFI7_equal_mass_by_light"), os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock"), os.environ["WGH1_TREE"]]
import wfi7_shear as WS, wfi7_new as WN; from clf5_lib import ED, NR, BE, NB
WS.ED = WN.ED = ED; WS.NR = WN.NR = NR; WS.NT = 3; NRAN, NP, C = 40, 200, 299792.458; OUT = []; T0 = time.time()
def say(s): print(s, flush=True); OUT.append(s)
def catalogue():
    """CLF5's catalogue by CLF5's own path"""
    from mgp1_lib import R1; from astropy.io import fits
    assert "mss1" in os.path.realpath(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits")); c = R1.catalogue(); D = fits.open(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data
    return dict(ra=np.array(D["RA"], float), de=np.array(D["DEC"], float), z=c["z"], lm=c["lm"], ap=c["ap"], ms=c["meas"], u=c["u"], DA=c["DA"], red=c["q"] == 1)
def lone(c, on, near):
    """CLF5's rule for the galaxies in the mask on; near: rows that may count as neighbours. Returns rows, and whether they also pass 0.6 dex"""
    z, lm, ap = c["z"], c["lm"], c["ap"]; h = np.flatnonzero(on & c["ms"] & (z > .05) & (z < .25) & (ap < 18.5) & (lm >= BE[0]) & (lm < BE[-1])); sp, un = np.flatnonzero(c["ms"] & (z > .03) & (z < .27) & near), np.flatnonzero(~c["ms"] & near)
    T, TU = cKDTree(c["u"][sp]), cKDTree(c["u"][un]); big, bri = np.full(len(h), -9.), np.full(len(h), 99.)
    for a in range(0, len(h), 20000):
        s = slice(a, a + 20000)
        for t, (k, v, y) in enumerate(zip(h[s], T.query_ball_point(c["u"][h[s]], 1 / c["DA"][h[s]], workers=3), TU.query_ball_point(c["u"][h[s]], .3 / c["DA"][h[s]], workers=3)), a):
            n = sp[np.array(v, int)]; n = n[(n != k) & (np.abs(C * (z[n] - z[k]) / (1 + z[k])) < 1500)]
            if len(n): big[t] = lm[n].max() - lm[k]
            if len(y): bri[t] = ap[un[np.array(y, int)]].min() - ap[k]
    ok = (big <= -.4) & (bri > 1); return h, h[ok], (big <= -.6)[ok]
def blocks():
    f = open(os.path.join(MY, "all_blocks_at_freeze.txt")).read().split(); return [q for q in f if WN.NEED[int(q[:-4].split("_")[0]):int(q[:-4].split("_")[1]) + 1].any()]
if ARG[0] == "known":
    c = catalogue(); S = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = S["FRESH"] | S["OLD"]; i, j = np.floor((c["ra"] - 120) / .1).astype(int), np.floor((c["de"] + 7) / .1).astype(int); on = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); on[on] = H[i[on], j[on]]; h, k, l6 = lone(c, on, np.abs(c["de"]) < 9); L = np.load(EXT + "/clf5/lenses.npz"); ok = np.array_equal(k, L["h"]) and np.array_equal(l6, L["l6"])
    say(f"(a) lens rule on KiDS's sky: candidates {len(h):,}, lone {len(k):,}, by 0.6 dex {l6.sum():,}; CLF5 {len(L['h']):,}, {L['l6'].sum():,}; the same galaxies: {ok} -> {'PASS' if ok else 'FAIL'}")
    lib = WS.lib(); G = WS.kids(); s = np.sort(np.random.default_rng(1).choice(len(L["ra"]), 300, False)); Q = np.load(EXT + "/clf5/sums.npz")["O0.2"][s]; m = WS.run(lib, G, L["ra"][s], L["de"][s], L["z"][s]); d = [np.abs(m[:, i, :11] - Q[:, i, :11]).max() / np.abs(Q[:, i, :11]).max() for i in range(4)]; t = [abs(m[:, i, :11].sum(0) / Q[:, i, :11].sum(0) - 1).max() for i in (2, 3)]; ok2 = max(d) < .01 and max(t) < .01
    say(f"(b) this loop against CLF5's stored sums, 300 lenses on KiDS, 11 rings: largest difference, tangential, cross, weight, number, over the largest value {' '.join(f'{x:.1e}' for x in d)}; summed weight and number per ring within {max(t):.1e} -> {'PASS' if ok2 else 'FAIL'}"); say("ALL PASS" if ok and ok2 else "FAIL")
if ARG[0] in ("lens", "shear"):
    f = blocks(); open(os.path.join(MY, "blocks.txt"), "w").write("\n".join(f)); x, nf = WN.sources(float(open(os.path.join(EXT, "wfi7", "sign.txt")).read())); ns = x.shape[1]; M, F, D0, A = WN.sky(x); say(f"{nf} blocks, {ns:,} sources; usable sky outside KiDS {A:,.0f} square degrees ({time.time() - T0:.0f} s)")
if ARG[0] == "lens":
    del x; c = catalogue(); on = WN.on(M, D0, c["ra"], c["de"]); h0, k, l6 = lone(c, on, np.ones(len(on), bool)); e = WN.edge(dict(ra=c["ra"], de=c["de"]), k); say(f"candidates {len(h0):,}; lone by the rule {len(k):,}; with DESI targets all round {e.sum():,}"); k, l6 = k[e], l6[e]; b = np.digitize(c["lm"][k], BE) - 1; ra = WN.con(c["ra"][k])
    for y in range(NB): q = b == y; say(f"bin {BE[y]}-{BE[y + 1]}: {q.sum():6,} lenses, red {(q & c['red'][k]).sum():6,}, 0.6 dex {(q & l6).sum():6,}, north {(q & (ra < 285)).sum():6,}, median z {np.median(c['z'][k][q]):.3f}, mean star mass 10^{np.log10(np.mean(10 ** c['lm'][k][q])):.3f}")
    K = np.load(EXT + "/clf5/lenses.npz"); say(f"lenses that are also CLF5's: {np.isin(k, K['h']).sum()}"); np.savez(os.path.join(MY, "lenses.npz"), h=k, ra=ra, de=c["de"][k], z=c["z"][k], lm=c["lm"][k], red=c["red"][k], fresh=np.ones(len(k), bool), l6=l6, b=b)
if ARG[0] == "shear":
    from clf5_lib import One, XG; lib = WS.lib(); Gs = WN.split(x); del x; Z = np.load(os.path.join(MY, "lenses.npz")); ra, de, z, b, red = (Z[q] for q in ("ra", "de", "z", "b", "red")); n = len(z); rng = np.random.default_rng(55); O = WN.allbins(lib, Gs, ra, de, z); say(f"{n:,} lenses done ({time.time() - T0:.0f} s)")
    q = np.quantile(ra, np.linspace(0, 1, 21)); q[0], q[-1] = 0, 500; pr, pd_ = WN.points(F, D0, rng, 8000000); sl, sp = (np.clip(np.searchsorted(q, v, "right") - 1, 0, 19) for v in (ra, pr)); X = np.zeros((NRAN, n, 2), "f4")          # random points in the strip of right ascension of their lens
    for p in range(20): w = np.flatnonzero(sl == p); pool = np.flatnonzero(sp == p); assert len(pool) > 3 * len(w), (p, len(pool), len(w)); g = rng.choice(pool, (NRAN, len(w))); X[:, w, 0], X[:, w, 1] = pr[g], pd_[g]
    del pr, pd_; uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
    ctr, _ = kmeans2(uv(*X.reshape(-1, 2)[rng.permutation(NRAN * n)[:60000]].astype(float).T), NP, iter=40, minit="++", seed=3); pt = cKDTree(ctr).query(uv(ra, de))[1]; m = np.bincount(pt, minlength=NP); say(f"{NRAN * n:,} random points; {NP} patches of sky with {m.min()} to {m.max()} lenses (median {np.median(m):.0f})")
    R = np.zeros((2, 4, n, 5, NR))
    for t in range(NRAN): R[t % 2] += WN.allbins(lib, Gs, X[t, :, 0].astype(float), X[t, :, 1].astype(float), z)
    say(f"random points done ({time.time() - T0:.0f} s)")
    ZM = WN.ZM; over = lambda k, bb: sum(O[y, k[y]][:, 2].sum(0) for y in bb) / (sum(R[:, y, k[y]][:, :, 2].sum((0, 1)) for y in bb) / NRAN); far = {y: np.flatnonzero((b == 0) & (ZM[y] > z + .2)) for y in (2, 3)}; HS = over(far, (2, 3)); say("H, share of far sources left round the lightest galaxies: " + " ".join(f"{v:.3f}" for v in HS)); O2 = O.copy()
    for g in range(2 * NB):          # WFI7's addendum A2: sources that belong to the lens carry no signal and thin it out
        for y in range(4):
            k = np.flatnonzero((2 * b + red == g) & (ZM[y] > z + .2))
            if len(k): E = over({y: k}, (y,)) / HS; O2[np.ix_([y], k, [0, 1])] *= E[None, None]; say(f"bin {BE[g // 2]}-{BE[g // 2 + 1]} {('blue', 'red')[g % 2]:4s} distance bin {y + 1}, {len(k):6,} lenses: factor " + " ".join(f"{v:.3f}" for v in E))
    out = dict(pt=pt, NRAN=NRAN); one = One(); lr = np.linspace(np.log(50), np.log(1050), 240); g = np.arange(BE[0] - .01, BE[-1] + .02, .01); TT = one.get(1.3 * 10 ** g, "canonical", 2.6, np.exp(lr))[0][:, int(np.searchsorted(XG, 59.5))]; j = np.clip(((Z["lm"] - g[0]) / .01 + .5).astype(int), 0, len(g) - 1)
    out["pl"] = WN.join(WN.allbins(lib, Gs, ra, de, z, (lr[0], lr[1] - lr[0], TT[j])), z)[:, 5]
    for tag, S, kw in (("0.2", O2, {}), ("0.3", O2, dict(dz=.3)), ("left", O, {}), ("far", O2, dict(bins=(2, 3))), ("box", O2, dict(shape=1))): out["O" + tag] = WN.join(S, z, **kw); out["R" + tag] = np.array([WN.join(R[i], z, **kw) for i in (0, 1)]); say(f"sources, row {tag}: per lens inside 250 kpc {out['O' + tag][:, 3, :9].sum(1).mean():.1f}, to 630 kpc {out['O' + tag][:, 3, :11].sum(1).mean():.0f}; lenses with none to 630 kpc {(out['O' + tag][:, 3, :11].sum(1) == 0).sum()}")
    np.savez(MY + "/sums.tmp.npz", **out); os.replace(MY + "/sums.tmp.npz", MY + "/sums.npz"); say(f"stored ({time.time() - T0:.0f} s)")
say("KWH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, f"kwh2_sky_{ARG[0]}.out"), "w").write("\n".join(OUT) + "\n")
