#!/usr/bin/env python3
"""SYN13 step 1 (CANDIDATES.md, committed alone first): lens sets and neighbour recounts. Counts only, no shear.
ISO1's iso1_nb.py is executed read-only: catalogue + isolation flag with the old pool, then its own counting block with the pool changed.
    python3 -B syn13_count.py sets                  -> syn13_count_sets.out/.json, _external_data/syn13/masks.npz
    python3 -B syn13_count.py <tag> pool:set ...     -> syn13_count_<tag>.out/.json, _external_data/syn13/nb_<pool>_<set>.npz
pools: old, fill, cap115 (blank galaxies above log M* 11.5 left out), x30 (MUTATE: blank masses times 30), rand0.. (blank galaxies at random places)
sets: W10, HF, f20, clean, sham, sham2. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import json, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); X = os.path.join(REPO, "_external_data", "syn13"); os.makedirs(X, exist_ok=True)
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb.py"); T0 = time.time(); OUT = []; RES = {}
def say(s): print(s, flush=True); OUT.append(s)
s = open(ISO).read().replace("finish(1)", "raise SystemExit('ISO1 check failed')")
i1 = s.index("# ---------------- SLS1's neighbour counting"); i2 = s.index("# ---------------- (b) known answer")
N = {"__file__": ISO, "__name__": "iso1_nb_lib"}; exec(compile(s[:i1], ISO, "exec"), N); COUNT = compile(s[i1:i2], ISO, "exec")
assert N["same"] and N["okcat"]; ln, Z, RA, DEC, R, MK = N["ln"], N["z_"], N["ra_"], N["dec_"], N["r_"], N["masked"]; MED = N["lM_"].copy()
H = fits.open(os.path.join(N["DATA"], "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); BEST = np.array(H[1].data["MASS_BEST"], "f8") + 0.15; H.close(); BL = ~(MED > 7) & (BEST > 7)
def missed(w0, w1):                                               # a blank galaxy that breaks the rule at w0 <= |dchi| < w1
    k = np.flatnonzero(BL & (R < 20) & (Z > .1) & (Z < .5) & (MK == 0)); t = N["cKDTree"](N["unitvec"](RA[k], DEC[k])); ck = N["DC_iso"](N["zP"]); ck = np.interp(Z[k], np.sort(N["zP"]), np.sort(ck)); mk = BEST[k]
    x = N["unitvec"](ln["ra"], ln["dec"]); chi = ln["chi"]; lm = ln["logM"]; out = np.zeros(len(chi), bool)
    for a in range(0, len(chi), 2000):
        L = t.query_ball_point(x[a:a + 2000], 3.0 / chi[a:a + 2000]); c = np.array([len(q) for q in L]); li = a + np.repeat(np.arange(len(c)), c); j = np.concatenate([np.asarray(q, int) for q in L]); d = np.abs(ck[j] - chi[li])
        out[li[(d >= w0) & (d < w1) & (mk[j] > lm[li] - 1)]] = True
    return out
if sys.argv[1] == "sets":
    b = (R < 20) & (Z > .1) & (Z < .5) & (MK == 0); both = b & (MED > 7) & (BEST > 7); d = (BEST - MED)[both]; p = np.percentile(d, (16, 50, 84))
    say(f"pool {int((b & (MED > 7)).sum()):,}, blank {int((b & BL).sum()):,}; MASS_BEST - MASS_MED where both exist: median {p[1]:+.3f}, 16 to 84 per cent {p[0]:+.3f} to {p[2]:+.3f}, beyond 0.3 dex {np.mean(np.abs(d) > .3):.4f}")
    q = b & BL; say(f"blank galaxies above log M* 11 / 11.5 / 12: {np.mean(BEST[q] > 11):.3f} / {np.mean(BEST[q] > 11.5):.3f} / {np.mean(BEST[q] > 12):.4f}; the counted ones {np.mean(MED[b & (MED > 7)] > 11):.3f} / {np.mean(MED[b & (MED > 7)] > 11.5):.4f}")
    old = np.load(os.path.join(REPO, "_external_data", "gap1", "lr_lenses_missed_neighbour.npy")); m = {k: missed(*w) for k, w in dict(clean=(0, 10), sham=(100, 110), sham2=(150, 160)).items()}
    say(f"missed neighbour, recomputed {m['clean'].sum():,}; GAP1's mask {old.sum():,}; differ {int((m['clean'] != old).sum())} (GAP1's mask is used)"); m["clean"] = old
    for k in ("sham", "sham2"): say(f"{k}: removes {m[k].sum():,}, {m[k].sum() / old.sum() - 1:+.3f} of clean's; both {int((m[k] & old).sum()):,}")
    E = [8.5, 10.3, 10.6, 10.8, 11.0]; K = {k: ~v for k, v in m.items()}
    for k, v in K.items(): say(f"  {k}: {v.sum():,} lenses, per mass bin {np.histogram(ln['logM'][v], E)[0].tolist()}, median z {np.median(ln['z'][v]):.3f}, early {np.mean(ln['typ'][v]):.3f}"); RES[k] = int(v.sum())
    np.savez_compressed(os.path.join(X, "masks.npz"), **K); TAG = "sets"
else:
    TAG = sys.argv[1]; FL = N["FL"]
    def lens(name):
        n = len(ln["ra"])
        if name == "W10": return np.arange(n)
        if name == "HF": return np.flatnonzero(np.load(os.path.join(N["EVID"], "hostfree.npz"))["dmin"] >= 230.)
        return np.flatnonzero(FL["f20"] if name == "f20" else np.load(os.path.join(X, "masks.npz"))[name])
    cur = None
    for job in sys.argv[2:]:
        pool, st = job.split(":")
        if pool != cur:
            lM = MED.copy(); ra, de = RA.copy(), DEC.copy()
            if pool != "old": lM[BL] = BEST[BL]
            if pool == "cap115": lM[BL & (BEST > 11.5)] = -99.
            if pool == "x30": lM[BL] = BEST[BL] + np.log10(30.)
            if pool.startswith("rand"):
                rg = np.random.default_rng(1300 + int(pool[4:])); un = MK == 0; cell = lambda a, d: np.floor((d + 90) * 10).astype(np.int64) * 10000 + np.floor((a % 360) * np.cos(np.radians(np.floor((d + 90) * 10) / 10 - 90 + .05)) * 10).astype(np.int64)
                occ = np.unique(cell(RA[un], DEC[un])); k = np.flatnonzero(BL); a2, d2 = np.zeros(0), np.zeros(0); lo = [(DEC[un & (DEC < -15)].min(), DEC[un & (DEC < -15)].max()), (DEC[un & (DEC > -15)].min(), DEC[un & (DEC > -15)].max())]
                while len(a2) < len(k):
                    d = np.degrees(np.arcsin(rg.uniform(np.sin(np.radians(lo[0][0])), np.sin(np.radians(lo[1][1])), 4000000))); a = rg.uniform(0, 360, len(d)); g = np.isin(cell(a, d), occ); a2, d2 = np.r_[a2, a[g]], np.r_[d2, d[g]]
                ra[k], de[k] = a2[:len(k)], d2[:len(k)]
            N.update(lM_=lM, ra_=ra, dec_=de); exec(COUNT, N); cur = pool
        o, sm, npr = N["count"](N["lensset"](idx_lr=lens(st))); np.savez_compressed(os.path.join(X, f"nb_{pool}_{st}.npz"), zb=N["props"]["zb"] if "zb" in N["props"].files else 0, **o)
        e = {w: float((o[f"ex{w}"].astype("f8").sum((0, 1)) * 10 ** (o["ME"][:-1] + .05)).sum() / o["Ng"].sum()) for w in (230, 460)}; pr = {w: float(o[f"ex{w}"].astype("f8").sum() / o["Ng"].sum()) for w in (230, 460)}
        RES[job] = dict(n=int(o["Ng"].sum()), excess_Mb=e, excess_pairs=pr); say(f"{job}: {o['Ng'].sum():,} lenses; excess neighbour baryons per lens {e[230]:+.3e} (230 Mpc) {e[460]:+.3e} (460 Mpc) Msun; excess pairs {pr[230]:+.2f} / {pr[460]:+.2f} [{time.time() - T0:.0f} s]")
        if pool == "old":
            r = np.load(os.path.join(os.path.dirname(ISO), "iso1_nb_iso.npz") if st == "W10" else os.path.join(N["SLS"], "sls1_nb.npz")); bad = [k for k in o if not np.array_equal(o[k], r[k])]; RES[job]["exact"] = not bad; say(f"  known answer, every array equals the stored file: {'PASS' if not bad else 'FAIL ' + str(bad)}")
json.dump(RES, open(os.path.join(HERE, f"syn13_count_{TAG}.json"), "w"), indent=1); open(os.path.join(HERE, f"syn13_count_{TAG}.out"), "w").write("\n".join(OUT) + "\nCounts only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED.\n")
