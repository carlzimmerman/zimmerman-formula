#!/usr/bin/env python3
"""ENV2 second program, step 5: section 4, how many of the lenses have a forbidden neighbour SEEN. No shear is read. -> s5_shares.out, cache/company.npz"""
from lib2 import *
OUT = []
def P(x=""): print(x, flush=True); OUT.append(str(x))
c = catalogue(); cen = np.load(os.path.join(C, "sel.npz"))["cen"]; T = cKDTree(cen); MZ, ML = survey_limit(c)
strip = (c["dec"] > -4) & (c["dec"] < 3) & (c["ra"] > 128.5) & (c["ra"] < 237.5); q = np.isfinite(c["ls"]) & (c["zs"] > .05) & (c["zs"] < .5) & strip
pool = np.where(q & (c["masked"] == 0) & (c["zp"] > .1) & (c["zp"] < .5) & (bins(c["lm"]) >= 0))[0]; V = c["V8"][pool] == 1; row = np.load(os.path.join(C, "sel.npz"))["row"]
R = {"500": dict(), "1000": dict(dv=1000.), "300": dict(dv=300.), "third": dict(frac=1 / 3)}; N = {k: company(c, row, **v) for k, v in R.items()}
cp = c.copy(); cp["ls"] = np.where(np.isfinite(c["ls"]), c["lm"], np.nan); N["gatemass"] = company(cp, row); np.savez(os.path.join(C, "company.npz"), row=row, **N)      # masses as the gate has them (photometric redshift)
n = company(c, pool); pt = T.query(uv(c["ra"][pool], c["dec"][pool]))[1]; b = bins(c["lm"][pool]); zs, ls = c["zs"][pool], c["ls"][pool]; BO = np.array([np.bincount(np.random.default_rng(k).integers(0, 50, 50), minlength=50) for k in range(300)])
def share(x, m, w=None):
    w = np.ones(len(x)) if w is None else w; a = np.bincount(pt[m], weights=(w * x)[m], minlength=50); d = np.bincount(pt[m], weights=w[m], minlength=50); return f"{a.sum() / d.sum():.3f}+-{((BO @ a) / (BO @ d)).std():.3f}"
def like(m):
    """weights that give the galaxies m the distribution of star mass (0.1 dex) and real redshift (0.025) of the lenses"""
    k = np.clip(((ls - 7) / .1).astype(int), 0, 60) * 40 + np.clip((zs / .025).astype(int), 0, 39); A = np.bincount(k[V], minlength=2500); B = np.bincount(k[m], minlength=2500); return np.where(m, A[k] / np.maximum(B[k], 1), 0.0)
al = np.ones(len(pool), bool); wo, wa = like(~V), like(al); h = n > 0
P(f"lenses of V8 with a real redshift {V.sum():,}; other unmasked KiDS-bright galaxies of the same photometric range {(~V).sum():,}")
P("at least one forbidden neighbour SEEN (real redshift, above a tenth of the star mass, 3 Mpc across, 500 km/s), errors from 50 patches")
P("bin       lenses            thrown out by the photometric rule   the same, weighted to the lenses' mass and redshift   any galaxy of like mass and redshift   mean number per lens")
for x in (0, 1, 2, 3, None):
    m = al if x is None else b == x; P(f"{'all' if x is None else x + 1}   {share(h, m & V)} ({(m & V).sum():,})   {share(h, m & ~V)}   {share(h, m & ~V, wo)}   {share(h, m, wa)}   {n[m & V].mean():.2f}")
P("by real redshift, lenses / any galaxy of like mass and redshift")
for a, z_ in ((.05, .1), (.1, .15), (.15, .2), (.2, .25), (.25, .3), (.3, .35), (.35, .4), (.4, .5)): m = (zs >= a) & (zs < z_); P(f"  {a:.2f}-{z_:.2f}: {share(h, m & V)} / {share(h, m, wa)}  ({(m & V).sum():,})")
deep = ls - 1 > np.interp(zs, MZ, ML); P(f"lenses whose tenth-mass neighbours are above the survey's limit: {(V & deep).sum():,}, company seen {share(h, V & deep)}; thrown out {share(h, ~V & deep)}")
r = {k: (v > 0) for k, v in N.items()}; i = np.searchsorted(row, pool[V]); assert (row[i] == pool[V]).all(); P("lenses, other rules: " + "; ".join(f"{k} {v[i].mean():.3f}" for k, v in r.items()))
w = np.where(c["W"][row] == 1)[0]; P(f"the other list (lr_lenses, {len(w):,} with a real redshift): company seen {r['500'][w].mean():.3f}")
P("\nphotometric against real redshift, lenses"); e = (c["zp"][pool] - zs) / (1 + zs); dm = ls - c["lm"][pool]; dD = DAz(zs) / DAz(c["zp"][pool]); bad = abs(e) > .05
for x in (0, 1, 2, 3, None): m = V if x is None else V & (b == x); P(f"{'all' if x is None else x + 1}: wrong by more than 0.05(1+z) {share(bad, m)}; median error {np.median(e[m]):+.4f}, scatter {np.diff(np.quantile(e[m], [.16, .84]))[0] / 2:.4f}; star mass moves by median {np.median(dm[m]):+.3f}, scatter {np.diff(np.quantile(dm[m], [.16, .84]))[0] / 2:.3f} dex; leaves its mass bin {np.mean(bins(ls)[m] != b[m]):.3f}; of the wrong ones: |mass| moves by median {np.median(abs(dm[m & bad])):.2f} dex, distance by a factor {np.quantile(dD[m & bad], .16):.2f} to {np.quantile(dD[m & bad], .84):.2f}")
P(f"company seen among lenses with a wrong redshift {share(h, V & bad)}, with a right one {share(h, V & ~bad)}; without the lenses that DESI alone lacks (group catalogue only): {(c['src'][pool][V] == 2).sum()} lenses")
P("\nhow many have a real redshift at all: lenses " + " ".join(f"{np.isfinite(c['zs'])[strip & (c['V8'] == 1) & (bins(c['lm']) == x)].mean():.3f}" for x in range(4)) + "; other galaxies " + " ".join(f"{np.isfinite(c['zs'])[strip & (c['V8'] == 0) & (c['masked'] == 0) & (c['zp'] > .1) & (c['zp'] < .5) & (bins(c['lm']) == x)].mean():.3f}" for x in range(4)))
open(os.path.join(H, "s5_shares.out"), "w").write("\n".join(OUT) + "\n")
