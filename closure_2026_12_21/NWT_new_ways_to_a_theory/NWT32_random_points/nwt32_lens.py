#!/usr/bin/env python3
"""NWT32 step 1: lens list V8 from FN4c's written rule, footprint map, patches, pointing centres, random points and their flags.
Outputs cache/lens.npz, cache/points.npz, nwt32_lens.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import healpy as hp
from astropy.io import fits
from scipy.spatial import cKDTree
P = Out("nwt32_lens"); P(__doc__.split("\n")[0])
b = fits.open(os.path.join(DD, "KiDS_DR4_brightsample.fits"))[1].data; L = fits.open(os.path.join(DD, "KiDS_DR4_brightsample_LePhare.fits"))[1].data; assert np.array_equal(b["ID"], L["ID"])
ra, dec, rm, z = (np.array(b[c], float) for c in ("RAJ2000", "DECJ2000", "MAG_AUTO_CALIB", "zphot_ANNz2")); msk = np.array(b["masked"]) != 0; mb, ma, kc, zlp = (np.array(L[c], float) for c in ("MASS_BEST", "MAG_ABS_r", "K_COR_r", "REDSHIFT")); filt = np.array(L["MABS_FILTr"])
# flux scale: measured where matched, LePhare-rebuilt elsewhere, binned median as the last resort
g = np.load(os.path.join(C, "gaap.npz"))["gaap"]; mt = np.isfinite(g) & (g < 90); fm = np.where(mt, (g - rm) / 2.5, np.nan); bi = np.clip(((rm - 10) / 0.25).astype(int) if np.isfinite(rm).all() else np.digitize(rm, np.arange(10, 20.5001, .25)) - 1, 0, 41); fs = np.full(len(z), np.median(fm[mt]))
for q in range(42):
    s = mt & (bi == q)
    if s.sum() >= 50: fs[bi == q] = np.median(fm[s])
ok = np.isfinite(ma) & (ma > -40) & (ma < 0) & (filt > 0) & (zlp > 0.002) & np.isfinite(kc); dm = np.zeros(len(z)); dm[ok] = 5 * np.log10(chi_of(0.3)(zlp[ok]) * (1 + zlp[ok])) + 25; rec = ma + dm + kc; c0 = np.median((g - rec)[mt & ok])
fs = np.where(mt, fm, np.where(ok, (rec + c0 - rm) / 2.5, fs)); lm = mb + fs
pool = np.isfinite(lm) & (z > 0) & (z < 0.5); I = np.flatnonzero(pool); zp, lp = z[I], lm[I]; X = unit(ra[I], dec[I]) * (chi_of(0.2793)(zp) / (1 + zp))[:, None]
ed = np.linspace(7, 13, 1001); bb = np.searchsorted(ed, lp, side="left") - 1; inr = (bb >= 0) & (bb < 1000); S = np.bincount(bb[inr], 10 ** lp[inr], 1000) / np.maximum(np.bincount(bb[inr], minlength=1000), 1); lim = np.full(len(I), np.inf); lim[inr] = np.log10(0.1 * S[bb[inr]])
cand = np.flatnonzero(~msk[I] & (zp > 0.1) & (lp + 0.056 >= 0) & (lp + 0.056 < 11) & inr); T = cKDTree(X); iso = np.ones(len(cand), bool)
for i0 in range(0, len(cand), 20000):
    sl = cand[i0:i0 + 20000]; ls = T.query_ball_point(X[sl], 3.0); iso[i0:i0 + 20000] = [not np.any(lp[[j for j in q if j != i]] > lim[i]) for i, q in zip(sl, ls)]
V = cand[iso]; P(f"list V8: {len(V):,} lenses (FN4c 259,166); LePhare offset {c0:+.4f} mag (FN4c +0.044)")
gi = I[V]; lr, ld, lz, lM = ra[gi], dec[gi], z[gi], lm[gi] + 0.056; mbin = np.digitize(lM, LB) - 1; mg = lM + np.log10(1 + 10 ** (-0.69 * lM + 6.63))
P("per bin: " + "; ".join(f"{(mbin==q).sum():,} <Mgal> {np.log10(np.mean(10**mg[mbin==q])):.3f} <z> {lz[mbin==q].mean():.3f}" for q in range(4)) + f"; below 8.5: {(mbin<0).sum()}")
# footprint: pixels of 1.7 arcmin with at least 5 sources
s = np.load(os.path.join(C, "src_D.npz")); NS = 2048; pix = hp.ang2pix(NS, s["ra"] / 1e7, s["dec"] / 1e7, lonlat=True); cnt = np.bincount(pix, minlength=hp.nside2npix(NS)); cov = cnt >= 5; A = hp.nside2pixarea(NS, True); tile = s["tile"]
P(f"covered area {cov.sum()*A:.1f} deg^2 (north {sum((hp.pix2ang(NS, np.flatnonzero(cov), lonlat=True)[1] > -15))*A:.1f}); sources per covered pixel {cnt[cov].mean():.1f}")
tn = s["tname"]; tc = np.array([[float(q.split("_")[1].replace("p", ".")), float(q.split("_")[2].replace("m", "-").replace("p", "."))] for q in tn])
# outer region: pixels with no source whose 14-arcmin parent block is mostly empty too
par = hp.nside2npix(256); fr = np.bincount(hp.ang2pix(256, *hp.pix2ang(NS, np.flatnonzero(cov), lonlat=True), lonlat=True), minlength=par) / 64.0; pc = np.array(hp.pix2ang(256, np.arange(par), lonlat=True)).T
near = cKDTree(unit(*pc[fr > 0].T)); allp = np.flatnonzero((fr < 0.05)); d, _ = near.query(unit(*pc[allp].T), distance_upper_bound=0.02); ob = allp[np.isfinite(d)]
hc = cKDTree(unit(*pc[fr >= 0.5].T)); un = unit(*pc[ob].T); same = np.array([len(q) for q in cKDTree(un).query_ball_point(un, 0.0085)]); ob = ob[same >= 5]; outer = cKDTree(unit(*pc[ob].T))          # clumps of at least 5 empty blocks, so that a star halo is no edge
holes = np.flatnonzero(~cov); hv = np.array(hp.pix2vec(NS, holes)).T; dd, _ = near.query(hv, distance_upper_bound=0.006); hv = hv[np.isfinite(dd)]; hole = cKDTree(hv)
# patches by KD cuts, hemispheres apart
cp = np.flatnonzero(cov); cr, cd = hp.pix2ang(NS, cp, lonlat=True); lab = np.full(len(cp), -1); CUT = []
def cut(ix, n, base):
    if n == 1: lab[ix] = base; return base + 1
    x = shift(cr[ix]) * np.cos(np.radians(cd[ix].mean())); y = cd[ix]; v = x if np.ptp(x) >= np.ptp(y) else y; o = np.argsort(v, kind="stable"); m = n // 2; q = int(round(len(ix) * m / n)); return cut(ix[o[q:]], n - m, cut(ix[o[:q]], m, base))
nn = int((cd > -15).sum() * A / 5.05); npn = cut(np.flatnonzero(cd > -15), nn, 0); npt = cut(np.flatnonzero(cd <= -15), int((cd <= -15).sum() * A / 5.05), npn)
P(f"patches: {npn} north, {npt - npn} south; smallest {np.bincount(lab).min()*A:.2f} deg^2"); ptree = cKDTree(np.array(hp.pix2vec(NS, cp)).T)
def patch(r, d): return lab[ptree.query(unit(r, d))[1]]
# random points: uniform over boxes around the two parts, 40 per lens after rule P1; plus "everywhere" points and points that follow the bright sample
rng = np.random.default_rng(3201); BOX = []
for n in (True, False):
    q = (cd > -15) == n; BOX.append((shift(cr[q]).min() - 0.6, shift(cr[q]).max() + 0.6, cd[q].min() - 0.6, cd[q].max() + 0.6))
ar = np.array([(b_[1] - b_[0]) * (np.sin(np.radians(b_[3])) - np.sin(np.radians(b_[2]))) for b_ in BOX])
def uni(n):
    h = rng.random(n) < ar[0] / ar.sum(); B = np.where(h[:, None], BOX[0], BOX[1]); r = B[:, 0] + (B[:, 1] - B[:, 0]) * rng.random(n); a, c = np.sin(np.radians(B[:, 2])), np.sin(np.radians(B[:, 3])); return (r - 60) % 360, np.degrees(np.arcsin(a + (c - a) * rng.random(n)))
su = cKDTree(unit(s["ra"] / 1e7, s["dec"] / 1e7).astype("f4")); am = lambda x: 2 * np.sin(np.radians(x / 60) / 2)
def near1(r, d):
    u = unit(r, d); p = cov[hp.ang2pix(NS, r, d, lonlat=True)]; o = np.zeros(len(r), bool); q = near.query(u, distance_upper_bound=0.01)[0]; c = np.isfinite(q); o[c] = np.isfinite(su.query(u[c], distance_upper_bound=am(1.0))[0]); return o
want = 40 * len(V); R_, D_ = [], []; got = tried = 0
while got < want: r, d = uni(2_000_000); k = near1(r, d); R_.append(r[k]); D_.append(d[k]); got += k.sum(); tried += len(k)
pr, pd = np.concatenate(R_)[:want], np.concatenate(D_)[:want]; P(f"random points: {want:,} kept by P1 out of about {tried*want/got:,.0f}, area {want/(tried*want/got)*ar.sum()*180/np.pi:.1f} deg^2")
er, ed_ = uni(20 * len(V)); lensid = np.tile(np.arange(len(V)), 40)
bg = np.flatnonzero(~msk & (z > 0) & (z < 0.5)); q = bg[rng.integers(0, len(bg), 24 * len(V))]; gd = dec[q] + rng.normal(0, 0.05, len(q)); gr = (ra[q] + rng.normal(0, 0.05, len(q)) / np.cos(np.radians(gd))) % 360; k = near1(gr, gd); gr, gd = gr[k][:20 * len(V)], gd[k][:20 * len(V)]
del su
bt = cKDTree(unit(ra, dec)); gt = cKDTree(unit(ra[bg], dec[bg])); tt = cKDTree(unit(*tc.T))
def flags(r, d):
    u = unit(r, d); dist, j = bt.query(u); f = {}
    f["mask"] = (~msk[j] & (dist < am(4.0))); ng = np.zeros(len(r), "i1"); 
    for i in range(0, len(r), 500000): ng[i:i + 500000] = np.minimum(gt.query_ball_point(u[i:i + 500000], am(1.0), return_length=True), 100)
    f["ng"] = ng; f["dedge"] = np.degrees(outer.query(u)[0]).astype("f4"); f["dhole"] = (60 * np.degrees(hole.query(u)[0])).astype("f4"); dt, j = tt.query(u); f["dtile"] = np.degrees(dt).astype("f4"); f["patch"] = patch(r, d).astype("i2"); return f
np.savez(os.path.join(C, "lens.npz"), ra=lr, dec=ld, z=lz, lM=lM, mbin=mbin, row=gi, **flags(lr, ld), npatch=npt, npn=npn)
np.savez(os.path.join(C, "points.npz"), ra=pr, dec=pd, lens=lensid, **flags(pr, pd)); np.savez(os.path.join(C, "points_G.npz"), ra=gr, dec=gd, lens=lensid[:len(gr)], **flags(gr, gd)); np.savez(os.path.join(C, "points_E.npz"), ra=er, dec=ed_, lens=lensid[:len(er)], patch=patch(er, ed_))
f = np.load(os.path.join(C, "points.npz")); l = np.load(os.path.join(C, "lens.npz")); P(f"share with the lens mask rule: points {f['mask'].mean():.3f}, lenses {l['mask'].mean():.3f}; farther than 0.25 deg from the outer edge: {(f['dedge']>.25).mean():.3f}, {(l['dedge']>.25).mean():.3f}; hole within 3 arcmin: {(f['dhole']<3).mean():.3f}, {(l['dhole']<3).mean():.3f}; bright galaxies within 1 arcmin {f['ng'].mean():.3f}, unmasked points {f['ng'][f['mask']].mean():.3f}")
P.save()
