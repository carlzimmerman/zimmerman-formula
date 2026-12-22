"""Step 2: W (stars weighed by the motions inside, under the law, over the DESI-scale star mass) and Sigma_Re from the SDSS speed.
MaNGA DynPop JAM. No companion speeds. Writes tmp/weigh.npz."""
import os, numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); g = np.load(os.path.join(HERE, 'tmp', 'gal.npz'))
G = 6.674e-11; MS = 1.989e30; MPC = 3.0857e22
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)]
H = fits.open(os.path.join(HERE, '..', '..', '..', '_external_data', 'lam1_dynpop_2026_11_03', 'SDSSDR17_MaNGA_JAM_v2.fits'))
t = H[1].data
q = t['Qual']; ra, de, z = (np.array(t[k], float) for k in ('obj_ra', 'obj_dec', 'z'))
dist, j = cKDTree(unit(g['ra'], g['dec'])).query(unit(ra, de)); ok = (dist < np.radians(2/3600)) & (np.abs(g['z'][j] - z) < .002) & (q >= 1)
# one row per galaxy
_, first = np.unique(np.where(ok, j, -1 - np.arange(len(j))), return_index=True); one = np.zeros(len(j), bool); one[first] = True; ok &= one
m = g['m'][j]; red = g['red'][j]; vd = g['vd'][j]; vde = g['vde'][j]; sR = np.array(t['Sigma_Re'], float); DA = np.array(t['DA'], float)
print('MaNGA galaxies: good', (q >= 1).sum(), 'matched once', ok.sum(), 'red', (ok & red).sum())
def weigh(tab, a0, kind='rhalf'):
    x = H[tab].data
    if kind == 'rhalf': r, Mt = np.array(x['rhalf_arcsec'], float), np.array(x['log_Mt_rhalf'], float)
    else: r, Mt = np.array(t['Re_arcsec_MGE'], float), np.array(x['log_Mt_Re'], float)
    rm = r/206264.8*DA*MPC; M = 10**Mt*MS; gt = G*M/rm**2; gN = gt**2/(a0 + gt)
    return np.log(2*gN*rm**2/G/MS) - m*np.log(10)
s0 = ok & red & (m > 10.9) & (m < 11.3) & (sR > 60)
print('red, 10.9-11.3: n', s0.sum(), ' (LDR1 gives KND1 value 2.05 / 1.96 for lone red hosts, uncorrected)')
for tab in (2, 3, 4, 5, 6, 7, 8, 9):
    if 'log_Mt_rhalf' not in H[tab].data.names: continue
    print('  table', tab, ' '.join('%s %s med %.2f mean ln %.2f;' % (f[:3], k, np.exp(np.median(weigh(tab, a, k)[s0])), np.exp(np.mean(weigh(tab, a, k)[s0]))) for f, a in A0.items() for k in ('rhalf', 'Re')))
s = ok & red & (m > 10.2) & (m < 11.9) & (sR > 50) & (sR < 450)
sv = s & (vd > 60) & (vd < 450) & (vde/vd < .15)
# Sigma_Re from the SDSS speed: line in log speed, clipped
def fitline(x, y, deg=1, clip=4):
    k = np.ones(len(x), bool)
    for _ in range(20):
        c = np.polyfit(x[k], y[k], deg); r = y - np.polyval(c, x); k2 = np.abs(r) < clip*r[k].std()
        if (k2 == k).all(): break
        k = k2
    return c, r[k].std(), k
c, sd, k = fitline(np.log10(vd[sv]) - 2.3, np.log10(sR[sv]))
print('log Sigma_Re = %.4f + %.4f (log Vdisp - 2.3), scatter %.3f dex, n %d' % (c[1], c[0], sd, k.sum()))
for a, b in ((60, 120), (120, 160), (160, 200), (200, 240), (240, 280), (280, 400)):
    w = sv & (vd > a) & (vd < b); p = 10**np.polyval(c, np.log10(vd[w]) - 2.3); print('   Vdisp %d-%d n %d median Sigma_Re/predicted %.3f' % (a, b, w.sum(), np.median(sR[w]/p)))
Xs, Xm = np.log10(sR) - 2.3, m - 11
def design(a, b): return np.stack([np.ones_like(a), a, b, a*a, a*b, b*b], -1)
out = dict(sigc=c)
rng = np.random.default_rng(2)
for tab, kind, tag in ((4, 'rhalf', 'main'), (2, 'rhalf', 't2'), (5, 'rhalf', 't5'), (8, 'rhalf', 't8'), (4, 'Re', 're')):
    for f, a0 in A0.items():
        y = weigh(tab, a0, kind); u = s & np.isfinite(y); A = design(Xs[u], Xm[u]); yy = y[u]; k = np.ones(len(yy), bool)
        for _ in range(20):
            w = np.linalg.lstsq(A[k], yy[k], rcond=None)[0]; r = yy - A @ w; k2 = np.abs(r) < 4*r[k].std()
            if (k2 == k).all(): break
            k = k2
        boots = []
        A, yk = A[k], yy[k]
        for _ in range(200):
            i = rng.integers(0, len(yk), len(yk)); boots.append(np.linalg.lstsq(A[i], yk[i], rcond=None)[0])
        out['%s_%s' % (tag, f)] = np.array(w); out['%s_%s_b' % (tag, f)] = np.array(boots)
        if tag in ('main', 't8') or f == 'canonical':
            print(tag, f, 'n', k.sum(), 'scatter ln %.3f' % r[k].std(), 'coef', np.round(w, 3))
            for M in (10.75, 11.0, 11.2, 11.5): print('     W at log M %.2f:' % M, ' '.join('%d: %.2f' % (S, np.exp(design(np.log10(S) - 2.3, M - 11) @ w)) for S in (120, 150, 180, 210, 240, 280)))
np.savez(os.path.join(HERE, 'tmp', 'weigh.npz'), **out)
