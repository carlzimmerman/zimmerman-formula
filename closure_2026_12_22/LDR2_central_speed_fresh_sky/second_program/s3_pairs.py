"""Step 3: lone red hosts and their pairs. usage: s3_pairs.py fresh|old|freshblue (blue hosts, for step 8)
Speeds go to a SEPARATE file (tmp/dv_<sky>.npz), which the mock programs never open. Nothing about speeds is printed."""
import os, sys, time, numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid
t0 = time.time(); sky = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__)); g = dict(np.load(os.path.join(HERE, 'tmp', 'gal.npz'))); W = np.load(os.path.join(HERE, 'tmp', 'weigh.npz'))
C = 299792.458
zg = np.linspace(0, .3, 3001); dc = cumulative_trapezoid(C/70/np.sqrt(.3*(1 + zg)**3 + .7), zg, initial=0)
DA = lambda z: np.interp(z, zg, dc)/(1 + z)          # Mpc, H0 70, Om 0.3
ra, de = np.radians(g['ra']), np.radians(g['dec']); u = np.c_[np.cos(de)*np.cos(ra), np.cos(de)*np.sin(ra), np.sin(de)]
z, m = g['z'], g['m']; insky = ~g['fresh'] if sky == 'old' else g['fresh']; hred = ~g['red'] if sky == 'freshblue' else g['red']
near = np.where((z > .01) & (z < .16))[0]; T = cKDTree(u[near])
S = 10**np.polyval(W['sigc'], np.log10(np.clip(g['vd'], 1, None)) - 2.3)
h = np.where(insky & hred & (z > .02) & (z < .14) & (m > 10.6) & (m < 11.8) & (g['warn'] == 0) & (S > 70) & (S < 450) & np.isfinite(g['vde']) & (g['vde'] > 0))[0]
print(sky, 'measured candidates', len(h))
da = DA(z[h]); mdiff = np.full(len(h), -9.); allp = []
for i0 in range(0, len(h), 4000):
    k = np.arange(i0, min(i0 + 4000, len(h)))
    L = T.query_ball_point(u[h[k]], 2*np.sin(np.minimum(1/da[k], .1)/2))
    n = np.array([len(x) for x in L]); a = np.repeat(k, n); b = near[np.concatenate([np.array(x, int) for x in L])]
    s = b != h[a]; a, b = a[s], b[s]
    dv = C*(z[b] - z[h[a]])/(1 + z[h[a]]); R = 2*np.arcsin(np.linalg.norm(u[b] - u[h[a]], axis=1)/2)*da[a]*1000
    lone = (np.abs(dv) < 1500) & (R < 1000); np.maximum.at(mdiff, a[lone], (m[b] - m[h[a]])[lone])
    s = (np.abs(dv) < 2000) & (R < 600) & (m[b] < m[h[a]] - .5) & insky[b]
    allp.append(np.c_[a[s], b[s], R[s], dv[s]])
P = np.concatenate(allp); a, b = P[:, 0].astype(int), P[:, 1].astype(int); R, dv = P[:, 2], P[:, 3]
out, dvo = {}, {}
for tag, x in (('5', .5), ('3', .3), ('7', .7)):
    L = mdiff < -x; s = L[a]; aa, bb, RR, dd = a[s], b[s], R[s], dv[s]
    o = np.lexsort((RR, bb)); aa, bb, RR, dd = aa[o], bb[o], RR[o], dd[o]; f = np.r_[True, bb[1:] != bb[:-1]]   # nearest lone host
    aa, bb, RR, dd = aa[f], bb[f], RR[f], dd[f]
    hh = np.where(L)[0]; new = -np.ones(len(h), int); new[hh] = np.arange(len(hh))
    H = h[hh]; w = dict(m=m[H], z=z[H], S=S[H], Serr=g['vde'][H]/g['vd'][H], pred=g['pred'][H], ra=g['ra'][H], dec=g['dec'][H], da=da[hh], mdiff=mdiff[hh], gal=H)
    for k_, v in w.items(): out['h%s_%s' % (tag, k_)] = v
    out['p%s_h' % tag] = new[aa]; out['p%s_R' % tag] = RR; out['p%s_mc' % tag] = m[bb]; out['p%s_red' % tag] = g['red'][bb]; out['p%s_gal' % tag] = bb
    dvo['dv%s' % tag] = dd
    hp = new[aa]; sh = w['S']; print('lone by 0.%s dex: hosts %d' % (tag, L.sum()))
    for nm, lo, hi in (('slow', 0, 190), ('middle', 190, 225), ('fast', 225, 999)):
        for mlo in (10.6, 10.9):
            c = (sh > lo) & (sh <= hi) & (w['m'] > mlo); i = (RR > 30) & (RR < 300) & c[hp]
            print('   %-6s log M > %.1f: hosts %d, with a companion %d (to 600 kpc %d), pairs 30-300 kpc %d, mean log M %.3f, median z %.3f' % (nm, mlo, c.sum(), len(np.unique(hp[i])), len(np.unique(hp[(RR > 30) & c[hp]])), i.sum(), w['m'][hp[i]].mean(), np.median(w['z'][hp[i]])))
np.savez(os.path.join(HERE, 'tmp', 'pairs_%s.npz' % sky), **out); np.savez(os.path.join(HERE, 'tmp', 'dv_%s.npz' % sky), **dvo)
# fibre collisions: unrelated galaxies (|dv| > 3000 km/s) round candidate hosts, by angle
rng = np.random.default_rng(3); k = rng.choice(len(h), min(20000, len(h)), replace=False); e = np.array([20, 30, 40, 50, 55, 60, 70, 80, 100, 130, 170, 220, 300])/206264.8
allT = cKDTree(u); cnt = np.zeros(len(e) - 1)
for i0 in range(0, len(k), 4000):
    kk = h[k[i0:i0 + 4000]]; L = allT.query_ball_point(u[kk], 2*np.sin(e[-1]/2)); n = np.array([len(x) for x in L]); a = np.repeat(kk, n); b = np.concatenate([np.array(x, int) for x in L])
    th = 2*np.arcsin(np.linalg.norm(u[b] - u[a], axis=1)/2); s = (b != a) & (np.abs(C*(z[b] - z[a])/(1 + z[a])) > 3000); cnt += np.histogram(th[s], e)[0]
dens = cnt/(np.pi*(e[1:]**2 - e[:-1]**2)*3283)/len(k)
print('unrelated galaxies per square degree by angle (arcsec):', ' '.join('%d-%d: %.0f (%d);' % (e[i]*206264.8 + .5, e[i+1]*206264.8 + .5, dens[i], cnt[i]) for i in range(len(cnt))))
print('seconds %.0f' % (time.time() - t0))
