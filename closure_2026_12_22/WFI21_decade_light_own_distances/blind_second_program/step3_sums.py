"""Shear sums round lone lenses and random points. Prints no tangential signal.
argument: usable (random points on usable cells) or any (on every cell with a source, KiDS's cells out)."""
import sys, time
from common import *
mode = sys.argv[1]; S = sources(); L = np.load(BIG+'lenses.npz'); c = np.load(BIG+'cells.npz'); N = len(L['z']); t0 = time.time()
if mode == 'usable': np.save(BIG+'sum_lens.npy', sums(S, L['ra'], L['dec'], L['z'], np.arange(N), N))
print('lenses', round(time.time()-t0, 1), 's')
good = c['U'] if mode == 'usable' else (c['cnt'] > 0) & ~c['kids']
r, k = np.nonzero(good); cra = k/10; cdec = r/10-90
wt = np.sin(np.radians(cdec+.1))-np.sin(np.radians(cdec)); rr = (cra+.05-95) % 360
st = np.clip(np.searchsorted(L['edges'], rr, side='right')-1, 0, 19); reg = south(cra+.05)
rng = np.random.default_rng({'usable': 2101, 'any': 2102}[mode])
ra = np.zeros((N, 60)); dec = np.zeros((N, 60))
for s in range(20):
    for g in (0, 1):
        i = np.flatnonzero((L['strip'] == s) & (L['south'] == g))
        if not len(i): continue
        q = np.flatnonzero((st == s) & (reg == g)); p = np.cumsum(wt[q]); p /= p[-1]
        j = q[np.searchsorted(p, rng.random((len(i), 60)))]
        ra[i] = cra[j]+.1*rng.random(j.shape)
        a, b = np.sin(np.radians(cdec[j])), np.sin(np.radians(cdec[j]+.1)); dec[i] = np.degrees(np.arcsin(a+(b-a)*rng.random(j.shape)))
z = np.repeat(L['z'], 30); slot = np.repeat(np.arange(N), 30); H = []
for h in (0, 1):
    H.append(sums(S, ra[:, h*30:h*30+30].ravel(), dec[:, h*30:h*30+30].ravel(), z, slot, N)); print('half', h, round(time.time()-t0, 1), 's')
np.save(BIG+f'sum_rand_{mode}.npy', np.stack(H)); np.savez(BIG+f'rand_{mode}.npz', ra=ra, dec=dec)
