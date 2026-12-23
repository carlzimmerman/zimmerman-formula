"""Step 1. Lone pairs and lone singles from the catalogue, whole sky, before any sky mask."""
import time
import numpy as np
import healpy as hp
from astropy.io import fits
from scipy.spatial import cKDTree
from common import CAT, STORE, C_KMS, da, unit, vec2rd

t0 = time.time()
with fits.open(CAT, memmap=True) as f:
    d = f[1].data
    ra, dec, z = (np.array(d[k], float) for k in ('RA', 'DEC', 'Z'))
    m, mag = np.array(d['LOGMSTAR'], float), np.array(d['APP_MAG_R'], float)
    flag, q = np.array(d['Z_ASSIGNED_FLAG'], int), np.array(d['QUIESCENT'], bool)
meas = (flag == 0) | (flag == -1)
print('rows', len(ra), 'measured', meas.sum(), '%.0f s' % (time.time() - t0), flush=True)

M = np.flatnonzero(meas)            # galaxies with a measured redshift
U = np.flatnonzero(~meas)           # targets without one
vM, vU = unit(ra[M], dec[M]), unit(ra[U], dec[U])
tM, tU = cKDTree(vM), cKDTree(vU)
cand = np.flatnonzero((z[M] > 0.08) & (z[M] < 0.45) & (m[M] >= 10.5) & (m[M] <= 11.4))
zc, mc, magc = z[M][cand], m[M][cand], mag[M][cand]
D = da(zc) * 1000                   # kpc
R1 = 2 * np.sin(1000. / D / 2)      # chords
R3 = 2 * np.sin(300. / D / 2)
print('candidates', len(cand), flush=True)

zM, mM, magU = z[M], m[M], mag[U]
n_near = np.zeros(len(cand), int)   # measured, mass above own - 0.4, 1 Mpc, 1000 km/s
partner = np.full(len(cand), -1)    # that neighbour, used only where there is exactly one
n_unm = np.zeros(len(cand), int)    # unmeasured, 300 kpc, brighter than own mag + 0.5
step = 20000


def flat(L, start):
    n = np.fromiter(map(len, L), int, len(L))
    i = np.repeat(np.arange(start, start + len(L)), n)
    j = np.concatenate([np.asarray(x, dtype=int) for x in L]) if n.sum() else np.zeros(0, int)
    return i, j


for s in range(0, len(cand), step):
    k = slice(s, min(s + step, len(cand)))
    v = vM[cand[k]]
    i, j = flat(tM.query_ball_point(v, R1[k], workers=2), s)
    dv = C_KMS * np.abs(zM[j] - zc[i]) / (1 + (zM[j] + zc[i]) / 2)
    ok = (j != cand[i]) & (dv < 1000) & (mM[j] > mc[i] - 0.4)
    i, j = i[ok], j[ok]
    n_near += np.bincount(i, minlength=len(cand))
    partner[i] = j
    i, j = flat(tU.query_ball_point(v, R3[k], workers=2), s)
    ok = magU[j] < magc[i] + 0.5
    n_unm += np.bincount(i[ok], minlength=len(cand))
print('searched %.0f s' % (time.time() - t0), flush=True)

single = (n_near == 0) & (n_unm == 0)
pos = np.full(len(M), -1)
pos[cand] = np.arange(len(cand))
a = np.flatnonzero((n_near == 1) & (n_unm == 0))
b = pos[partner[a]]
a, b = a[b >= 0], b[b >= 0]
ok = (n_near[b] == 1) & (n_unm[b] == 0) & (partner[b] == cand[a])
a, b = a[ok], b[ok]
keep = (mc[a] > mc[b]) | ((mc[a] == mc[b]) & (a < b))      # first member = the heavier
a, b = a[keep], b[keep]
sep = 2 * np.arcsin(np.linalg.norm(vM[cand[a]] - vM[cand[b]], axis=1) / 2)
zp = (zc[a] + zc[b]) / 2
rp = sep * da(zp) * 1000
dv = C_KMS * np.abs(zc[a] - zc[b]) / (1 + zp)
ok = (rp > 20) & (rp < 300) & (dv < 500) & (np.abs(mc[a] - mc[b]) < 0.4)
a, b, rp, zp, dv = a[ok], b[ok], rp[ok], zp[ok], dv[ok]
pra, pdec = vec2rd(vM[cand[a]] + vM[cand[b]])
g = M[cand]
s = np.flatnonzero(single)
np.savez(STORE + '/lenses.npz', p_ra=pra, p_dec=pdec, p_z=zp, p_rp=rp, p_dv=dv,
         p_m=np.stack([mc[a], mc[b]], 1), p_zm=np.stack([zc[a], zc[b]], 1),
         p_q=np.stack([q[g[a]], q[g[b]]], 1),
         p_mra=np.stack([ra[g[a]], ra[g[b]]], 1), p_mdec=np.stack([dec[g[a]], dec[g[b]]], 1),
         s_ra=ra[g[s]], s_dec=dec[g[s]], s_z=zc[s], s_m=mc[s], s_q=q[g[s]])
np.save(STORE + '/desi_count64.npy',
        np.bincount(hp.ang2pix(64, ra[M], dec[M], nest=True, lonlat=True), minlength=49152))
print('all sky: pairs', len(a), 'singles', len(s), '%.0f s' % (time.time() - t0))
