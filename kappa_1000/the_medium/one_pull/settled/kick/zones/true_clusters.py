"""Clusters with hot gas seen in X-rays: eRASS1 (Bulbul and others 2024, half the sky) and well-known clusters by name (places, redshifts and spreads from the literature by memory, rounded). Used because DHC1's list, made from redshifts alone, is full of chance line-ups nearby. python3 true_clusters.py -> counts only, no speed and no mass read"""
import pathlib
import numpy as np
from astropy.io import fits
R0 = pathlib.Path(__file__).resolve().parents[6]; C = 299792.458
N = dict(Coma=(194.95, 27.98, .0231, 950), A1367=(176.1, 19.8, .0220, 780), Perseus=(49.95, 41.51, .0179, 1000), A262=(28.2, 36.15, .0163, 530), A400=(44.4, 6.0, .0244, 600), A539=(79.1, 6.4, .0284, 700), A2634=(354.6, 27.0, .0314, 700), A2666=(357.7, 27.1, .0268, 480), A2199=(247.16, 39.55, .0302, 780), A2063=(230.77, 8.61, .0349, 700), A2147=(240.57, 15.97, .0350, 820), A2151=(241.3, 17.75, .0366, 750), A194=(21.5, -1.4, .0180, 480), A779=(139.9, 33.7, .0225, 500), Hydra=(159.2, -27.5, .0126, 700), MKW4=(181.1, 1.9, .0200, 530), A2142=(239.58, 27.23, .0909, 1050), A85=(10.46, -9.30, .0555, 950), A2029=(227.73, 5.74, .0773, 1000), A119=(14.07, -1.25, .0442, 830), A1795=(207.22, 26.59, .0625, 790), A2255=(258.1, 64.1, .0806, 1100), A2670=(358.55, -10.42, .0762, 850), A1650=(194.67, -1.76, .0838, 790), A2065=(230.6, 27.7, .0726, 1000), A2256=(256.0, 78.6, .0581, 1200), A496=(68.4, -13.25, .0329, 700), A1656=(194.95, 27.98, .0231, 950))
xyz = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
def clusters(least=5e13, zmax=.14):
    """columns: ra, dec, z, spread km/s, r200 Mpc (h = 0.7), 1 if by name"""
    t = fits.open(R0 / '_external_data' / 'erass1_clusters_bulbul2024' / 'erass1cl_primary_v3.2.fits')[1].data; g = lambda *n: np.asarray(t[[x for x in n if x in t.names][0]], float)
    ra, de, z, m = g('RA'), g('DEC'), g('BEST_Z'), g('M500') * 1e13; k = (z > .005) & (z < zmax) & (m > least) & np.isfinite(m); ra, de, z, m = ra[k], de[k], z[k], m[k]; m2 = 1.4 * m; r2 = (m2 * 4.30091e-9 / (100 * 70.**2 * (.3 * (1 + z)**3 + .7)))**(1 / 3); s = 10 * 70 * np.sqrt(.3 * (1 + z)**3 + .7) * r2 / np.sqrt(3)
    a = np.array(list(N.values())); own = np.c_[a, np.sqrt(3) * a[:, 3] / 700, np.ones(len(a))]; E = np.c_[ra, de, z, s, r2, np.zeros(len(ra))]; d = np.arccos(np.clip(xyz(ra, de) @ xyz(a[:, 0], a[:, 1]).T, -1, 1)) * C * a[:, 2] / 70; same = ((d < .5 * own[:, 4]) & (np.abs(z[:, None] - a[:, 2]) < .004)).any(1); return np.r_[own, E[~same]]
def place(u, cz, c, wide=2):
    """distance on the sky over r200 to the nearest cluster within wide spreads of speed, and which"""
    P = xyz(c[:, 0], c[:, 1]); best, w = np.full(len(u), 99.), np.full(len(u), -1)
    for i in range(len(c)): p = np.arccos(np.clip(u @ P[i], -1, 1)) * C * c[i, 2] / 70 / (1 + c[i, 2]) / c[i, 4]; k = (np.abs(cz - C * c[i, 2]) / (1 + c[i, 2]) < wide * c[i, 3]) & (p < best); best[k] = p[k]; w[k] = i
    return best, w
if __name__ == '__main__':
    import os, sys
    c = clusters(); print(f'{len(c)} clusters nearer than z 0.14; nearer than 0.03: {(c[:, 2] < .03).sum()}, of them by name {((c[:, 2] < .03) & (c[:, 5] == 1)).sum()}'); q = c[(c[:, 2] < .03)]; print('   nearest ones, z, spread, r200: ' + '; '.join(f'{x[2]:.4f} {x[3]:.0f} {x[4]:.2f}' for x in q[np.argsort(q[:, 2])][:30]))
    H = pathlib.Path(__file__).resolve().parent; D = R0 / 'closure_2026_12_24' / 'OPD1_outside_pull_on_discs'; sys.path.insert(0, str(D)); os.chdir(D); import opd1_lib as O; os.chdir(H); Q = O.ready('canonical'); dv = np.load(R0 / '_external_data' / 'dhc1' / 'clusters_merged.npy'); dv = dv[(dv[:, 3] >= 500) & (dv[:, 5] >= 30)]
    for q in Q: b, w = place(q.u, q.d.cz.values, c); a, _ = place(q.u, q.d.cz.values, np.c_[dv[:, :5], dv[:, 0] * 0]); print(f'   {q.tag:5s} {len(q.e)} discs; inside a cluster with hot gas {(b < 1).sum()} in {len(np.unique(w[b < 1]))}; 1 to 2 r200 {((b > 1) & (b < 2)).sum()}; inside by the first list {(a < 1).sum()}, of them in a cluster with hot gas {((a < 1) & (b < 1)).sum()}')
    K = np.load(R0 / '_external_data' / 'dhc1' / 'sky.npz'); f = fits.open(R0 / '_external_data' / 'lam1_dynpop_2026_11_03' / 'SDSSDR17_MaNGA_JAM_v2.fits')[1].data; ra = [n for n in f.names if n.lower() in ('objra', 'ra', 'ifura')]; de = [n for n in f.names if n.lower() in ('objdec', 'dec', 'ifudec')]; print('DHC1 columns for place:', ra, de)
    if ra: i = K['inside'] & K['use']; b, w = place(xyz(np.asarray(f[ra[0]], float), np.asarray(f[de[0]], float)), np.asarray(f['z'], float) * C, c, 3); L = np.degrees(0); print(f'   DHC1: {i.sum()} galaxies inside by its list; in a cluster with hot gas {(i & (b < 1)).sum()} in {len(np.unique(w[i & (b < 1)]))} clusters')
