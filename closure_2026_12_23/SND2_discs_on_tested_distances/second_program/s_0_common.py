"""Shared pieces: places on the sky, frames, light law, reading the map."""
import os, numpy as np, pandas as pd
from scipy.ndimage import map_coordinates
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..')
EXT = os.path.join(ROOT, '_external_data', 'snd2b')
BETA, VEXT_GAL = 0.43, np.array([89., -131., 17.])
SMOOTH, BOX, NG = 4.0, 400.0, 160          # Mpc/h, cells of 2.5
CELL = BOX / NG
# galactic axes written in equatorial (J2000) axes; rows are x, y, z of the galactic frame
GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
                [0.4941094279, -0.4448296300, 0.7469822445],
                [-0.8676661490, -0.1980763734, 0.4559837762]])

def unit(ra, dec):
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)

APEX = unit(167.94, -6.93)

def to_cmb(ra, dec, cz):
    return np.asarray(cz, float) + 369.8 * (unit(ra, dec) @ APEX)

def gal_b(ra, dec):
    return np.degrees(np.arcsin(np.clip((unit(ra, dec) @ GAL.T)[..., 2], -1, 1)))

def read_2mpp():
    d = pd.read_csv(os.path.join(ROOT, '_external_data/snd2/2mpp_vizier.tsv'), sep='\t',
                    comment='#', dtype=str).iloc[2:].copy()
    for c in ['Ksmag', 'Vcmb', 'c11.5', 'c12.5', 'M1', 'M2', '_RA', '_DE']:
        d[c] = pd.to_numeric(d[c])
    return d.reset_index(drop=True)

class Map:
    def __init__(self, name='map.npz'):
        z = np.load(os.path.join(EXT, name))
        self.delta, self.vel = z['delta'], z['vel']
    def at(self, pos):
        c = (np.asarray(pos).reshape(-1, 3).T + BOX / 2) / CELL
        sh = np.asarray(pos).shape[:-1]
        d = map_coordinates(self.delta, c, order=1, mode='nearest').reshape(sh)
        v = np.stack([map_coordinates(self.vel[k], c, order=1, mode='nearest').reshape(sh)
                      for k in range(3)], -1)
        return d, v
    def distance(self, ra, dec, czcmb, sig=300.):
        """Distance in Mpc (h = 0.7), from the mean of log r along the line of sight."""
        n = unit(ra, dec); r = np.arange(0.5, 190., 0.5)
        out = np.empty(len(n)); wid = np.empty(len(n))
        for s in range(0, len(n), 1000):
            nn = n[s:s + 1000]
            d, v = self.at(nn[:, None, :] * r[None, :, None])
            vr = np.einsum('ijk,ik->ij', v, nn)
            q = -(np.asarray(czcmb)[s:s + 1000, None] - 100 * r - vr) ** 2 / 2 / sig ** 2
            w = np.exp(q - q.max(1, keepdims=True)) * r ** 2 * np.clip(1 + d, 0.01, None)
            w /= w.sum(1, keepdims=True); m = w @ np.log10(r)
            out[s:s + 1000] = m; wid[s:s + 1000] = np.sqrt(np.maximum(w @ np.log10(r) ** 2 - m ** 2, 0))
        return 10 ** out / 0.7, wid
