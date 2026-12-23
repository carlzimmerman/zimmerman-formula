"""Build the stream map from 2M++ and check the Local Group. No supernova, no disc is read here."""
import numpy as np, os, time
from scipy import fft
from scipy.special import gammaincc, erf
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.ndimage import map_coordinates
from s_0_common import *
t0 = time.time()
AL, MS, MSUN = -0.73, -23.17, 3.28
d = read_2mpp(); n = unit(d._RA, d._DE); cz = d.Vcmb.values.astype(float); m = d.Ksmag.values
deep = ((d.M1 + d.M2) > 0).values & (d['c12.5'].values >= 0.5)
comp = np.where(deep & (m > 11.5), d['c12.5'], d['c11.5']).astype(float)
mlim = np.where(deep, 12.5, 11.5)
keep = m <= mlim
print('galaxies', len(d), 'used', keep.sum(), 'in the deep part', deep.sum())
def absmag(mag, r):                        # k term -2.1 z and ageing 0.8 z, together 2.9 z
    return mag - 5 * np.log10(r * (1 + r / 2997.9)) - 25 + 2.9 * r / 2997.9

# 1. groups: friends of friends in redshift space (link 350 km/s; across, overdensity 80)
PHI = 0.0113
Mg = np.linspace(-28, -12, 3201); xx = 10 ** (-0.4 * (Mg - MS))
cum = np.cumsum(0.4 * np.log(10) * PHI * xx ** (AL + 1) * np.exp(-xx)) * (Mg[1] - Mg[0])
def dens(M): return np.interp(M, Mg, cum)
R = np.clip(cz / 100, 1, None)
dl = np.minimum((3 / (4 * np.pi * 81 * dens(absmag(mlim, R)))) ** (1 / 3), 2.0)
ok = keep & (cz > 300) & (cz < 22000); ix = np.where(ok)[0]; I, J = [], []
for a in np.r_[np.arange(300, 3000, 300), np.arange(3000, 22000, 1000)]:
    st = 300 if a < 3000 else 1000
    s = ix[(cz[ix] >= a) & (cz[ix] < a + st + 350)]
    ang = min(dl[s].max() / (a / 100), 0.5)
    p = cKDTree(n[s]).query_pairs(ang, output_type='ndarray'); i, j = s[p[:, 0]], s[p[:, 1]]
    sep = np.linalg.norm(n[i] - n[j], axis=1) * (cz[i] + cz[j]) / 200
    g = (np.abs(cz[i] - cz[j]) < 350) & (sep < 0.5 * (dl[i] + dl[j]))
    I.append(i[g]); J.append(j[g])
I, J = np.concatenate(I), np.concatenate(J)
ng, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(d),) * 2), directed=False)
size = np.bincount(lab); mean = lambda q: (np.bincount(lab, q) / size)[lab]
czg = mean(cz)
print('groups of 3 and more', (size >= 3).sum(), 'largest', np.sort(size)[-6:], 'link at 10, 50, 100 Mpc/h',
      np.interp([10, 50, 100], np.sort(R), dl[np.argsort(R)]).round(2))
for nm, ra, de in (('Virgo', 187.7, 12.4), ('Coma', 194.95, 27.98), ('Perseus', 49.95, 41.5)):
    near = np.where((n @ unit(ra, de) > np.cos(np.radians(1.5))) & keep & (cz < 9000) & (cz > 500))[0]
    b = np.bincount(lab[near]).argmax()
    print('  ', nm, 'members', size[b], 'cz', round(czg[lab == b][0]), 'spread', round(cz[lab == b].std()))

# 2. grid, volume, kernel
ax = (np.arange(NG) * CELL - BOX / 2).astype(np.float32)
X = np.stack(np.meshgrid(ax, ax, ax, indexing='ij'), -1); rr = np.sqrt((X ** 2).sum(-1))
un = (X / np.maximum(rr, 1e-3)[..., None]).reshape(-1, 3)
shell = (rr.ravel() > 125) & (rr.ravel() < 200)
near = cKDTree(n).query(un[shell], k=5, workers=3)[1]
dd = np.zeros(NG ** 3, bool); dd[shell] = deep[near].mean(1) > 0.5
vol = (rr <= 125) | dd.reshape(rr.shape)
print('deep part of the far shell %.2f' % dd[shell].mean())
N2 = 2 * NG; k1 = np.fft.fftfreq(N2, 1 / N2) * CELL
K = np.stack(np.meshgrid(k1, k1, k1, indexing='ij'), 0).astype(np.float32)
kr = np.sqrt((K ** 2).sum(0)); kr[0, 0, 0] = 1
u = kr / SMOOTH
shape = (erf(u / np.sqrt(2)) - np.sqrt(2 / np.pi) * u * np.exp(-u ** 2 / 2)) / kr ** 3
A = BETA * 100 / (4 * np.pi) * CELL ** 3
# pull of a lump at the origin on a place x is towards the lump: -x / x^3
KF = [fft.rfftn((-K[i] * shape * A).astype(np.float32), workers=3) for i in range(3)]
gs = np.exp(-u ** 2 / 2); gs[0, 0, 0] = 1; gs /= gs.sum(); GF = fft.rfftn(gs.astype(np.float32), workers=3)
del K, kr, u, shape, gs
VEXT = VEXT_GAL @ GAL
def field(delta):
    D = fft.rfftn(delta.astype(np.float32), s=(N2,) * 3, workers=3)
    c = lambda F: fft.irfftn(D * F, s=(N2,) * 3, workers=3)[:NG, :NG, :NG]
    return c(GF), np.stack([c(F) for F in KF])
def paint(pos, w):
    q = (pos + BOX / 2) / CELL; i = np.floor(q).astype(int); f = q - i; g = np.zeros(NG ** 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                j = i + [a, b, c]; o = np.all((j >= 0) & (j < NG), 1)
                ww = w * np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - c - f[:, 2])
                g += np.bincount(np.ravel_multi_index(j[o].T, (NG,) * 3), ww[o], NG ** 3)
    return g.reshape((NG,) * 3)
def interp(F, pos): return map_coordinates(F, (pos.T + BOX / 2) / CELL, order=1, mode='nearest')
# check of the machine: one lump against the plain formula
t = np.zeros((NG,) * 3); t[80, 80, 80] = 1; v = field(t)[1]
print('lump check at 30 Mpc/h along x: got %.5f, formula %.5f' % (v[0, 92, 80, 80], -A / 30 ** 2))

def light(r):
    xl = 10 ** (-0.4 * (absmag(mlim, r) - MS))
    w = 1 / np.maximum(gammaincc(AL + 2, xl), 1e-3)
    return 10 ** (-0.4 * (absmag(m, r) - MSUN)) * w / comp
lim = np.where(deep, 200., 125.)
def density(r):
    o = keep & (r < lim) & (r > 0.3); L = light(r)
    g = paint(n[o] * r[o, None], L[o]); rho = L[o].sum() / vol.sum()
    return np.where(vol, g / rho - 1, 0), rho, o, L
r = np.clip(czg / 100, 0.3, None); vrs = []
NS, NH = 18, 12                            # strength raised in 18 steps, then 12 rounds held, last 5 averaged
for it in range(NS + NH):
    f = min((it + 1) / NS, 1.0)
    delta, rho, o, L = density(r); ds, vel = field(delta); pos = n * np.minimum(r, 199)[:, None]
    vr = mean(sum((f * interp(vel[k], pos) + VEXT[k]) * n[:, k] for k in range(3)))
    vrs.append(vr); vuse = np.mean(vrs[-5:], 0) if it >= NS else vr
    new = np.clip(czg / 100 - vuse / 100, 0.3, None); step = np.sqrt(np.mean((new - r)[o] ** 2)); r = new
    lg = np.array([interp(vel[k], np.zeros((1, 3)))[0] * f for k in range(3)]) + VEXT
    if it % 4 == 3 or it >= NS + NH - 3:
        print('round %2d strength %.2f move %.3f Mpc/h, Local Group %.0f km/s' % (it + 1, f, step, np.linalg.norm(lg)))
delta, rho, o, L = density(r); ds, vel = field(delta)
def lb(v):
    g = GAL @ v; s = np.linalg.norm(v)
    return s, np.degrees(np.arctan2(g[1], g[0])) % 360, np.degrees(np.arcsin(g[2] / s))
inner = np.array([interp(vel[k], np.zeros((1, 3)))[0] for k in range(3)])
print('Local Group, map alone : %.0f km/s towards l %.0f b %.0f' % lb(inner))
print('Local Group, with flow : %.0f km/s towards l %.0f b %.0f   (looked for: 620 to 740, l 272 b 28)' % lb(inner + VEXT))
g = lb(inner + VEXT); a = np.radians([g[1], g[2], 272, 28])
print('angle from it %.0f degrees' % np.degrees(np.arccos(np.sin(a[1]) * np.sin(a[3]) + np.cos(a[1]) * np.cos(a[3]) * np.cos(a[0] - a[2]))))
e = np.arange(0, 201, 25)
lt = np.histogram(r[o], e, weights=L[o])[0]; vv = np.histogram(rr[vol], e)[0]
print('light over the mean by shell of 25 Mpc/h', (lt / vv / rho).round(2))
print('smoothed overdensity spread %.2f within 100 Mpc/h; mean light %.3g' % (ds[rr < 100].std(), rho / CELL ** 3))
vel = vel + VEXT[:, None, None, None].astype(np.float32)
np.savez(os.path.join(EXT, 'map.npz'), delta=ds.astype(np.float32), vel=vel.astype(np.float32))
print('seconds %.0f' % (time.time() - t0))
