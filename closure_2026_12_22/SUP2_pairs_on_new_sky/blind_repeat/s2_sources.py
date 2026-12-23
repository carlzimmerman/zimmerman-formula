"""Step 2. Gather the shape blocks on disk into one sorted table and make the sky mask from what is there.
s2_sources.py [name of a file for the list of blocks used]"""
import glob
import os
import resource
import sys
import time
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
from common import RAW, FETCHLOG, NEED, STORE, unit

BAND = np.radians(0.02)
NSM = 1024
MINFRAC = 0.25          # a mask cell is covered if it holds at least this part of the median count
REACH = 3.0             # degrees; shapes farther than this from every lone DESI galaxy or pair can never be used
SCALE = np.array([1e5, 1e5, 1e4, 1e4, 1e2, 1.])     # blocks stored as int32 are divided by these
STRAY = 20              # rows on the border of a cell can fall in the next cell by rounding; more than this is an overlap

t0 = time.time()
with np.load(STORE + '/lenses.npz') as L:
    lens = np.unique(hp.ang2pix(64, np.concatenate([L['p_ra'], L['s_ra']]), np.concatenate([L['p_dec'], L['s_dec']]),
                                nest=True, lonlat=True))
allc = np.stack(hp.pix2vec(64, np.arange(49152), nest=True), 1)
near = np.isfinite(cKDTree(allc[lens]).query(allc, distance_upper_bound=np.radians(REACH))[0])     # by place, not by file name

files = sorted(f for f in glob.glob(RAW + '/*.npy') if 'tmp' not in os.path.basename(f))
part, held, used = [], {}, []
for f in files:
    s = np.load(f)
    assert s.ndim == 2 and s.shape[1] == 6 and s.dtype in (np.int32, np.float64), os.path.basename(f)
    s = s / SCALE if s.dtype == np.int32 else s
    assert np.isfinite(s).all() and (np.abs(s[:, 1]) <= 90).all() and s[:, 0].max() <= 360 and np.abs(s[:, 2:4]).max() < 5, \
        os.path.basename(f)
    c = hp.ang2pix(64, s[:, 0], s[:, 1], nest=True, lonlat=True)
    for u, k in zip(*np.unique(c, return_counts=True)):
        if k > STRAY:
            assert u not in held, 'cell %d is on disk twice: %s and %s' % (u, held[u], os.path.basename(f))
            held[u] = os.path.basename(f)
    s = s[near[c]]
    used.append('%s %d of %d rows' % (os.path.basename(f), len(s), len(c)))
    if len(s):
        part.append((np.radians(s[:, 0]), np.radians(s[:, 1]), s[:, 2].astype(np.float32), s[:, 3].astype(np.float32),
                     s[:, 4].astype(np.float32), (s[:, 5].astype(int) - 1).astype(np.int8)))
ra, dec, g1, g2, w, b = (np.concatenate([p[k] for p in part]) for k in range(6))
del part
N = len(ra)
print('blocks', len(files), 'cells held', len(held), 'none of them twice; rows within reach of a DESI lens', N,
      '%.0f s' % (time.time() - t0), flush=True)
if len(sys.argv) > 1:
    with open(sys.argv[1], 'w') as f:
        f.write('\n'.join(used) + '\n')
assert b.min() == 0 and b.max() == 3 and w.min() > 0

dec0 = dec.min() - 1e-6
band = np.floor((dec - dec0) / BAND).astype(np.int32)
i = np.argsort(band * 7.0 + ra)       # ra < 2 pi < 7, so this sorts by band and then by ra
band = band[i]
ra = ra[i]
dec = dec[i]
g1, g2, w, b = g1[i], g2[i], w[i], b[i]
del i
dup = np.zeros(N, bool)
dup[1:] = (ra[1:] == ra[:-1]) & (dec[1:] == dec[:-1])
if dup.any():
    k = ~dup
    band, ra, dec, g1, g2, w, b = band[k], ra[k], dec[k], g1[k], g2[k], w[k], b[k]
print('same position twice, second one dropped:', dup.sum(), '%.0f s' % (time.time() - t0), flush=True)
nband = int(band[-1]) + 1
start = np.searchsorted(band, np.arange(nband + 1))
del band, dup
s2 = np.empty(4)
for j in range(4):
    k = b == j
    ww = w[k].astype(float)
    s2[j] = (ww ** 2 * (g1[k].astype(float) ** 2 + g2[k].astype(float) ** 2)).sum() / 2 / (ww ** 2).sum()
    print('bin', j + 1, 'rows', k.sum(), 'shape rms per component %.4f' % np.sqrt(s2[j]))
cnt = np.zeros(12 * NSM ** 2, np.int32)
c64 = np.zeros(49152, np.int64)
for s in range(0, len(ra), 5000000):
    e = slice(s, s + 5000000)
    p = hp.ang2pix(NSM, np.pi / 2 - dec[e], ra[e], nest=True)
    cnt += np.bincount(p, minlength=len(cnt)).astype(np.int32)
    c64 += np.bincount(p >> 8, minlength=49152)          # nested order: 256 mask cells in a cell of NSIDE 64
med = np.median(cnt[cnt > 0])
cov = cnt >= MINFRAC * med
for k, x in dict(ra=ra, dec=dec, g1=g1, g2=g2, w=w, bin=b).items():
    np.save('%s/s_%s.npy' % (STORE, k), x)
np.savez(STORE + '/s_index.npz', dec0=dec0, band=BAND, start=start, s2=s2)
np.save(STORE + '/cover1024.npy', cov)
need = np.load(NEED)
print('mask cells: median count %.0f, covered %d, touched but not covered %d, covered area %.0f square degrees'
      % (med, cov.sum(), ((cnt > 0) & ~cov).sum(), cov.sum() * hp.nside2pixarea(NSM, degrees=True)))
print('cells of the list with more than 50 shapes: %d of %d' % ((c64[need] > 50).sum(), len(need)))
done = any('END' in line.split() for line in open(FETCHLOG))
print('download finished:', 'yes' if done else 'no', '| %.0f s, largest memory %.1f GB'
      % (time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9))
