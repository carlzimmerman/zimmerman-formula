"""Planted light: shapes with no noise that carry only the law light (canonical) of 10^(logmstar+0.35) round every lens.
DECADE sources get a true redshift drawn from their bin's distribution; KiDS sources sit at their own. arguments: sample survey"""
import sys
from common import *
from nz import nzbins
samp, surv = sys.argv[1:3]
d = np.load(os.path.join(B, samp+'.npz'))
q = d['on_'+surv]
lm = d['logmstar' if samp == 'lenses' else 'logmstar_desi'][q]+.35
ra, dec, z = (np.ascontiguousarray(d[k][q]) for k in ('ra', 'dec', 'z'))
lr = np.linspace(np.log10(5), 3, 60)
mg = np.arange(lm.min()-.03, lm.max()+.05, .02)
tg = np.array([point_light(10**m, A0['canonical'], 10**(lr-1e-6)) for m in mg])
i = np.clip(((lm-mg[0])/.02).astype(int), 0, len(mg)-2)
f = ((lm-mg[i])/.02)[:, None]
tab = np.ascontiguousarray(tg[i]*(1-f)+tg[i+1]*f)*1e6      # Msun/kpc^2
p = os.path.join(B, 'src_'+surv)
pos = np.load(p+'_pos.npy', mmap_mode='r')
e = np.load(p+'_e.npy', mmap_mode='r')
start = np.load(p+'_start.npy')
dmin, ny = np.load(p+'_grid.npy')
if surv == 'kids': zs = np.array(e[3], float)
else:
    rg = np.random.default_rng(5)
    zs = np.empty(e.shape[1])
    nor = (pos[0] > 95) & (pos[0] < 285)
    for h, hs in ((0, nor), (1, ~nor)):
        lo, hi, n = nzbins(h)
        for b in range(4):
            s = np.flatnonzero(hs & (e[3] == b))
            k = rg.choice(len(lo), len(s), p=n[b])
            zs[s] = lo[k]+(hi-lo)[k]*rg.random(len(s))
cs = chi(zs).astype('f4')
g = np.zeros((2, len(cs)), 'f4')
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
D = ctypes.c_double
da, lc = DA(z), chi(z)
clib().plant(len(ra), P(ra), P(dec), P(da), P(lc), D(1000.), int(ny), D(dmin), P(start), P(pos[0]), P(pos[1]), P(cs), D(C24PG),
    P(tab), len(lr), D(lr[0]), D(lr[1]-lr[0]), P(g[0]), P(g[1]))
if surv == 'kids':   # the KiDS signal is later multiplied by the calibration factor; the plant carries its inverse on average
    pass
np.save(p+'_plant_'+samp+'.npy', g)
print(samp, surv, 'planted, rms shear', g.std())
