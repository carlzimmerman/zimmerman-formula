"""Planted light: shapes with no noise that carry only the law light (canonical) of 10^(logmstar+0.35) round the new lone lenses (group 0).
arguments: survey, end of the extra mass in kpc (1000 -> plant, 200 -> plant200). DECADE sources get a true redshift drawn from their bin."""
import sys
from common import *
from nz import nzbins
surv, rc = sys.argv[1], float(sys.argv[2])
d = np.load(os.path.join(WB, 'lenses.npz'))
q = d['on_'+surv] & (d['group'] == 0)
lm = d['logmstar'][q]+.35
ra, dec, z = (np.ascontiguousarray(d[k][q]) for k in ('ra', 'dec', 'z'))
lr = np.linspace(np.log10(5), 3, 80)
mg = np.arange(lm.min()-.03, lm.max()+.1, .05)
tg = np.array([point_light(10**m, A0['canonical'], 10**(lr-1e-6), rc) for m in mg])
i = np.clip(((lm-mg[0])/.05).astype(int), 0, len(mg)-2)
f = ((lm-mg[i])/.05)[:, None]
tab = np.ascontiguousarray(tg[i]*(1-f)+tg[i+1]*f)*1e6
p = os.path.join(B, 'src_'+surv)
pos = np.load(p+'_pos.npy', mmap_mode='r')
e = np.load(p+'_e.npy', mmap_mode='r')
start = np.load(p+'_start.npy')
dmin, ny = np.load(p+'_grid.npy')
if surv == 'kids': zs = np.array(e[3], float)
else:
    rg = np.random.default_rng(55)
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
np.save(os.path.join(WB, 'src_%s_plant%s.npy' % (surv, '' if rc == 1000 else '%d' % rc)), g)
print(surv, rc, 'planted round', q.sum(), 'lenses, rms shear', g.std())
