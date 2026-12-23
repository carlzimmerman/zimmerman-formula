"""Supernovae against the map. Order: a made-up sky, controls (saved), then the real numbers."""
import sys
from s_0_common import *
from s_3_tools import crowd, cubes
from scipy.integrate import cumulative_trapezoid
rng = np.random.default_rng(11)
name = sys.argv[1] if len(sys.argv) > 1 else 'map.npz'
M = Map(name)
def say(*a): print(*a, flush=True)

# 0. a made-up sky: objects laid by the map's own density and streams, 300 km/s of chance motion
g = (np.arange(NG) * CELL - BOX / 2); lim = 90
c = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3); rr = np.linalg.norm(c, axis=1)
p = np.where((rr > 12) & (rr < lim), np.clip(1 + M.delta.ravel(), 0.01, None), 0); p /= p.sum()
pos = c[rng.choice(len(c), 6000, p=p)] + rng.uniform(-CELL / 2, CELL / 2, (6000, 3))
r = np.linalg.norm(pos, axis=1); n = pos / r[:, None]; v = (M.at(pos)[1] * n).sum(1)
cz = 100 * r + v + rng.normal(0, 300, 6000)
ra, de = np.degrees(np.arctan2(n[:, 1], n[:, 0])) % 360, np.degrees(np.arcsin(n[:, 2]))
o = (cz > 1400) & (cz < 8400); dm, _ = M.distance(ra[o], de[o], cz[o])
X = np.log10(dm / (cz[o] / 70)); Y = np.log10(r[o] / 0.7 / (cz[o] / 70)); l = np.log10(cz[o]) - 3.7
B = np.linalg.lstsq(np.c_[X, np.ones(len(X)), l, l * l], Y, rcond=None)[0][0]
say('made-up sky: slope of true shift on the map shift %.3f (should be 1)' % B)

s = pd.read_csv(os.path.join(ROOT, 'real_research/data_cache/PantheonPlusSH0ES.dat'), sep=' ')
s['w'] = 1 / s.m_b_corr_err_DIAG ** 2; s['CID'] = s.CID.astype(str).str.lower()
f = ['zCMB', 'zHEL', 'm_b_corr', 'RA', 'DEC']
gb = s.groupby('CID'); t = pd.DataFrame({k: gb.apply(lambda q: np.average(q[k], weights=q.w)) for k in f})
t['err'] = gb.m_b_corr_err_DIAG.min()         # rows of one supernova share their errors: keep the smallest
C = 299792.458; t['cz'] = C * t.zCMB; t['Dz'] = t.cz / 70
t = t[(t.Dz > 20) & (t.Dz < 120) & (np.abs(gal_b(t.RA, t.DEC)) > 10)].reset_index(drop=True)
zz = np.linspace(0, 0.05, 2001); E = np.sqrt(0.3 * (1 + zz) ** 3 + 0.7)
dc = np.interp(t.zCMB, zz, cumulative_trapezoid(1 / E, zz, initial=0)) * C / 70
rs = (t.m_b_corr / 5 - np.log10((1 + t.zHEL) * dc)).values; rs = rs - np.median(rs); e = t.err.values / 5
dmap, wid = M.distance(t.RA, t.DEC, t.cz); x = np.log10(dmap / t.Dz.values)
y = crowd(t.RA.values, t.DEC.values, t.Dz.values, C * t.zHEL.values)[0]
L = np.log10(t.Dz.values) - 1.8; base = np.c_[np.ones(len(L)), L, L * L]
cub = cubes(t.RA.values, t.DEC.values, t.Dz.values); nc = cub.max() + 1
say('supernovae', len(t), ' cubes', nc, ' spread of map shift %.4f' % x.std(), ' of y %.3f' % y.std(), ' their correlation %.2f' % np.corrcoef(x, y)[0, 1])
def fit(Y, cols, w=None):
    A = np.c_[tuple(cols) + (base,)] / e[:, None]; W = np.ones(len(Y)) if w is None else w
    Z = Y.copy()
    for k in range(30):
        b = np.linalg.lstsq(A * np.sqrt(W)[:, None], Z / e * np.sqrt(W), rcond=None)[0]
        res = Y / e - A @ b; g = W > 0; sp = 1.4826 * np.median(np.abs(res[g] - np.median(res[g])))
        Zn = (A @ b + np.clip(res, -3 * sp, 3 * sp)) * e
        if np.abs(Zn - Z).max() < 1e-7: break
        Z = Zn
    return b[:len(cols)], sp, res
def errs(Y, cols, nb=400):
    b, sp, _ = fit(Y, cols); r0 = Y - np.c_[tuple(cols) + (base,)] @ np.r_[b, fit_rest(Y, cols)]
    bo = np.array([fit(Y, cols, np.bincount(rng.integers(0, nc, nc), minlength=nc)[cub].astype(float))[0] for _ in range(nb)])
    sh = np.array([fit((r0 / e)[rng.permutation(len(Y))] * e, cols)[0] for _ in range(nb)])
    return b, np.maximum(bo.std(0), sh.std(0)), bo.std(0), sh.std(0), sp
def fit_rest(Y, cols):
    A = np.c_[tuple(cols) + (base,)] / e[:, None]; Z = Y.copy()
    for k in range(30):
        b = np.linalg.lstsq(A, Z / e, rcond=None)[0]; res = Y / e - A @ b
        sp = 1.4826 * np.median(np.abs(res - np.median(res))); Z = (A @ b + np.clip(res, -3 * sp, 3 * sp)) * e
    return b[len(cols):]
# 1. controls, on shuffled leftovers of a fit with x and y both taken out
_, _, r0 = fit(rs, (x, y))
for q in (0., 1.):
    k = np.array([fit(r0[rng.permutation(len(x))] * e + q * x, (x,))[0][0] for _ in range(200)])
    k2 = np.array([fit(r0[rng.permutation(len(x))] * e + q * x + 0.05 * (q > 0) * y, (x, y))[0] for _ in range(200)])
    say('control, planted b %.0f: back %.3f +- %.3f (one draw spreads %.3f); with y planted %.2f: b %.3f, y %.4f +- %.4f' % (
        q, k.mean(), k.std() / 200 ** .5, k.std(), 0.05 * (q > 0), k2[:, 0].mean(), k2[:, 1].mean(), k2[:, 1].std() / 200 ** .5))
# 2. the real numbers
b, E1, bo, sh, sp = errs(rs, (x,)); say('REAL b = %.3f +- %.3f  (cubes %.3f, shuffles %.3f), spread over listed errors %.2f' % (b[0], E1[0], bo[0], sh[0], sp))
out = {'b': b[0], 'eb': E1[0]}
b, E1, bo, sh, sp = errs(rs, (x, y)); say('REAL with y beside it: b = %.3f +- %.3f, left on y %.4f +- %.4f' % (b[0], E1[0], b[1], E1[1]))
out.update(b2=b[0], eb2=E1[0], c=b[1], ec=E1[1])
b, E1, *_ = errs(rs, (y,)); say('y alone, no map shift (cz_cmb/70): %.4f +- %.4f' % (b[0], E1[0]))
b, E1, *_ = errs(rs - x, (y,)); say('y alone, map distances (b held at 1): %.4f +- %.4f' % (b[0], E1[0])); out.update(cy1=b[0], ecy1=E1[0])
b, E1, *_ = errs(x, (y,)); say('the map shift x itself on y: %.4f' % b[0])
import json; json.dump({k: float(v) for k, v in out.items()}, open('sn_' + name.replace('.npz', '.json'), 'w'), indent=1)
